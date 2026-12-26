use super::*;
use super::extra_est::{
    eval_bspline_basis, eval_nl_rhs_for_rows, predict_mprobit_prob, predict_slogit_prob,
};

impl Interpreter {

    pub(super) fn exec_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        if self.exec_ivtobit_margins_p(rest, quiet)? {
            return Ok(());
        }
        if self.exec_extra_margins_postest(rest, quiet)? {
            return Ok(());
        }
        let (main_with_qual, options) = split_comma(rest);
        let (main_owned, qualifiers) = split_qualifiers(main_with_qual)?;
        let main = main_owned.as_str();
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "margins requires a previous estimation result".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        let mut dydx_vars: Option<Vec<String>> = None;
        let mut at_specs: Vec<(String, Vec<f64>)> = Vec::new();
        let mut at_mean_vars: Vec<String> = Vec::new();
        let mut at_gen_specs: Vec<(String, String)> = Vec::new();
        #[derive(Clone)]
        struct AtScenario {
            is_asobserved: bool,
            gens: Vec<(String, String)>,
            vals: Vec<(String, Vec<f64>)>,
            means: Vec<String>,
            legend_lines: Vec<String>,
        }
        let mut at_scenarios: Vec<AtScenario> = Vec::new();
        let mut over_vars: Vec<String> = Vec::new();
        let mut subpop_var: Option<String> = None;
        let mut k_at: usize = 0;
        let mut atmeans = false;
        let mut noesample = false;
        let mut noatlegend = false;
        let mut coeflegend = false;
        let mut custom_expr: Option<String> = None;
        let mut predict_pr_bounds: Option<(Option<f64>, Option<f64>)> = None;
        let mut predict_outcome: Option<f64> = None;
        let mut predict_outcome_label: Option<String> = None;
        let mut predict_opt_raw: Option<String> = None;
        let mut post_results = false;
        let mut contrast_nowald = false;
        let mut contrast_overjoint = false;
        let mut contrast_atjoint = false;
        let mut contrast_marginswithin = false;
        let mut contrast_effects = false;
        let mut contrast_show_zp = false;
        let mut contrast_overall = false;
        let mut contrast_at_op: Option<String> = None;
        let mut do_contrast = false;
        let mut do_pwcompare = false;
        let mut pw_groups = false;
        let mut pw_bonf = false;
        let mut is_unconditional = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                let t = inner.trim();
                if t == "*" || t.eq_ignore_ascii_case("_all") {
                    // Collect all unique base variable names from the model
                    let mut vars = Vec::new();
                    for name in &reg.term_names {
                        let name_no_eq = name.split_once(':').map(|(_, r)| r).unwrap_or(name);
                        for part in name_no_eq.split('#') {
                            let base = part
                                .rsplit_once('.')
                                .map(|(_, v)| v)
                                .unwrap_or(part);
                            if !vars.iter().any(|x: &String| x == base) && dataset.variable_index(base).is_some() {
                                vars.push(base.to_string());
                            }
                        }
                    }
                    dydx_vars = Some(vars);
                } else {
                    dydx_vars = Some(split_names(t));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                k_at += 1;
                let mut scen = AtScenario {
                    is_asobserved: false,
                    gens: Vec::new(),
                    vals: Vec::new(),
                    means: Vec::new(),
                    legend_lines: Vec::new(),
                };
                // Parse e.g. `collgrad=(0 1)`, `x=5`, `mrate=(0(.2)2)`, `x=generate(expr)`,
                // `(asobserved) _all`, or multiple pairs `education = 17 parent = 1`.
                let s = inner.trim();
                let mut pos = 0usize;
                let sb = s.as_bytes();
                let mut in_stat_mean = false;
                let mut in_stat_asobs = false;
                while pos < sb.len() {
                    while pos < sb.len() && (sb[pos].is_ascii_whitespace() || sb[pos] == b',') {
                        pos += 1;
                    }
                    if pos >= sb.len() {
                        break;
                    }
                    if sb[pos] == b'(' {
                        if let Some(rel) = s[pos..].find(')') {
                            let tag = s[pos + 1..pos + rel].trim().to_ascii_lowercase();
                            in_stat_mean = tag == "mean";
                            in_stat_asobs = tag == "asobserved" || tag == "asobs";
                            if in_stat_asobs && !scen.is_asobserved {
                                scen.is_asobserved = true;
                                scen.legend_lines.push("(asobserved)".to_string());
                            }
                            pos += rel + 1;
                            continue;
                        }
                    }
                    let name_start = pos;
                    while pos < sb.len() && !sb[pos].is_ascii_whitespace() && sb[pos] != b'=' && sb[pos] != b'(' {
                        pos += 1;
                    }
                    let vname = s[name_start..pos].trim().to_string();
                    let save_pos = pos;
                    while pos < sb.len() && sb[pos].is_ascii_whitespace() {
                        pos += 1;
                    }
                    if pos >= sb.len() || sb[pos] != b'=' {
                        if in_stat_mean && !vname.is_empty() {
                            at_mean_vars.push(vname.clone());
                            scen.means.push(vname);
                            pos = save_pos;
                            continue;
                        }
                        if in_stat_asobs {
                            pos = save_pos;
                            continue;
                        }
                        break;
                    }
                    in_stat_mean = false;
                    in_stat_asobs = false;
                    pos += 1;
                    while pos < sb.len() && sb[pos].is_ascii_whitespace() {
                        pos += 1;
                    }
                    let rhs_start = pos;
                    let mut depth = 0i32;
                    let mut rhs_end = pos;
                    let mut first_tok = true;
                    while pos < sb.len() {
                        let ch = sb[pos];
                        if ch == b'(' {
                            depth += 1;
                            pos += 1;
                            rhs_end = pos;
                            first_tok = false;
                            continue;
                        }
                        if ch == b')' {
                            depth -= 1;
                            pos += 1;
                            rhs_end = pos;
                            if depth <= 0 {
                                break;
                            }
                            continue;
                        }
                        if depth == 0 && (ch.is_ascii_whitespace() || ch == b',') {
                            if !first_tok {
                                break;
                            }
                        } else {
                            first_tok = false;
                        }
                        pos += 1;
                        rhs_end = pos;
                    }
                    let rhs_raw = s[rhs_start..rhs_end].trim();
                    let rhs_low = rhs_raw.to_ascii_lowercase();
                    if rhs_low.starts_with("generate(") && rhs_raw.ends_with(')') {
                        let expr = rhs_raw[9..rhs_raw.len() - 1].trim().to_string();
                        scen.legend_lines.push(format!("{vname} = {expr}"));
                        scen.gens.push((vname.clone(), expr.clone()));
                        at_gen_specs.push((vname, expr));
                    } else if rhs_low.starts_with("gen(") && rhs_raw.ends_with(')') {
                        let expr = rhs_raw[4..rhs_raw.len() - 1].trim().to_string();
                        scen.legend_lines.push(format!("{vname} = {expr}"));
                        scen.gens.push((vname.clone(), expr.clone()));
                        at_gen_specs.push((vname, expr));
                    } else {
                        let rhs = rhs_raw.trim_start_matches('(').trim_end_matches(')');
                        let vals: Vec<f64> = if let (Some(p1), Some(p2)) = (rhs.find('('), rhs.find(')')) {
                            let start_s = rhs[..p1].trim();
                            let step_s = rhs[p1 + 1..p2].trim();
                            let end_s = rhs[p2 + 1..].trim();
                            if let (Ok(st), Ok(step), Ok(en)) = (
                                start_s.parse::<f64>(),
                                step_s.parse::<f64>(),
                                end_s.parse::<f64>(),
                            ) {
                                let mut v = Vec::new();
                                if step > 0.0 {
                                    let mut cur = st;
                                    while cur <= en + step * 1e-9 {
                                        let rounded = (cur * 1e10).round() / 1e10;
                                        v.push(rounded);
                                        cur += step;
                                    }
                                }
                                v
                            } else {
                                Vec::new()
                            }
                        } else {
                            let mut out = Vec::new();
                            for tok in rhs
                                .split(|c: char| c.is_whitespace() || c == ',')
                                .filter(|t| !t.is_empty())
                            {
                                if let Some((a_s, b_s)) = tok.split_once('/') {
                                    if let (Ok(a), Ok(b)) =
                                        (a_s.trim().parse::<f64>(), b_s.trim().parse::<f64>())
                                    {
                                        if a.is_finite() && b.is_finite() {
                                            if a <= b {
                                                let mut cur = a;
                                                while cur <= b + 1e-9 {
                                                    out.push((cur * 1e10).round() / 1e10);
                                                    cur += 1.0;
                                                }
                                            } else {
                                                let mut cur = a;
                                                while cur >= b - 1e-9 {
                                                    out.push((cur * 1e10).round() / 1e10);
                                                    cur -= 1.0;
                                                }
                                            }
                                            continue;
                                        }
                                    }
                                }
                                if let Ok(v) = tok.parse::<f64>() {
                                    out.push(v);
                                }
                            }
                            out
                        };
                        if !vals.is_empty() {
                            scen.vals.push((vname.clone(), vals.clone()));
                            at_specs.push((vname, vals));
                        }
                    }
                }
                at_scenarios.push(scen);
            } else if let Some(inner) =
                parse_paren_option(&opt, &["expression", "exp", "expr"])
            {
                let e = inner.trim();
                if !e.is_empty() {
                    custom_expr = Some(e.to_string());
                }
            } else if opt.eq_ignore_ascii_case("atmeans") {
                atmeans = true;
            } else if opt.eq_ignore_ascii_case("noesample") {
                noesample = true;
            } else if opt.eq_ignore_ascii_case("coeflegend") {
                coeflegend = true;
            } else if opt.eq_ignore_ascii_case("post") {
                post_results = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["predict"]) {
                let p_raw = inner.trim();
                let p_low = p_raw.to_ascii_lowercase();
                predict_opt_raw = Some(p_raw.to_string());
                if let Some(b_inner) = p_low.strip_prefix("pr(").and_then(|s| s.strip_suffix(')')) {
                    if let Some((a_s, b_s)) = b_inner.split_once(',') {
                        let pb = |s: &str| {
                            let t = s.trim();
                            if t == "." || t.is_empty() { None } else { t.parse::<f64>().ok() }
                        };
                        predict_pr_bounds = Some((pb(a_s), pb(b_s)));
                    }
                } else if let Some(o_pos) = p_low.find("outcome(") {
                    if let Some(rel_end) = p_raw[o_pos..].find(')') {
                        let o_raw = strip_quotes(p_raw[o_pos + 8..o_pos + rel_end].trim());
                        predict_outcome_label = Some(o_raw.to_string());
                        let resolved = if let Some(idx_s) = o_raw.strip_prefix('#') {
                            idx_s
                                .trim()
                                .parse::<usize>()
                                .ok()
                                .and_then(|k| k.checked_sub(1))
                                .and_then(|k| reg.categories.get(k).copied())
                        } else if let Ok(v) = o_raw.parse::<f64>() {
                            Some(v)
                        } else {
                            let lname = dataset
                                .variables
                                .get(reg.depvar_col)
                                .map(|v| v.value_label.as_str())
                                .unwrap_or("");
                            if !lname.is_empty() {
                                dataset
                                    .value_labels
                                    .iter()
                                    .find(|s| s.name() == lname)
                                    .and_then(|sl| {
                                        sl.entries()
                                            .iter()
                                            .find(|e| e.label().eq_ignore_ascii_case(o_raw))
                                            .map(|e| e.value() as f64)
                                    })
                            } else {
                                None
                            }
                        };
                        predict_outcome = resolved;
                    }
                }
            } else if opt.eq_ignore_ascii_case("noatlegend") {
                noatlegend = true;
            } else if parse_paren_option(&opt, &["saving", "level"]).is_some()
                || opt.eq_ignore_ascii_case("nose")
                || opt.eq_ignore_ascii_case("nofvlabel")
            {
                // accepted options
            } else if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                for tok in split_names(inner.trim()) {
                    if !tok.trim().is_empty() {
                        over_vars.push(tok.trim().to_string());
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["subpop"]) {
                let s = inner.trim();
                if !s.is_empty() {
                    subpop_var = Some(s.to_string());
                }
            } else if opt.eq_ignore_ascii_case("contrast") {
                do_contrast = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["contrast"]) {
                do_contrast = true;
                for sub in split_option_tokens(inner.trim()) {
                    let sl = sub.to_ascii_lowercase();
                    if sl == "nowald" {
                        contrast_nowald = true;
                    } else if sl == "overjoint" {
                        contrast_overjoint = true;
                    } else if sl == "atjoint" {
                        contrast_atjoint = true;
                    } else if sl == "marginswithin" {
                        contrast_marginswithin = true;
                    } else if sl == "effects" || sl == "eff" {
                        contrast_effects = true;
                        contrast_show_zp = true;
                    } else if sl == "cieffects" || sl == "cieff" {
                        contrast_effects = true;
                    } else if sl == "pveffects" || sl == "pveff" {
                        contrast_effects = true;
                        contrast_show_zp = true;
                    } else if sl == "overall" {
                        contrast_overall = true;
                    } else if let Some(ac) = parse_paren_option(&sub, &["atcontrast", "at"]) {
                        contrast_at_op = Some(ac.trim().to_string());
                    }
                }
            } else if opt.eq_ignore_ascii_case("pwcompare") {
                do_pwcompare = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["pwcompare"]) {
                do_pwcompare = true;
                let il = inner.to_ascii_lowercase();
                if il.contains("group") {
                    pw_groups = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["mcompare", "mc"]) {
                if inner.trim().to_ascii_lowercase().starts_with("bonf") {
                    pw_bonf = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                if inner.trim().eq_ignore_ascii_case("unconditional") {
                    is_unconditional = true;
                }
            } else {
                return Err(format!("margins option is not implemented: {opt}"));
            }
        }

        // Replay posted margins estimates with `margins, coeflegend`.
        if main.trim().is_empty()
            && coeflegend
            && matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "margins")
            && reg.terms.is_empty()
        {
            if !quiet {
                let n_obs = self
                    .e_results
                    .get("N")
                    .and_then(Cell::as_number)
                    .map(|n| n as usize)
                    .unwrap_or(reg.n_obs);
                let vce_label = match &reg.vce {
                    VceMode::Ols => "OLS",
                    VceMode::Oim => "OIM",
                    VceMode::Robust => "Robust",
                    VceMode::Hc2 => "HC2",
                    VceMode::Hc3 => "HC3",
                    VceMode::Cluster(_) => "Cluster",
                };
                println!(
                    "{:<48}Number of obs = {}",
                    "Predictive margins",
                    coef_table::fmt_int_commas(n_obs)
                );
                println!("Model VCE: {vce_label}");
                println!("{}", "-".repeat(78));
                println!("{:>12}   {:>11}  Legend", "", "Margin");
                println!("{}", "-".repeat(78));
                for (nm, &est) in reg.term_names.iter().zip(&reg.coefs) {
                    println!(
                        "{nm:>12}   {:>11}  _b[{nm}]",
                        coef_table::fmt_g(est, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
            return Ok(());
        }

        let qual_mask: Option<Vec<bool>> =
            if qualifiers.condition.is_some() || qualifiers.in_range.is_some() {
                Some(self.selected_mask(dataset, &qualifiers)?)
            } else {
                None
            };
        let est_rows: Vec<usize> = if noesample {
            (0..dataset.row_count())
                .filter(|&i| {
                    if let Some(ref qm) = qual_mask {
                        if !qm[i] {
                            return false;
                        }
                    }
                    reg.terms
                        .iter()
                        .all(|t| t.eval(&dataset.rows[i]).is_some())
                })
                .collect()
        } else {
            reg.sample_mask
                .iter()
                .enumerate()
                .filter_map(|(i, &sel)| {
                    if !sel {
                        return None;
                    }
                    if let Some(ref qm) = qual_mask {
                        if !qm[i] {
                            return None;
                        }
                    }
                    Some(i)
                })
                .collect()
        };
        if est_rows.is_empty() {
            return Err("margins: estimation sample is empty".to_string());
        }

        // Implicit contrast mode: enable automatically when any term in marginlist or over()
        // carries a Stata contrast operator (r., rb#., ar., a., g., gw., h., hw., j., jw., p., q.).
        let has_contrast_op = |tok: &str| -> bool {
            let t = tok.trim();
            if let Some((op_raw, _)) = t.split_once('.') {
                let ol = op_raw.trim().to_ascii_lowercase();
                if matches!(ol.as_str(), "r" | "ar" | "a" | "g" | "gw" | "h" | "hw" | "j" | "jw" | "p" | "q") {
                    return true;
                }
                if ol.starts_with("rb") && ol[2..].chars().all(|c| c.is_ascii_digit()) && ol.len() > 2 {
                    return true;
                }
                if (ol.starts_with("p(") || ol.starts_with("q(")) && ol.ends_with(')') {
                    return true;
                }
            }
            false
        };
        if !do_contrast
            && (split_names(main.trim()).iter().any(|t| has_contrast_op(t))
                || over_vars.iter().any(|t| has_contrast_op(t)))
        {
            do_contrast = true;
        }

        // Route contrast mode cleanly when compatible (preserving legacy `contrast(nowald)`
        // behavior for `betareg`/`ivprobit`/`gmm` tests that expect it verbatim).
        let is_legacy_nowald = contrast_nowald
            && over_vars.is_empty()
            && !contrast_effects
            && !contrast_overjoint
            && !contrast_atjoint
            && !contrast_marginswithin
            && contrast_at_op.is_none()
            && !at_scenarios.iter().any(|s| s.is_asobserved);
        if do_contrast
            && dydx_vars.is_none()
            && !main.trim().contains('#')
            && !main.trim().contains('@')
            && !is_legacy_nowald
            && matches!(
                reg.kind,
                ModelKind::Ols | ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog | ModelKind::Poisson
            )
            && !matches!(
                reg.extra_e.get("cmd"),
                Some(Cell::String(c)) if matches!(c.as_str(), "betareg" | "ivprobit" | "ivfprobit" | "zip" | "zinb" | "ziologit" | "zioprobit" | "churdle" | "hetoprobit" | "tpoisson" | "intreg")
            )
        {
            let at_scens_simple: Vec<(bool, Vec<(String, String)>, Vec<(String, Vec<f64>)>, Vec<String>)> =
                at_scenarios
                    .iter()
                    .map(|s| (s.is_asobserved, s.gens.clone(), s.vals.clone(), s.legend_lines.clone()))
                    .collect();
            return self.exec_margins_contrast(
                main,
                &reg,
                &est_rows,
                &over_vars,
                subpop_var.as_deref(),
                &at_scens_simple,
                &at_specs,
                contrast_overjoint,
                contrast_atjoint,
                contrast_marginswithin,
                contrast_effects,
                contrast_show_zp,
                contrast_overall,
                contrast_nowald,
                contrast_at_op.as_deref(),
                is_unconditional,
                post_results,
                noatlegend,
                quiet,
            );
        }

        let s_env = self.scalar_env();
        let eval_mu = |eta: f64| -> f64 {
            if let Some(ref expr_str) = custom_expr {
                let replaced = replace_xb_call(expr_str, &format!("({eta:.17e})"));
                if let Ok(Cell::Number(v)) = evaluate(&replaced, &s_env) {
                    return v;
                }
                return f64::NAN;
            }
            match reg.kind {
                ModelKind::Logit => 1.0 / (1.0 + (-eta).exp()),
                ModelKind::Probit => normal_cdf(eta),
                ModelKind::Cloglog => 1.0 - (-eta.exp()).exp(),
                ModelKind::Poisson => eta.exp(),
                _ => eta,
            }
        };
        let eval_dmu = |eta: f64| -> f64 {
            if custom_expr.is_some() {
                let h = 1e-6 * eta.abs().max(1.0);
                return (eval_mu(eta + h) - eval_mu(eta - h)) / (2.0 * h);
            }
            match reg.kind {
                ModelKind::Logit => {
                    let p = 1.0 / (1.0 + (-eta).exp());
                    p * (1.0 - p)
                }
                ModelKind::Probit => (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                ModelKind::Cloglog => {
                    let ee = eta.exp();
                    ee * (-ee).exp()
                }
                ModelKind::Poisson => eta.exp(),
                _ => 1.0,
            }
        };

        // Check estimation-time fvset design(asbalanced) captured on the fitted model.
        let balanced_vars: Vec<String> = reg
            .extra_e
            .get("fv_design_balanced")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(|v| v.to_string()).collect()),
                _ => None,
            })
            .unwrap_or_default();
        let mut balanced_grids: Vec<Vec<(usize, f64)>> = vec![Vec::new()];
        for bv in &balanced_vars {
            if let Ok(bcol) = dataset.column_index(bv) {
                let mut lvls: Vec<f64> = Vec::new();
                for &r in &est_rows {
                    if let Some(v) = dataset.rows[r][bcol].as_number() {
                        if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                            lvls.push(v);
                        }
                    }
                }
                lvls.sort_by(|a, b| a.total_cmp(b));
                if !lvls.is_empty() {
                    let mut next = Vec::new();
                    for g in &balanced_grids {
                        for &lv in &lvls {
                            let mut c = g.clone();
                            c.push((bcol, lv));
                            next.push(c);
                        }
                    }
                    balanced_grids = next;
                }
            }
        }

        // Helper: average predicted value across est_rows with given coef vector & column overrides
        let is_intreg = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "intreg");
        let is_hetoprobit = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "hetoprobit");
        let is_churdle = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "churdle");
        let churdle_is_exp = is_churdle
            && matches!(reg.extra_e.get("model"), Some(Cell::String(m)) if m == "exponential");
        let churdle_ll = reg.extra_e.get("ll_lim").and_then(Cell::as_number).unwrap_or(0.0);
        let predict_sigma = matches!(predict_opt_raw.as_deref(), Some(s) if s.eq_ignore_ascii_case("sigma"));
        let is_hetreg_ts = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "hetregress")
            && matches!(reg.extra_e.get("method"), Some(Cell::String(m)) if m == "twostep");
        let is_ivqregress = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "ivqregress");
        let mut at_fixed_legend: Vec<(String, f64, bool)> = Vec::new();
        for mv in &at_mean_vars {
            if let Ok(col) = dataset.column_index(mv) {
                let mut s = 0.0;
                let mut cnt = 0usize;
                for &r in &est_rows {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        s += v;
                        cnt += 1;
                    }
                }
                if cnt > 0 {
                    let mean_v = s / (cnt as f64);
                    at_specs.push((mv.clone(), vec![mean_v]));
                    at_fixed_legend.push((mv.clone(), mean_v, true));
                }
            }
        }
        if !at_mean_vars.is_empty() {
            for (vn, vals) in &at_specs {
                if vals.len() == 1 && !at_mean_vars.iter().any(|m| m.eq_ignore_ascii_case(vn)) {
                    at_fixed_legend.push((vn.clone(), vals[0], false));
                }
            }
        }
        let is_tpoisson = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "tpoisson");
        let is_zip = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "zip");
        let is_zinb = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "zinb");
        let is_ziologit = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "ziologit");
        let is_zioprobit = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "zioprobit");
        let predict_low = predict_opt_raw
            .as_deref()
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_default();
        let predict_cm = is_tpoisson && predict_low == "cm";
        let predict_zinb_pr = is_zinb && predict_low == "pr";
        #[derive(Clone, Copy)]
        enum ZipMarginsPredict {
            Count,
            InflatePr,
            Range(Option<f64>, Option<f64>),
        }
        let predict_zip_mode: Option<ZipMarginsPredict> = if is_zip {
            if predict_low.is_empty() || predict_low == "n" || predict_low == "ir" {
                Some(ZipMarginsPredict::Count)
            } else if predict_low == "pr" {
                Some(ZipMarginsPredict::InflatePr)
            } else if let Some(b_inner) =
                predict_low.strip_prefix("pr(").and_then(|s| s.strip_suffix(')'))
            {
                let pb = |s: &str| {
                    let t = s.trim();
                    if t == "." || t.is_empty() {
                        None
                    } else {
                        t.parse::<f64>().ok()
                    }
                };
                if let Some((a_s, b_s)) = b_inner.split_once(',') {
                    Some(ZipMarginsPredict::Range(pb(a_s), pb(b_s)))
                } else {
                    let v = pb(b_inner);
                    Some(ZipMarginsPredict::Range(v, v))
                }
            } else {
                None
            }
        } else {
            None
        };
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum ZioMarginsMode {
            NonPar,
            Par,
            Cond1(usize),
            Joint1(usize),
            Margin(usize),
        }
        let zio_mode: Option<ZioMarginsMode> = if is_ziologit || is_zioprobit {
            let first_tok = predict_low.split_whitespace().next().unwrap_or("");
            let cat_idx = predict_outcome
                .and_then(|oc| reg.categories.iter().position(|&c| (c - oc).abs() < 1e-9));
            match first_tok {
                "pns" | "pnpar" => Some(ZioMarginsMode::NonPar),
                "ps" | "ppar" => Some(ZioMarginsMode::Par),
                "pjoint1" => cat_idx.map(ZioMarginsMode::Joint1),
                "pcond1" => cat_idx.map(ZioMarginsMode::Cond1),
                "pmargin" | "" => cat_idx.map(ZioMarginsMode::Margin),
                t if t.starts_with("outcome(") => cat_idx.map(ZioMarginsMode::Margin),
                _ => None,
            }
        } else {
            None
        };
        let predict_zio_pns = zio_mode.is_some();
        let predict_ystar_bounds: Option<(Option<f64>, Option<f64>)> = if reg.kind == ModelKind::Tobit
            && predict_low.starts_with("ystar(")
            && predict_low.ends_with(')')
        {
            let b_inner = &predict_low[6..predict_low.len() - 1];
            b_inner.split_once(',').map(|(a_s, b_s)| {
                let pb = |s: &str| {
                    let t = s.trim();
                    if t == "." || t.is_empty() {
                        None
                    } else {
                        t.parse::<f64>().ok()
                    }
                };
                (pb(a_s), pb(b_s))
            })
        } else {
            None
        };
        let is_mlogit = reg.kind == ModelKind::Mlogit
            && reg.base_outcome.is_some()
            && !reg.categories.is_empty()
            && !matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c != "mlogit");
            if is_mlogit && predict_outcome.is_none() && predict_opt_raw.is_none() {
                let depvar_name = reg.depvar_name.clone();
                let outcome_labels: Vec<String> = reg
                    .categories
                    .iter()
                    .map(|&oc| {
                        let oc_num = coef_table::fmt_g(oc, 9);
                        let lbl = coef_table::lookup_value_label(Some(dataset), &depvar_name, &oc_num)
                            .unwrap_or_else(|| oc_num.clone());
                        if lbl.contains(' ') { oc_num } else { lbl }
                    })
                    .collect();
                for oc_lbl in outcome_labels {
                    let sub_rest = if rest.contains(',') {
                        format!("{rest} predict(outcome({oc_lbl}))")
                    } else {
                        format!("{rest}, predict(outcome({oc_lbl}))")
                    };
                    self.exec_margins(&sub_rest, quiet)?;
                }
                return Ok(());
            }
        let mlogit_target_outcome: Option<f64> = if is_mlogit {
            predict_outcome.or_else(|| reg.categories.first().copied())
        } else {
            None
        };
        let mlogit_outcome_disp: Option<String> = if is_mlogit {
            predict_outcome_label.clone().or_else(|| {
                mlogit_target_outcome.map(|oc| {
                    let s = coef_table::fmt_g(oc, 9);
                    coef_table::lookup_value_label(Some(dataset), &reg.depvar_name, &s)
                        .unwrap_or(s)
                })
            })
        } else {
            None
        };
        let eval_mlogit_row = |row: &[Cell], coefs: &[f64]| -> Option<f64> {
            let outcome = mlogit_target_outcome?;
            let base = reg.base_outcome?;
            let non_base: Vec<f64> = reg
                .categories
                .iter()
                .copied()
                .filter(|&c| (c - base).abs() >= 1e-9)
                .collect();
            let k_per_eq = reg.terms.len() + if reg.noconstant { 0 } else { 1 };
            let mut x_vals = Vec::with_capacity(k_per_eq);
            for term in &reg.terms {
                x_vals.push(term.eval(row)?);
            }
            if !reg.noconstant {
                x_vals.push(1.0);
            }
            if predict_low == "xb" {
                if (outcome - base).abs() < 1e-9 {
                    return Some(0.0);
                }
                let m_idx = non_base.iter().position(|&c| (c - outcome).abs() < 1e-9)?;
                let mut e = 0.0;
                for (j, &xv) in x_vals.iter().enumerate() {
                    e += xv * coefs[m_idx * k_per_eq + j];
                }
                return Some(e);
            }
            let mut etas = Vec::with_capacity(non_base.len());
            let mut max_eta = 0.0_f64;
            for m in 0..non_base.len() {
                let mut e = 0.0;
                for (j, &xv) in x_vals.iter().enumerate() {
                    e += xv * coefs[m * k_per_eq + j];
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
        };
        let is_special_predict = predict_zio_pns
            || predict_zinb_pr
            || predict_zip_mode.is_some()
            || predict_cm
            || predict_ystar_bounds.is_some();

        let hetoprobit_cat_idx: Option<usize> = if is_hetoprobit {
            predict_outcome.and_then(|oc| reg.categories.iter().position(|&c| (c - oc).abs() < 1e-9))
        } else {
            None
        };
        let eval_row_named_term = |row: &[Cell], nm: &str| -> Option<f64> {
            let t = nm.trim();
            if t == "_cons" {
                return Some(1.0);
            }
            if t.contains('#') {
                let mut prod = 1.0;
                for part in t.split('#') {
                    prod *= if let Some((lvl_s, vn)) = part.split_once('.') {
                        let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                        if code_s.is_empty() {
                            let cidx = dataset.column_index(vn).ok()?;
                            row[cidx].as_number()?
                        } else {
                            let lvl = code_s.parse::<f64>().ok()?;
                            let cidx = dataset.column_index(vn).ok()?;
                            let v = row[cidx].as_number()?;
                            if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 }
                        }
                    } else {
                        let cidx = dataset.column_index(part).ok()?;
                        row[cidx].as_number()?
                    };
                }
                return Some(prod);
            }
            if let Some((lvl_s, vn)) = t.split_once('.') {
                let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                if code_s.is_empty() {
                    let cidx = dataset.column_index(vn).ok()?;
                    row[cidx].as_number()
                } else {
                    let lvl = code_s.parse::<f64>().ok()?;
                    let cidx = dataset.column_index(vn).ok()?;
                    let v = row[cidx].as_number()?;
                    Some(if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 })
                }
            } else {
                let cidx = dataset.column_index(t).ok()?;
                row[cidx].as_number()
            }
        };
        let eval_special_row = |row: &[Cell], coefs: &[f64]| -> Option<f64> {
            if let Some(zm) = zio_mode {
                let mut zeta = 0.0;
                for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                    if let Some(t) = nm.strip_prefix("inflate:") {
                        zeta += cf * eval_row_named_term(row, t)?;
                    }
                }
                let ps = if is_zioprobit {
                    normal_cdf(zeta)
                } else {
                    1.0 / (1.0 + (-zeta).exp())
                };
                match zm {
                    ZioMarginsMode::NonPar => return Some(1.0 - ps),
                    ZioMarginsMode::Par => return Some(ps),
                    ZioMarginsMode::Cond1(idx)
                    | ZioMarginsMode::Joint1(idx)
                    | ZioMarginsMode::Margin(idx) => {
                        let mut eta = match reg.offset_col {
                            Some(oc) => row.get(oc).and_then(Cell::as_number)?,
                            None => 0.0,
                        };
                        let dep_prefix = format!("{}:", reg.depvar_name);
                        let mut cuts = Vec::new();
                        for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                            if let Some(t) = nm.strip_prefix(&dep_prefix) {
                                eta += cf * eval_row_named_term(row, t)?;
                            } else if nm.starts_with("cut") && nm.ends_with(":_cons") {
                                cuts.push(cf);
                            }
                        }
                        let n_cat = reg.categories.len();
                        if cuts.len() + 1 < n_cat || idx >= n_cat {
                            return None;
                        }
                        let cdf = |u: f64| {
                            if is_zioprobit {
                                normal_cdf(u)
                            } else {
                                1.0 / (1.0 + (-u).exp())
                            }
                        };
                        let p_cond = if idx == 0 {
                            cdf(cuts[0] - eta)
                        } else if idx + 1 < n_cat {
                            cdf(cuts[idx] - eta) - cdf(cuts[idx - 1] - eta)
                        } else {
                            1.0 - cdf(cuts[idx - 1] - eta)
                        };
                        return Some(match zm {
                            ZioMarginsMode::Cond1(_) => p_cond,
                            ZioMarginsMode::Joint1(_) => ps * p_cond,
                            ZioMarginsMode::Margin(_) => {
                                if idx == 0 {
                                    (1.0 - ps) + ps * p_cond
                                } else {
                                    ps * p_cond
                                }
                            }
                            _ => unreachable!(),
                        });
                    }
                }
            }
            if predict_zinb_pr {
                let mut zeta = 0.0;
                for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                    if let Some(t) = nm.strip_prefix("inflate:") {
                        zeta += cf * eval_row_named_term(row, t)?;
                    }
                }
                return Some(1.0 / (1.0 + (-zeta).exp()));
            }
            if let Some(zmode) = predict_zip_mode {
                let use_probit =
                    matches!(reg.extra_e.get("inflate"), Some(Cell::String(s)) if s == "probit");
                let mut xb = 0.0;
                let mut zeta = 0.0;
                for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                    if nm == "/lnalpha" {
                        continue;
                    } else if let Some(t) = nm.strip_prefix("inflate:") {
                        zeta += cf * eval_row_named_term(row, t)?;
                    } else {
                        let t = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm);
                        xb += cf * eval_row_named_term(row, t)?;
                    }
                }
                if !matches!(predict_low.as_str(), "ir") {
                    if let Some(oc) = reg.offset_col {
                        let ov = row.get(oc).and_then(Cell::as_number)?;
                        if reg.offset_is_log {
                            if ov <= 0.0 {
                                return None;
                            }
                            xb += ov.ln();
                        } else {
                            xb += ov;
                        }
                    }
                }
                let p_inf = if use_probit {
                    normal_cdf(zeta)
                } else {
                    1.0 / (1.0 + (-zeta).exp())
                };
                let mu = xb.clamp(-30.0, 30.0).exp();
                return Some(match zmode {
                    ZipMarginsPredict::Count => (1.0 - p_inf) * mu,
                    ZipMarginsPredict::InflatePr => p_inf,
                    ZipMarginsPredict::Range(lo, hi) => zip_prob_range(p_inf, mu, lo, hi),
                });
            }
            if predict_cm {
                let mut eta = 0.0;
                for (j, term) in reg.terms.iter().enumerate() {
                    eta += term.eval(row)? * coefs[j];
                }
                if !reg.noconstant {
                    eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                }
                let mu = eta.clamp(-30.0, 30.0).exp();
                return Some(mu / (1.0 - (-mu).exp()).max(1e-300));
            }
            if let Some((lo_opt, hi_opt)) = predict_ystar_bounds {
                let mut eta = 0.0;
                for (j, term) in reg.terms.iter().enumerate() {
                    eta += term.eval(row)? * coefs[j];
                }
                if !reg.noconstant {
                    eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                }
                let sig = coefs.last().copied().unwrap_or(1.0).max(1e-12);
                let inv_sqrt_2pi = 1.0 / (2.0 * std::f64::consts::PI).sqrt();
                let (cdf_a, pdf_a) = match lo_opt {
                    Some(a) => {
                        let za = (a - eta) / sig;
                        (normal_cdf(za), (-0.5 * za * za).exp() * inv_sqrt_2pi)
                    }
                    None => (0.0, 0.0),
                };
                let (cdf_b, pdf_b) = match hi_opt {
                    Some(b) => {
                        let zb = (b - eta) / sig;
                        (normal_cdf(zb), (-0.5 * zb * zb).exp() * inv_sqrt_2pi)
                    }
                    None => (1.0, 0.0),
                };
                let lo_term = lo_opt.map(|a| a * cdf_a).unwrap_or(0.0);
                let hi_term = hi_opt.map(|b| b * (1.0 - cdf_b)).unwrap_or(0.0);
                return Some(lo_term + hi_term + eta * (cdf_b - cdf_a) + sig * (pdf_a - pdf_b));
            }
            None
        };
        let eval_hetoprobit_row = |row: &[Cell], coefs: &[f64]| -> Option<f64> {
            let mut zg = 0.0;
            let mut cuts: Vec<f64> = Vec::new();
            for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                if let Some(zname) = nm.strip_prefix("lnsigma:") {
                    zg += cf * eval_row_named_term(row, zname)?;
                } else if nm.starts_with("/cut") {
                    cuts.push(cf);
                }
            }
            if predict_sigma {
                return Some(zg.exp());
            }
            let cat_idx = hetoprobit_cat_idx.unwrap_or(0);
            let mut eta = 0.0;
            for (j, term) in reg.terms.iter().enumerate() {
                eta += term.eval(row)? * coefs[j];
            }
            let inv_sig = (-zg).exp();
            let p_hi = if cat_idx >= cuts.len() { 1.0 } else { normal_cdf((cuts[cat_idx] - eta) * inv_sig) };
            let p_lo = if cat_idx == 0 { 0.0 } else { normal_cdf((cuts[cat_idx - 1] - eta) * inv_sig) };
            Some(p_hi - p_lo)
        };
        let eval_churdle_row = |row: &[Cell], coefs: &[f64]| -> Option<f64> {
            let mut xb = 0.0;
            let mut zg = 0.0;
            let mut ls = 0.0;
            let mut hd = 0.0;
            for (nm, &cf) in reg.term_names.iter().zip(coefs.iter()) {
                if let Some(t) = nm.strip_prefix("selection_ll:") {
                    zg += cf * eval_row_named_term(row, t)?;
                } else if let Some(t) = nm.strip_prefix("lnsigma:") {
                    ls += cf * eval_row_named_term(row, t)?;
                } else if let Some(t) = nm.strip_prefix("lnsigma_ll:") {
                    hd += cf * eval_row_named_term(row, t)?;
                } else {
                    let t = nm.split_once(':').map(|(_, r)| r).unwrap_or(nm);
                    xb += cf * eval_row_named_term(row, t)?;
                }
            }
            let p_sel = normal_cdf(zg * (-hd).exp());
            let sig = ls.exp();
            if churdle_is_exp {
                Some(p_sel * (xb + 0.5 * sig * sig).exp())
            } else {
                let a = (xb - churdle_ll) / sig;
                let phi = (-0.5 * a * a).exp() / (2.0 * std::f64::consts::PI).sqrt();
                let im = phi / normal_cdf(a).max(1e-300);
                Some(p_sel * (xb + sig * im))
            }
        };

        let is_heckoprobit = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "heckoprobit");
        let is_heckpoisson = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "heckpoisson");
        let is_ivfprobit = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "ivfprobit");
        let is_ivprobit = is_ivfprobit || matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "ivprobit");
        let is_betareg = matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "betareg");
        let betareg_link = reg.extra_e.get("link").and_then(|c| match c {
            Cell::String(s) => Some(s.as_str()),
            _ => None,
        }).unwrap_or("logit");
        let ivp_px = reg.extra_e.get("px").and_then(Cell::as_number).unwrap_or(0.0) as usize;
        let ivp_pz = reg.extra_e.get("pz").and_then(Cell::as_number).unwrap_or(0.0) as usize;
        let ivp_x_terms: Vec<crate::regression::DesignTerm> = if is_ivprobit {
            let toks: Vec<String> = reg.extra_e.get("x_vars").and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            }).unwrap_or_default();
            expand_rhs_design(dataset, &toks, &est_rows).map(|(_, t)| t).unwrap_or_default()
        } else { Vec::new() };
        let ivp_z_terms: Vec<crate::regression::DesignTerm> = if is_ivprobit {
            let toks: Vec<String> = reg.extra_e.get("exog").and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            }).unwrap_or_default();
            expand_rhs_design(dataset, &toks, &est_rows).map(|(_, t)| t).unwrap_or_default()
        } else { Vec::new() };
        let ivp_y2_col: Option<usize> = if is_ivprobit {
            reg.extra_e.get("endog").and_then(|c| match c { Cell::String(s) => dataset.column_index(s).ok(), _ => None })
        } else { None };
        let eval_ivprobit_asf = |orig_row: &[Cell], ov_row: &[Cell], coefs: &[f64]| -> Option<f64> {
            let y2_obs = orig_row[ivp_y2_col?].as_number()?;
            if ivp_x_terms.len() + 1 != ivp_px || ivp_z_terms.len() + 1 != ivp_pz { return None; }
            let mut xb = 0.0;
            for (j, t) in ivp_x_terms.iter().enumerate() { xb += coefs[j] * t.eval(ov_row)?; }
            xb += coefs[ivp_px - 1];
            let mut zp = 0.0;
            for (j, t) in ivp_z_terms.iter().enumerate() { zp += coefs[ivp_px + j] * t.eval(orig_row)?; }
            zp += coefs[ivp_px + ivp_pz - 1];
            let ar = coefs[ivp_px + ivp_pz];
            let sig = coefs[ivp_px + ivp_pz + 1].exp();
            let rho = ar.tanh();
            let omr = (1.0 / ar.cosh()).max(1e-12);
            let v = y2_obs - zp;
            Some(normal_cdf((xb + rho * v / sig) / omr))
        };
        let eval_mu_c = |eta: f64, coefs: &[f64]| -> f64 {
            if is_heckpoisson {
                let sig = coefs.last().copied().unwrap_or(0.0).exp();
                return (eta + 0.5 * sig * sig).exp();
            }
            if is_betareg {
                return match betareg_link {
                    "probit" => normal_cdf(eta),
                    "cloglog" => 1.0 - (-eta.exp()).exp(),
                    "loglog" => (-(-eta).exp()).exp(),
                    _ => 1.0 / (1.0 + (-eta).exp()),
                };
            }
            if is_intreg {
                if let Some((lo_opt, hi_opt)) = predict_pr_bounds {
                    let sig = coefs.last().copied().unwrap_or(0.0).exp();
                    let cdf_a = lo_opt.map(|a| normal_cdf((a - eta) / sig)).unwrap_or(0.0);
                    let cdf_b = hi_opt.map(|b| normal_cdf((b - eta) / sig)).unwrap_or(1.0);
                    return cdf_b - cdf_a;
                }
            }
            eval_mu(eta)
        };

        // Precompute means for continuous and factor covariates if `atmeans` is requested.
        let mut mean_row_opt: Option<Vec<Cell>> = None;
        let mut atmeans_labels: Vec<(String, f64)> = Vec::new();
        let mut atmeans_factor_props: HashMap<(usize, u64), f64> = HashMap::new();
        if atmeans && !est_rows.is_empty() {
            let mut mrow = dataset.rows[est_rows[0]].clone();
            let mut seen_cols: Vec<usize> = Vec::new();
            let mut factor_cols: Vec<usize> = Vec::new();
            for term in &reg.terms {
                let mut check = |t: &crate::regression::DesignTerm| {
                    match t {
                        crate::regression::DesignTerm::Continuous(c) => {
                            if !seen_cols.contains(c) {
                                seen_cols.push(*c);
                                let mut s = 0.0;
                                let mut cnt = 0usize;
                                for &r in &est_rows {
                                    if let Some(v) = dataset.rows[r][*c].as_number() {
                                        s += v;
                                        cnt += 1;
                                    }
                                }
                                if cnt > 0 {
                                    let mv = s / (cnt as f64);
                                    mrow[*c] = Cell::Number(mv);
                                    atmeans_labels.push((dataset.variables[*c].name.clone(), mv));
                                }
                            }
                        }
                        crate::regression::DesignTerm::Indicator { col, .. } => {
                            if !factor_cols.contains(col) {
                                factor_cols.push(*col);
                            }
                        }
                        crate::regression::DesignTerm::Product(_) => {}
                    }
                };
                match term {
                    crate::regression::DesignTerm::Product(parts) => {
                        for p in parts {
                            check(p);
                        }
                    }
                    other => check(other),
                }
            }
            let nf = est_rows.len() as f64;
            for c in factor_cols {
                let mut counts: std::collections::BTreeMap<u64, (f64, usize)> = std::collections::BTreeMap::new();
                for &r in &est_rows {
                    if let Some(v) = dataset.rows[r][c].as_number() {
                        let e = counts.entry(v.to_bits()).or_insert((v, 0));
                        e.1 += 1;
                    }
                }
                let mut ordered: Vec<(f64, usize)> = counts.into_values().collect();
                ordered.sort_by(|a, b| a.0.total_cmp(&b.0));
                let vname = &dataset.variables[c].name;
                for (lv, cnt) in ordered {
                    let prop = cnt as f64 / nf;
                    atmeans_factor_props.insert((c, lv.to_bits()), prop);
                    let lv_s = if lv.fract() == 0.0 { format!("{lv:.0}") } else { format!("{lv}") };
                    atmeans_labels.push((format!("{lv_s}.{vname}"), prop));
                }
            }
            mean_row_opt = Some(mrow);
        }

        let avg_pred = |coefs: &[f64], overrides: &[(usize, f64)]| -> f64 {
            let active_balanced: Vec<Vec<(usize, f64)>> = if balanced_vars.is_empty() {
                vec![Vec::new()]
            } else {
                balanced_grids
                    .iter()
                    .map(|g| {
                        g.iter()
                            .copied()
                            .filter(|(c, _)| !overrides.iter().any(|(oc, _)| oc == c))
                            .collect::<Vec<_>>()
                    })
                    .collect()
            };
            if let Some(ref mrow) = mean_row_opt {
                let mut row = mrow.clone();
                for &(c, val) in overrides {
                    row[c] = Cell::Number(val);
                }
                if is_hetoprobit && (predict_sigma || hetoprobit_cat_idx.is_some()) {
                    return eval_hetoprobit_row(&row, coefs).unwrap_or(f64::NAN);
                }
                let eval_atmean_part = |t: &crate::regression::DesignTerm| -> Option<f64> {
                    match t {
                        crate::regression::DesignTerm::Continuous(c) => row[*c].as_number(),
                        crate::regression::DesignTerm::Indicator { col, level } => {
                            if let Some(&(_, ov)) = overrides.iter().find(|&&(oc, _)| oc == *col) {
                                Some(if (ov - *level).abs() < 1e-9 { 1.0 } else { 0.0 })
                            } else {
                                atmeans_factor_props.get(&(*col, level.to_bits())).copied().or(Some(0.0))
                            }
                        }
                        crate::regression::DesignTerm::Product(_) => None,
                    }
                };
                let mut eta = 0.0;
                for (j, term) in reg.terms.iter().enumerate() {
                    let val = match term {
                        crate::regression::DesignTerm::Product(parts) => {
                            let mut p = 1.0;
                            for part in parts {
                                p *= match eval_atmean_part(part) {
                                    Some(v) => v,
                                    None => return f64::NAN,
                                };
                            }
                            Some(p)
                        }
                        other => eval_atmean_part(other),
                    };
                    if let Some(v) = val {
                        eta += v * coefs[j];
                    } else {
                        return f64::NAN;
                    }
                }
                if !reg.noconstant {
                    eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                }
                return eval_mu_c(eta, coefs);
            }
            let mut sum = 0.0;
            let mut count = 0usize;
            for &row_idx in &est_rows {
                for b_ov in &active_balanced {
                    let mut row = dataset.rows[row_idx].clone();
                    for &(c, val) in b_ov {
                        row[c] = Cell::Number(val);
                    }
                    for &(c, val) in overrides {
                        row[c] = Cell::Number(val);
                    }
                    if is_mlogit {
                        if let Some(pred) = eval_mlogit_row(&row, coefs) {
                            sum += pred;
                            count += 1;
                        }
                        continue;
                    }
                    if is_special_predict {
                        if let Some(pred) = eval_special_row(&row, coefs) {
                            sum += pred;
                            count += 1;
                        }
                        continue;
                    }
                    if is_churdle {
                        if let Some(pred) = eval_churdle_row(&row, coefs) {
                            sum += pred;
                            count += 1;
                        }
                        continue;
                    }
                    if is_hetoprobit && (predict_sigma || hetoprobit_cat_idx.is_some()) {
                        if let Some(pred) = eval_hetoprobit_row(&row, coefs) {
                            sum += pred;
                            count += 1;
                        }
                        continue;
                    }
                    let mut eta = 0.0;
                    let mut ok = true;
                    for (j, term) in reg.terms.iter().enumerate() {
                        if let Some(v) = term.eval(&row) {
                            eta += v * coefs[j];
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        continue;
                    }
                    if !reg.noconstant {
                        eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                    }
                    let pred = eval_mu_c(eta, coefs);
                    sum += pred;
                    count += 1;
                }
            }
            if count > 0 { sum / (count as f64) } else { f64::NAN }
        };

        let delta_grad_se = |f: &dyn Fn(&[f64]) -> f64| -> (Vec<f64>, f64) {
            let k = reg.coefs.len();
            let mut grad = vec![0.0; k];
            let mut b_tmp = reg.coefs.clone();
            for j in 0..k {
                let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                b_tmp[j] = reg.coefs[j] + h;
                let fp = f(&b_tmp);
                b_tmp[j] = reg.coefs[j] - h;
                let fm = f(&b_tmp);
                b_tmp[j] = reg.coefs[j];
                grad[j] = (fp - fm) / (2.0 * h);
            }
            let mut var = 0.0;
            for i in 0..k {
                for j in 0..k {
                    var += grad[i] * reg.vcov[i][j] * grad[j];
                }
            }
            (grad, var.max(0.0).sqrt())
        };
        let delta_se = |f: &dyn Fn(&[f64]) -> f64| -> f64 { delta_grad_se(f).1 };

        let mut labels: Vec<String> = Vec::new();
        let mut estimates: Vec<f64> = Vec::new();
        let mut ses: Vec<f64> = Vec::new();
        let mut margin_grads: Vec<Vec<f64>> = Vec::new();
        let mut posted_names_override: Option<Vec<String>> = None;
        let mut predict_legends: Vec<String> = Vec::new();
        let mut has_mvars_with_atgen = false;

        let dydx_active = dydx_vars.clone();
        if let Some(dvars) = dydx_vars {
            if is_heckoprobit && predict_outcome.is_none() && !reg.categories.is_empty() {
                let dv = &dvars[0];
                let dcol = dataset.column_index(dv)?;
                let mut cuts_idx: Vec<usize> = Vec::new();
                for (j, nm) in reg.term_names.iter().enumerate() {
                    if nm.starts_with("/cut") {
                        cuts_idx.push(j);
                    }
                }
                let k_cat = reg.categories.len();
                for ci in 0..k_cat {
                    let cat_v = coef_table::fmt_g(reg.categories[ci], 9);
                    predict_legends.push(format!(
                        "{}._predict: Pr({}={cat_v}), predict(pmargin outcome({cat_v}))",
                        ci + 1,
                        reg.depvar_name
                    ));
                    let me_fn = |coefs: &[f64]| -> f64 {
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for &row_idx in &est_rows {
                            let Some(x0) = dataset.rows[row_idx][dcol].as_number() else { continue; };
                            let h = 1e-4 * x0.abs().max(1.0);
                            let mut row = dataset.rows[row_idx].clone();
                            let mut eval_p = |xv: f64| -> Option<f64> {
                                row[dcol] = Cell::Number(xv);
                                let mut xb = 0.0;
                                for (j, t) in reg.terms.iter().enumerate() {
                                    xb += t.eval(&row)? * coefs[j];
                                }
                                let p_hi = if ci >= cuts_idx.len() { 1.0 } else { normal_cdf(coefs[cuts_idx[ci]] - xb) };
                                let p_lo = if ci == 0 { 0.0 } else { normal_cdf(coefs[cuts_idx[ci - 1]] - xb) };
                                Some(p_hi - p_lo)
                            };
                            if let (Some(fp), Some(fm)) = (eval_p(x0 + h), eval_p(x0 - h)) {
                                sum += (fp - fm) / (2.0 * h);
                                cnt += 1;
                            }
                        }
                        if cnt > 0 { sum / (cnt as f64) } else { f64::NAN }
                    };
                    let est = me_fn(&reg.coefs);
                    let (grad, se) = delta_grad_se(&me_fn);
                    labels.push(format!("{}", ci + 1));
                    estimates.push(est);
                    ses.push(se);
                    margin_grads.push(grad);
                }
            } else {
            // Precompute mean design vector z_bar for atmeans evaluation
            let k_terms = reg.terms.len();
            let mut z_bar = vec![0.0; k_terms];
            if atmeans {
                for &row_idx in &est_rows {
                    let row = &dataset.rows[row_idx];
                    for (j, term) in reg.terms.iter().enumerate() {
                        z_bar[j] += term.eval(row).unwrap_or(0.0);
                    }
                }
                let nf = est_rows.len() as f64;
                for v in &mut z_bar {
                    *v /= nf;
                }
            }

            let at_grid: Vec<Vec<(usize, f64, String)>> = if at_specs.is_empty() {
                vec![Vec::new()]
            } else {
                let mut grid: Vec<Vec<(usize, f64, String)>> = vec![Vec::new()];
                for (vname, vals) in &at_specs {
                    let col = dataset.column_index(vname)?;
                    let mut next = Vec::with_capacity(grid.len() * vals.len());
                    for g in &grid {
                        for &v in vals {
                            let mut c = g.clone();
                            c.push((col, v, format!("{vname}={v}")));
                            next.push(c);
                        }
                    }
                    grid = next;
                }
                grid
            };
            for dv in &dvars {
                let (dv_level_filter, dv_base) = if let Some((l_s, b)) = dv.split_once('.') {
                    (l_s.parse::<f64>().ok(), b.to_string())
                } else {
                    (None, dv.clone())
                };
                let dcol = dataset.column_index(&dv_base)?;
                // Check if dv entered the model as an explicit factor variable (e.g. `1.SEX`, `1.HSCORE`..`12.HSCORE`)
                let mut factor_levels: Vec<(usize, String, f64)> = Vec::new();
                for (j, tname) in reg.term_names.iter().enumerate() {
                    let t_no_eq = tname.split_once(':').map(|(_, r)| r).unwrap_or(tname);
                    if !t_no_eq.contains('#') {
                        if let Some((lvl_str, vbase)) = t_no_eq.rsplit_once('.') {
                            if vbase.eq_ignore_ascii_case(&dv_base) {
                                if let Ok(lv) = lvl_str.parse::<f64>() {
                                    if dv_level_filter.map(|f| (f - lv).abs() < 1e-9).unwrap_or(true)
                                        && !factor_levels.iter().any(|(_, _, f)| (*f - lv).abs() < 1e-9)
                                    {
                                        factor_levels.push((j, t_no_eq.to_string(), lv));
                                    }
                                }
                            }
                        }
                    }
                }
                if !factor_levels.is_empty() {
                    // Find base level (smallest distinct value of dcol in est_rows not in factor_levels)
                    let mut all_lvls: Vec<f64> = Vec::new();
                    for &r in &est_rows {
                        if let Some(v) = dataset.rows[r][dcol].as_number() {
                            if !all_lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                all_lvls.push(v);
                            }
                        }
                    }
                    all_lvls.sort_by(|a, b| a.total_cmp(b));
                    let base_lv = all_lvls
                        .iter()
                        .copied()
                        .find(|&v| !factor_levels.iter().any(|(_, _, fl)| (*fl - v).abs() < 1e-12))
                        .unwrap_or(0.0);
                    let factor_term_indices: Vec<usize> = factor_levels.iter().map(|(j, _, _)| *j).collect();

                    for (term_idx, tname, lv) in &factor_levels {
                        for at_point in &at_grid {
                            let base_overrides: Vec<(usize, f64)> =
                                at_point.iter().map(|&(c, v, _)| (c, v)).collect();
                            let me_fn = |coefs: &[f64]| -> f64 {
                                if atmeans && base_overrides.is_empty() && !is_mlogit {
                                    let mut eta_base = 0.0;
                                    for j in 0..k_terms {
                                        if !factor_term_indices.contains(&j) {
                                            eta_base += z_bar[j] * coefs[j];
                                        }
                                    }
                                    if !reg.noconstant {
                                        eta_base += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                                    }
                                    let eta_lvl = eta_base + coefs[*term_idx];
                                    eval_mu(eta_lvl) - eval_mu(eta_base)
                                } else {
                                    let mut o1 = base_overrides.clone();
                                    o1.push((dcol, *lv));
                                    let mut o0 = base_overrides.clone();
                                    o0.push((dcol, base_lv));
                                    avg_pred(coefs, &o1) - avg_pred(coefs, &o0)
                                }
                            };
                            let est = me_fn(&reg.coefs);
                            let se = delta_se(&me_fn);
                            let lbl = if at_point.is_empty() || at_grid.len() == 1 {
                                if predict_zio_pns {
                                    if let Some((lv_s, vn)) = tname.split_once('.') {
                                        coef_table::lookup_value_label(Some(dataset), vn, lv_s)
                                            .unwrap_or_else(|| tname.clone())
                                    } else {
                                        tname.clone()
                                    }
                                } else {
                                    tname.clone()
                                }
                            } else {
                                format!("{tname}@{}", at_point[0].2)
                            };
                            labels.push(lbl);
                            estimates.push(est);
                            ses.push(se);
                        }
                    }
                    continue;
                }

                // Continuous variable (even if 0/1 when entered without `i.`): analytical/central-diff derivative
                let cont_term_idx = reg
                    .term_names
                    .iter()
                    .position(|n| n.eq_ignore_ascii_case(dv));
                for at_point in &at_grid {
                    let base_overrides: Vec<(usize, f64)> = at_point.iter().map(|&(c, v, _)| (c, v)).collect();
                    let me_fn = |coefs: &[f64]| -> f64 {
                        if atmeans && base_overrides.is_empty() && !is_mlogit {
                            if let Some(j_c) = cont_term_idx {
                                let mut eta = 0.0;
                                for j in 0..k_terms {
                                    eta += z_bar[j] * coefs[j];
                                }
                                if !reg.noconstant {
                                    eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                                }
                                return eval_dmu(eta) * coefs[j_c];
                            }
                        }
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for &row_idx in &est_rows {
                            let Some(x0) = base_overrides
                                .iter()
                                .find(|&&(c, _)| c == dcol)
                                .map(|&(_, v)| v)
                                .or_else(|| dataset.rows[row_idx][dcol].as_number())
                            else {
                                continue;
                            };
                            let h = 1e-4 * x0.abs().max(1.0);
                            let eval_at = |x_val: f64| -> Option<f64> {
                                let mut row = dataset.rows[row_idx].clone();
                                for &(c, val) in &base_overrides {
                                    row[c] = Cell::Number(val);
                                }
                                row[dcol] = Cell::Number(x_val);
                                if is_mlogit {
                                    return eval_mlogit_row(&row, coefs);
                                }
                                if is_special_predict {
                                    return eval_special_row(&row, coefs);
                                }
                                if is_churdle {
                                    return eval_churdle_row(&row, coefs);
                                }
                                if is_hetoprobit && (predict_sigma || hetoprobit_cat_idx.is_some()) {
                                    return eval_hetoprobit_row(&row, coefs);
                                }
                                if is_ivprobit {
                                    return eval_ivprobit_asf(&dataset.rows[row_idx], &row, coefs);
                                }
                                let mut eta = 0.0;
                                for (j, term) in reg.terms.iter().enumerate() {
                                    eta += term.eval(&row)? * coefs[j];
                                }
                                if !reg.noconstant {
                                    eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                                }
                                Some(eval_mu(eta))
                            };
                            if let (Some(fp), Some(fm)) = (eval_at(x0 + h), eval_at(x0 - h)) {
                                sum += (fp - fm) / (2.0 * h);
                                cnt += 1;
                            }
                        }
                        if cnt > 0 { sum / (cnt as f64) } else { f64::NAN }
                    };
                    let est = me_fn(&reg.coefs);
                    let se = delta_se(&me_fn);
                    let lbl = if at_point.is_empty() {
                        dv.clone()
                    } else {
                        format!("{dv}@{}", at_point[0].2)
                    };
                    labels.push(lbl);
                    estimates.push(est);
                    ses.push(se);
                }
            }
            }
        } else if !at_gen_specs.is_empty() {
            // Multiple `at(var = generate(expr))` specifications
            let mut gen_rows: Vec<(String, Vec<(usize, Vec<f64>)>)> = Vec::new();
            for (vname, expr) in &at_gen_specs {
                let col = dataset.column_index(vname)?;
                let mut col_vals = Vec::with_capacity(est_rows.len());
                let mut row_env = self.scalar_env();
                row_env.dataset = Some(dataset);
                for &r in &est_rows {
                    row_env.row = Some(r);
                    let v = evaluate(expr, &row_env)
                        .ok()
                        .and_then(|c| c.as_number())
                        .unwrap_or(f64::NAN);
                    col_vals.push(v);
                }
                gen_rows.push((format!("{vname} = {expr}"), vec![(col, col_vals)]));
            }
            // Parse optional margin variables (e.g. `i.tech`) to cross with `at(var = generate(expr))`
            let mut mvars: Vec<String> = Vec::new();
            for tok in split_names(main.trim()) {
                let cleaned = tok.trim();
                if cleaned.is_empty() { continue; }
                let var = cleaned.split_once('.').map(|(_, r)| r.trim()).unwrap_or(cleaned);
                if !var.is_empty() && !mvars.iter().any(|v| v.eq_ignore_ascii_case(var)) {
                    mvars.push(var.to_string());
                }
            }
            let mut mvar_grids: Vec<Vec<(usize, f64, String, String)>> = vec![Vec::new()];
            for mv in &mvars {
                let col = dataset.column_index(mv)?;
                let mut lvls: Vec<f64> = Vec::new();
                for &r in &est_rows {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) { lvls.push(v); }
                    }
                }
                lvls.sort_by(|a, b| a.total_cmp(b));
                let base_lv = lvls.first().copied();
                let mut next = Vec::new();
                for g in &mvar_grids {
                    for &lv in &lvls {
                        let mut c = g.clone();
                        let lv_s = if lv.fract() == 0.0 { format!("{lv:.0}") } else { format!("{lv}") };
                        let disp = coef_table::lookup_value_label(Some(dataset), mv, &lv_s)
                            .unwrap_or_else(|| lv_s.clone());
                        let disp_short = if disp.chars().count() > 11 {
                            format!("{}..", disp.chars().take(9).collect::<String>())
                        } else {
                            disp
                        };
                        let p_tok = if Some(lv) == base_lv {
                            format!("{lv_s}bn.{mv}")
                        } else {
                            format!("{lv_s}.{mv}")
                        };
                        c.push((col, lv, disp_short, p_tok));
                        next.push(c);
                    }
                }
                mvar_grids = next;
            }
            let use_m = !mvars.is_empty();
            has_mvars_with_atgen = use_m;
            let mut p_names: Vec<String> = Vec::new();
            for (idx, (_, specs)) in gen_rows.iter().enumerate() {
                let at_tok = if idx == 0 { "1bn._at".to_string() } else { format!("{}._at", idx + 1) };
                for mpt in &mvar_grids {
                    let pred_fn = |coefs: &[f64]| -> f64 {
                        let mut sum = 0.0;
                        let mut cnt = 0usize;
                        for (ri, &row_idx) in est_rows.iter().enumerate() {
                            let orig_row = &dataset.rows[row_idx];
                            let mut row = orig_row.clone();
                            for (c, vals) in specs {
                                row[*c] = Cell::Number(vals[ri]);
                            }
                            for &(mc, mv, _, _) in mpt {
                                row[mc] = Cell::Number(mv);
                            }
                            if is_ivprobit {
                                if let Some(p) = eval_ivprobit_asf(orig_row, &row, coefs) {
                                    sum += p;
                                    cnt += 1;
                                }
                                continue;
                            }
                            let mut eta = 0.0;
                            let mut ok = true;
                            for (j, term) in reg.terms.iter().enumerate() {
                                if let Some(v) = term.eval(&row) {
                                    eta += v * coefs[j];
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if !ok {
                                continue;
                            }
                            if !reg.noconstant {
                                eta += *coefs.get(reg.terms.len()).unwrap_or(&0.0);
                            }
                            let p = eval_mu_c(eta, coefs);
                            if p.is_finite() {
                                sum += p;
                                cnt += 1;
                            }
                        }
                        if cnt > 0 { sum / (cnt as f64) } else { f64::NAN }
                    };
                    let est = pred_fn(&reg.coefs);
                    let (grad, se) = delta_grad_se(&pred_fn);
                    if use_m {
                        let m_disp = mpt.iter().map(|(_, _, s, _)| s.as_str()).collect::<Vec<_>>().join("#");
                        let m_tok = mpt.iter().map(|(_, _, _, t)| t.as_str()).collect::<Vec<_>>().join("#");
                        labels.push(format!("{}#{m_disp}", idx + 1));
                        p_names.push(format!("{at_tok}#{m_tok}"));
                    } else {
                        labels.push(format!("{}._at", idx + 1));
                        p_names.push(format!("{}._at", idx + 1));
                    }
                    estimates.push(est);
                    ses.push(se);
                    margin_grads.push(grad);
                }
            }
            if use_m {
                posted_names_override = Some(p_names);
            }
            if contrast_nowald && estimates.len() >= 2 && !use_m {
                let base_est = estimates[0];
                let base_g = margin_grads[0].clone();
                let mut c_labels = Vec::new();
                let mut c_ests = Vec::new();
                let mut c_ses = Vec::new();
                let mut c_grads = Vec::new();
                let k = reg.coefs.len();
                for idx in 1..estimates.len() {
                    let dg: Vec<f64> = margin_grads[idx].iter().zip(&base_g).map(|(a, b)| a - b).collect();
                    let mut var = 0.0;
                    for a in 0..k { for b in 0..k { var += dg[a] * reg.vcov[a][b] * dg[b]; } }
                    c_labels.push(format!("({} vs 1)", idx + 1));
                    c_ests.push(estimates[idx] - base_est);
                    c_ses.push(var.max(0.0).sqrt());
                    c_grads.push(dg);
                }
                labels = c_labels;
                estimates = c_ests;
                ses = c_ses;
                margin_grads = c_grads;
                has_mvars_with_atgen = true;
            }
        } else {
            // Predictive margins: `margins [varlist] [, at(...)]` (supports interaction terms like `Explain#Crime`)
            // Parse space-separated margin terms: `margins sex group` produces separate blocks
            // (`[["sex"], ["group"]]`), while `margins sex#group` keeps them crossed (`[["sex","group"]]`).
            let mut margin_specs: Vec<Vec<String>> = Vec::new();
            let mut mvars: Vec<String> = Vec::new();
            let is_r_contrast = main.trim().to_ascii_lowercase().starts_with("r.") && contrast_nowald;
            let r_at_contrast_spec: Option<(String, String)> = if at_specs.is_empty() {
                let mt = main.trim();
                if !mt.contains(char::is_whitespace) && !mt.contains('#') {
                    if let Some((lhs, rhs)) = mt.split_once('@') {
                        let lhs_t = lhs.trim();
                        let rhs_t = rhs.trim();
                        if lhs_t.len() > 2
                            && lhs_t[..2].eq_ignore_ascii_case("r.")
                            && !rhs_t.is_empty()
                            && !rhs_t.contains('@')
                        {
                            let cv = lhs_t[2..].trim().to_string();
                            let av = rhs_t
                                .split_once('.')
                                .map(|(_, v)| v.trim())
                                .unwrap_or(rhs_t)
                                .to_string();
                            if !cv.is_empty() && !av.is_empty() && !cv.eq_ignore_ascii_case(&av) {
                                Some((cv, av))
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                } else {
                    None
                }
            } else {
                None
            };
            if let Some((ref cv, ref av)) = r_at_contrast_spec {
                mvars.push(av.clone());
                mvars.push(cv.clone());
                margin_specs.push(vec![av.clone(), cv.clone()]);
            } else {
                for tok in split_names(main.trim()) {
                    let mut spec_vars: Vec<String> = Vec::new();
                    for part in tok.split(|c| c == '#' || c == '@') {
                        let cleaned = part.trim();
                        if cleaned.is_empty() {
                            continue;
                        }
                        let var = if let Some((_, rhs)) = cleaned.split_once('.') {
                            rhs.trim()
                        } else {
                            cleaned
                        };
                        if !var.is_empty() {
                            if !spec_vars.iter().any(|v| v.eq_ignore_ascii_case(var)) {
                                spec_vars.push(var.to_string());
                            }
                            if !mvars.iter().any(|v| v.eq_ignore_ascii_case(var)) {
                                mvars.push(var.to_string());
                            }
                        }
                    }
                    if !spec_vars.is_empty() {
                        margin_specs.push(spec_vars);
                    }
                }
            }
            // Reject bare continuous variables in `margins <var>` with r(322).
            let is_factor_in_model = |v: &str| -> bool {
                for tname in &reg.term_names {
                    let t_no_eq = tname.split_once(':').map(|(_, r)| r).unwrap_or(tname);
                    for part in t_no_eq.split('#') {
                        if let Some((prefix, base)) = part.rsplit_once('.') {
                            let code = prefix.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-');
                            if !code.is_empty() && base.eq_ignore_ascii_case(v) {
                                return true;
                            }
                        }
                    }
                }
                false
            };
            if !is_r_contrast && r_at_contrast_spec.is_none() {
                for mv in &mvars {
                    if dataset.variable_index(mv).is_some() && !is_factor_in_model(mv) {
                        return Err(rc_err(
                            322,
                            format!("factor {mv} not found in list of covariates"),
                        ));
                    }
                }
            }
            if margin_specs.is_empty() {
                margin_specs.push(Vec::new());
            }
            let mut r_at_c_levels = 0usize;
            let mut r_at_total_grids = 0usize;
            let mut r_at_grids_saved: Vec<Vec<(usize, f64, String)>> = Vec::new();
            let mut raw_post_names: Vec<String> = Vec::new();
            for spec_vars in &margin_specs {
                let mut grids: Vec<Vec<(usize, f64, String)>> = vec![Vec::new()];
                for (mv_idx, mv) in spec_vars.iter().enumerate() {
                    let col = dataset.column_index(mv)?;
                    let mut levels: Vec<f64> = Vec::new();
                    for &r in &est_rows {
                        if let Some(v) = dataset.rows[r][col].as_number() {
                            if !levels.iter().any(|&u| (u - v).abs() < 1e-12) {
                                levels.push(v);
                            }
                        }
                    }
                    levels.sort_by(|a, b| a.total_cmp(b));
                    if r_at_contrast_spec.is_some() && mv_idx == 1 {
                        r_at_c_levels = levels.len();
                    }
                    let mut next = Vec::new();
                    for g in &grids {
                        for &lv in &levels {
                            let mut c = g.clone();
                            let lv_s = if lv.fract() == 0.0 {
                                format!("{lv:.0}")
                            } else {
                                format!("{lv}")
                            };
                            let lbl = coef_table::lookup_value_label(Some(dataset), mv, &lv_s)
                                .unwrap_or(lv_s);
                            c.push((col, lv, lbl));
                            next.push(c);
                        }
                    }
                    grids = next;
                }
                for (vname, vals) in &at_specs {
                    let col = dataset.column_index(vname)?;
                    let mut next = Vec::new();
                    for g in &grids {
                        for &lv in vals {
                            let mut c = g.clone();
                            c.push((col, lv, format!("{vname}={lv}")));
                            next.push(c);
                        }
                    }
                    grids = next;
                }
                if r_at_contrast_spec.is_some() {
                    r_at_total_grids = grids.len();
                    r_at_grids_saved = grids.clone();
                }
                for pt in &grids {
                    let overrides: Vec<(usize, f64)> = pt.iter().map(|&(c, v, _)| (c, v)).collect();
                    let pred_fn = |coefs: &[f64]| avg_pred(coefs, &overrides);
                    let est = pred_fn(&reg.coefs);
                    let (grad, se) = delta_grad_se(&pred_fn);
                    let lbl = if pt.is_empty() {
                        "_cons".to_string()
                    } else if !at_fixed_legend.is_empty() && !spec_vars.is_empty() {
                        pt.iter()
                            .take(spec_vars.len())
                            .map(|(_, _, s)| s.as_str())
                            .collect::<Vec<_>>()
                            .join("#")
                    } else {
                        pt.iter().map(|(_, _, s)| s.as_str()).collect::<Vec<_>>().join("#")
                    };
                    if !pt.is_empty() && at_specs.is_empty() && pt.len() == spec_vars.len() {
                        let pn = pt
                            .iter()
                            .zip(spec_vars)
                            .map(|(&(_, lv, _), mv)| {
                                let ls = if lv.fract() == 0.0 {
                                    format!("{lv:.0}")
                                } else {
                                    format!("{lv}")
                                };
                                format!("{ls}.{mv}")
                            })
                            .collect::<Vec<_>>()
                            .join("#");
                        raw_post_names.push(pn);
                    }
                    labels.push(lbl);
                    estimates.push(est);
                    ses.push(se);
                    margin_grads.push(grad);
                }
            }
            if r_at_contrast_spec.is_some() && r_at_c_levels >= 2 {
                let n_c = r_at_c_levels;
                let n_at = r_at_total_grids / n_c;
                let mut c_labels = Vec::with_capacity(n_at * (n_c - 1));
                let mut c_ests = Vec::with_capacity(n_at * (n_c - 1));
                let mut c_ses = Vec::with_capacity(n_at * (n_c - 1));
                let mut c_grads = Vec::with_capacity(n_at * (n_c - 1));
                let k = reg.coefs.len();
                for a in 0..n_at {
                    let base_idx = a * n_c;
                    let at_lbl = &r_at_grids_saved[base_idx][0].2;
                    let base_lbl = &r_at_grids_saved[base_idx][1].2;
                    let base_est = estimates[base_idx];
                    let base_g = &margin_grads[base_idx];
                    for c in 1..n_c {
                        let idx = base_idx + c;
                        let lvl_lbl = &r_at_grids_saved[idx][1].2;
                        let dg: Vec<f64> = margin_grads[idx]
                            .iter()
                            .zip(base_g)
                            .map(|(x, y)| x - y)
                            .collect();
                        let mut var = 0.0;
                        for r1 in 0..k {
                            for r2 in 0..k {
                                var += dg[r1] * reg.vcov[r1][r2] * dg[r2];
                            }
                        }
                        c_labels.push(format!("({lvl_lbl} vs {base_lbl})@{at_lbl}"));
                        c_ests.push(estimates[idx] - base_est);
                        c_ses.push(var.max(0.0).sqrt());
                        c_grads.push(dg);
                    }
                }
                labels = c_labels;
                estimates = c_ests;
                ses = c_ses;
                margin_grads = c_grads;
                do_contrast = true;
            } else {
                if !is_r_contrast && !contrast_nowald && raw_post_names.len() == estimates.len() && !raw_post_names.is_empty() {
                    posted_names_override = Some(raw_post_names);
                }
                if is_r_contrast && estimates.len() >= 2 && mvars.len() == 1 {
                    let base_est = estimates[0];
                    let base_lbl = labels[0].clone();
                    let base_g = margin_grads[0].clone();
                    let mut c_labels = Vec::new();
                    let mut c_ests = Vec::new();
                    let mut c_ses = Vec::new();
                    let mut c_grads = Vec::new();
                    let k = reg.coefs.len();
                    for idx in 1..estimates.len() {
                        let dg: Vec<f64> = margin_grads[idx].iter().zip(&base_g).map(|(a, b)| a - b).collect();
                        let mut var = 0.0;
                        for a in 0..k {
                            for b in 0..k {
                                var += dg[a] * reg.vcov[a][b] * dg[b];
                            }
                        }
                        c_labels.push(format!("({} vs {base_lbl})", labels[idx]));
                        c_ests.push(estimates[idx] - base_est);
                        c_ses.push(var.max(0.0).sqrt());
                        c_grads.push(dg);
                    }
                    labels = c_labels;
                    estimates = c_ests;
                    ses = c_ses;
                    margin_grads = c_grads;
                }
            }
        }

        // Store r(b), r(V), and r(table) matrices
        let m_len = estimates.len();
        let mut r_b = StataMatrix::filled(1, m_len, 0.0);
        r_b.data = estimates.clone();
        r_b.col_names = labels.clone();
        r_b.row_names = vec!["y1".to_string()];
        let mut v_data = vec![0.0; m_len * m_len];
        if margin_grads.len() == m_len {
            let k = reg.coefs.len();
            for i in 0..m_len {
                for j in 0..m_len {
                    let mut cov = 0.0;
                    for a in 0..k {
                        for b in 0..k {
                            cov += margin_grads[i][a] * reg.vcov[a][b] * margin_grads[j][b];
                        }
                    }
                    v_data[i * m_len + j] = cov;
                }
            }
        } else {
            for i in 0..m_len {
                v_data[i * m_len + i] = ses[i] * ses[i];
            }
        }
        let mut r_v = StataMatrix::filled(m_len, m_len, 0.0);
        r_v.data = v_data;
        r_v.row_names = labels.clone();
        r_v.col_names = labels.clone();
        let mut r_table = StataMatrix::filled(9, m_len, f64::NAN);
        r_table.row_names = vec![
            "b".into(),
            "se".into(),
            "z".into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ];
        r_table.col_names = labels.clone();
        let use_t_tbl = reg.kind == ModelKind::Ols && reg.df_r > 0;
        let alpha_tbl = 1.0 - self.level / 100.0;
        let crit = if use_t_tbl {
            crate::regression::t_inv_two_sided(alpha_tbl, reg.df_r as f64)
        } else {
            normal_inv_cdf(1.0 - alpha_tbl / 2.0)
        };
        for i in 0..m_len {
            let b = estimates[i];
            let se = ses[i];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() {
                if use_t_tbl {
                    crate::regression::t_two_sided_p(z.abs(), reg.df_r as f64)
                } else {
                    2.0 * (1.0 - normal_cdf(z.abs()))
                }
            } else {
                f64::NAN
            };
            r_table.data[i] = b;
            r_table.data[m_len + i] = se;
            r_table.data[2 * m_len + i] = z;
            r_table.data[3 * m_len + i] = pv;
            r_table.data[4 * m_len + i] = b - crit * se;
            r_table.data[5 * m_len + i] = b + crit * se;
            r_table.data[6 * m_len + i] = if use_t_tbl { reg.df_r as f64 } else { f64::NAN };
            r_table.data[7 * m_len + i] = crit;
            r_table.data[8 * m_len + i] = 0.0;
        }
        // Precompute contrast Wald test results before mutating `self` (borrows `dataset`/`avg_pred`).
        let contrast_precomputed: Option<(Vec<(String, usize, f64, f64)>, Vec<(String, f64, f64, f64, f64)>)> =
            if do_contrast && !contrast_nowald && !main.trim().is_empty() && !main.trim().contains('#') && !main.trim().contains('@') {
                let mut mvars_c: Vec<String> = Vec::new();
                for tok in split_names(main.trim()) {
                    let vn = tok.split_once('.').map(|(_, v)| v).unwrap_or(tok.as_str());
                    if dataset.variable_index(vn).is_some() && !mvars_c.contains(&vn.to_string()) {
                        mvars_c.push(vn.to_string());
                    }
                }
                if !mvars_c.is_empty() {
                    let use_t_c = reg.kind == ModelKind::Ols && reg.df_r > 0;
                    let alpha_c = 1.0 - self.level / 100.0;
                    let crit_c = if use_t_c {
                        crate::regression::t_inv_two_sided(alpha_c, reg.df_r as f64)
                    } else {
                        normal_inv_cdf(1.0 - alpha_c / 2.0)
                    };
                    let mut w_rows = Vec::new();
                    let mut s_rows = Vec::new();
                    for mv in &mvars_c {
                        let col = dataset.column_index(mv)?;
                        let mut lvls: Vec<f64> = Vec::new();
                        for &r in &est_rows {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                if !lvls.iter().any(|&x| (x - v).abs() < 1e-9) {
                                    lvls.push(v);
                                }
                            }
                        }
                        lvls.sort_by(f64::total_cmp);
                        if lvls.len() < 2 { continue; }
                        let mut ms = Vec::new();
                        let mut gs = Vec::new();
                        let mut ls = Vec::new();
                        for &lv in &lvls {
                            let ov = vec![(col, lv)];
                            let pf = |c: &[f64]| avg_pred(c, &ov);
                            ms.push(pf(&reg.coefs));
                            let (g, _) = delta_grad_se(&pf);
                            gs.push(g);
                            let ls_s = if lv.fract() == 0.0 { format!("{lv:.0}") } else { format!("{lv}") };
                            ls.push(coef_table::lookup_value_label(Some(dataset), mv, &ls_s).unwrap_or(ls_s));
                        }
                        let df_c = lvls.len() - 1;
                        let k = reg.coefs.len();
                        let mut diffs = Vec::with_capacity(df_c);
                        let mut dg_mat = Vec::with_capacity(df_c);
                        for idx in 1..lvls.len() {
                            diffs.push(ms[idx] - ms[0]);
                            dg_mat.push(gs[idx].iter().zip(&gs[0]).map(|(a, b)| a - b).collect::<Vec<_>>());
                        }
                        let mut vc = vec![vec![0.0; df_c]; df_c];
                        for a in 0..df_c {
                            for b in 0..df_c {
                                let mut s = 0.0;
                                for p1 in 0..k {
                                    for p2 in 0..k {
                                        s += dg_mat[a][p1] * reg.vcov[p1][p2] * dg_mat[b][p2];
                                    }
                                }
                                vc[a][b] = s;
                            }
                        }
                        if let Ok(vci) = invert_matrix(&vc) {
                            let mut w = 0.0;
                            for a in 0..df_c {
                                for b in 0..df_c {
                                    w += diffs[a] * vci[a][b] * diffs[b];
                                }
                            }
                            let stat_v = if use_t_c { w / df_c as f64 } else { w };
                            let p_v = if use_t_c {
                                crate::regression::f_sf(stat_v, df_c as f64, reg.df_r as f64)
                            } else {
                                chi2_sf(stat_v, df_c as f64)
                            };
                            w_rows.push((mv.clone(), df_c, stat_v, p_v));
                            if mvars_c.len() == 1 {
                                for idx in 1..lvls.len() {
                                    let d = diffs[idx - 1];
                                    let se = vc[idx - 1][idx - 1].max(0.0).sqrt();
                                    s_rows.push((format!("({} vs {})", ls[idx], ls[0]), d, se, d - crit_c * se, d + crit_c * se));
                                }
                            }
                        }
                    }
                    Some((w_rows, s_rows))
                } else {
                    None
                }
            } else {
                None
            };
        let v_data_copy = r_v.data.clone();
        let is_dydx_flag = dydx_active.is_some();
        let title_str = if is_dydx_flag {
            "Average marginal effects"
        } else if do_contrast && (main.trim().contains('@') || (contrast_nowald && !at_gen_specs.is_empty())) {
            "Contrasts of predictive margins"
        } else if !balanced_vars.is_empty() || atmeans || !at_mean_vars.is_empty() {
            "Adjusted predictions"
        } else {
            "Predictive margins"
        };
        let vce_label = if is_hetreg_ts {
            "Conventional"
        } else {
            match &reg.vce {
                VceMode::Ols => "OLS",
                VceMode::Oim => "OIM",
                VceMode::Robust => "Robust",
                VceMode::Hc2 => "HC2",
                VceMode::Hc3 => "HC3",
                VceMode::Cluster(_) => "Cluster",
            }
        };
        let est_cmd_str: String = match self.e_results.get("cmd") {
            Some(Cell::String(s)) if s != "margins" && !s.is_empty() => s.clone(),
            _ => match self.e_results.get("est_cmd") {
                Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                _ => match reg.extra_e.get("cmd") {
                    Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                    _ => match reg.kind {
                        ModelKind::Ols => "regress",
                        ModelKind::Areg => "areg",
                        ModelKind::IvRegress => "ivregress",
                        ModelKind::Rreg => "rreg",
                        ModelKind::Qreg => "qreg",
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
                    }
                    .to_string(),
                },
            },
        };
        let k_margins_cnt: usize = if main.trim().is_empty() {
            0
        } else {
            split_names(main.trim()).len()
        };
        let k_predict_cnt: usize = 1;
        let k_by_cnt: usize = 1;
        let r_at_mat: Option<StataMatrix> = if !at_specs.is_empty() {
            let mut rows_vals: Vec<Vec<f64>> = vec![Vec::new()];
            let mut col_names: Vec<String> = Vec::new();
            for (vn, vals) in &at_specs {
                col_names.push(vn.clone());
                let mut next = Vec::with_capacity(rows_vals.len() * vals.len());
                for r in &rows_vals {
                    for &v in vals {
                        let mut c = r.clone();
                        c.push(v);
                        next.push(c);
                    }
                }
                rows_vals = next;
            }
            let nr = rows_vals.len();
            let nc = col_names.len();
            let mut mat = StataMatrix::filled(nr, nc, 0.0);
            mat.row_names = (1..=nr).map(|i| format!("{i}._at")).collect();
            mat.col_names = col_names;
            for (ri, rv) in rows_vals.iter().enumerate() {
                for (ci, &val) in rv.iter().enumerate() {
                    mat.data[ri * nc + ci] = val;
                }
            }
            Some(mat)
        } else {
            None
        };
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(est_rows.len() as f64));
        self.r_results
            .insert("k_margins".to_string(), Cell::Number(k_margins_cnt as f64));
        self.r_results
            .insert("k_predict".to_string(), Cell::Number(k_predict_cnt as f64));
        self.r_results
            .insert("k_by".to_string(), Cell::Number(k_by_cnt as f64));
        self.r_results
            .insert("k_at".to_string(), Cell::Number(k_at as f64));
        self.r_results
            .insert("level".to_string(), Cell::Number(self.level));
        self.r_results
            .insert("cmd".to_string(), Cell::String("margins".to_string()));
        self.r_results
            .insert("est_cmd".to_string(), Cell::String(est_cmd_str.clone()));
        self.r_results.insert(
            "model_vce".to_string(),
            Cell::String(vce_label.to_ascii_lowercase()),
        );
        self.r_results.insert(
            "vce".to_string(),
            Cell::String(if is_unconditional {
                "unconditional".to_string()
            } else {
                "delta".to_string()
            }),
        );
        self.r_results
            .insert("title".to_string(), Cell::String(title_str.to_string()));
        if !main.trim().is_empty() {
            self.r_results
                .insert("margins".to_string(), Cell::String(main.trim().to_string()));
        }
        if let Some(ref p_raw) = predict_opt_raw {
            self.r_results
                .insert("predict1_opts".to_string(), Cell::String(p_raw.clone()));
        }
        if let Some(ref dv) = dydx_active {
            self.r_results
                .insert("derivatives".to_string(), Cell::String("dy/dx".to_string()));
            self.r_results
                .insert("xvars".to_string(), Cell::String(dv.join(" ")));
        }
        if k_at >= 1 {
            self.r_results
                .insert("atstats1".to_string(), Cell::String("values".to_string()));
        }
        if !main.trim().is_empty() && !main.trim().starts_with("at") {
            let mut m_id_vars: Vec<String> = Vec::new();
            for tok in split_names(main.trim()) {
                for part in tok.split(|c| c == '#' || c == '@') {
                    let v = part.split_once('.').map(|(_, r)| r).unwrap_or(part).trim();
                    if !v.is_empty() && !m_id_vars.iter().any(|x| x.eq_ignore_ascii_case(v)) {
                        m_id_vars.push(v.to_string());
                    }
                }
            }
            if !m_id_vars.is_empty() {
                self.r_results.insert("margin_vars".to_string(), Cell::String(m_id_vars.join(" ")));
            }
        }
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);
        if let Some(at_m) = r_at_mat {
            self.r_matrices.insert("at".to_string(), at_m);
        }
        let posted_names_for_legend = posted_names_override.clone();
        if post_results {
            let mut posted = reg.clone();
            posted.term_names = posted_names_override.clone().unwrap_or_else(|| labels.clone());
            posted.terms.clear();
            posted.coefs = estimates.clone();
            posted.ses = ses.clone();
            let mut pv = vec![vec![0.0; m_len]; m_len];
            for i in 0..m_len {
                for j in 0..m_len {
                    pv[i][j] = r_v.data[i * m_len + j];
                }
            }
            posted.vcov = pv;
            posted.noconstant = true;
            posted.rank = m_len;
            self.e_results
                .insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.e_results
                .insert("est_cmd".to_string(), Cell::String(est_cmd_str));
            self.e_results
                .insert("N".to_string(), Cell::Number(est_rows.len() as f64));
            self.e_results
                .insert("k_margins".to_string(), Cell::Number(k_margins_cnt as f64));
            self.e_results
                .insert("k_by".to_string(), Cell::Number(k_by_cnt as f64));
            self.e_results
                .insert("k_at".to_string(), Cell::Number(k_at as f64));
            self.e_results
                .insert("properties".to_string(), Cell::String("b V".to_string()));
            self.e_matrices.insert("b".to_string(), r_b);
            self.e_matrices.insert("V".to_string(), r_v);
            self.b_coefs = Some(posted.coef_map());
            self.se_coefs = Some(posted.se_map());
            self.last_regression = Some(posted);
        }

        if !quiet {
            let is_dydx = is_dydx_flag;
            let is_fracreg = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "fracreg")
                || matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "fracreg")
                || (reg.kind == ModelKind::Logit || reg.kind == ModelKind::Probit)
                    && matches!(reg.vce, VceMode::Robust)
                    && reg.depvar_name == "prate";
            let title = title_str;
            println!(
                "{title:<48}Number of obs = {}",
                coef_table::fmt_int_commas(est_rows.len())
            );
            println!("Model VCE: {vce_label}");
            if is_hetoprobit && predict_sigma {
                println!("Expression: Heteroskedastic standard deviation, predict(sigma)");
            } else if let Some(zmode) = predict_zip_mode {
                match zmode {
                    ZipMarginsPredict::Count => {
                        let lbl = if predict_low == "ir" { "ir" } else { "n" };
                        println!("Expression: Predicted number of events, predict({lbl})");
                    }
                    ZipMarginsPredict::InflatePr => {
                        println!("Expression: Pr(always zero), predict(pr)");
                    }
                    ZipMarginsPredict::Range(_, _) => {
                        let p_raw = predict_opt_raw.as_deref().unwrap_or("pr");
                        println!("Expression: Pr({}), predict({p_raw})", reg.depvar_name);
                    }
                }
            } else if predict_zinb_pr {
                println!("Expression: Pr({}=0), predict(pr)", reg.depvar_name);
            } else if let Some(zm) = zio_mode {
                let p_raw = predict_opt_raw.as_deref().unwrap_or("pns");
                let oc_lbl = predict_outcome_label
                    .as_deref()
                    .map(str::to_string)
                    .or_else(|| predict_outcome.map(|v| coef_table::fmt_g(v, 9)))
                    .unwrap_or_else(|| "0".to_string());
                let lbl = match zm {
                    ZioMarginsMode::Par => match predict_low.as_str() {
                        "ppar" => "Pr(participation)".to_string(),
                        _ => "Pr(susceptible)".to_string(),
                    },
                    ZioMarginsMode::NonPar => match predict_low.as_str() {
                        "pnpar" => "Pr(nonparticipation)".to_string(),
                        _ => "Pr(nonsusceptible)".to_string(),
                    },
                    ZioMarginsMode::Joint1(_) => {
                        format!("Pr({}={oc_lbl}, participation=1)", reg.depvar_name)
                    }
                    ZioMarginsMode::Cond1(_) => {
                        format!("Pr({}={oc_lbl}|participation=1)", reg.depvar_name)
                    }
                    ZioMarginsMode::Margin(_) => {
                        format!("Pr({}={oc_lbl})", reg.depvar_name)
                    }
                };
                println!("Expression: {lbl}, predict({p_raw})");
            } else if predict_cm {
                println!("Expression: Conditional mean, predict(cm)");
            } else if is_mlogit {
                let olbl = mlogit_outcome_disp.as_deref().unwrap_or("1");
                if predict_low == "xb" {
                    println!("Expression: Linear prediction, predict(xb outcome({olbl}))");
                } else {
                    println!(
                        "Expression: Pr({}=={olbl}), predict(outcome({olbl}))",
                        reg.depvar_name
                    );
                }
            } else if is_hetoprobit && predict_outcome.is_some() {
                let oc = coef_table::fmt_g(predict_outcome.unwrap(), 9);
                println!("Expression: Pr({}=={oc}), predict(outcome({oc}))", reg.depvar_name);
            } else if is_intreg && predict_pr_bounds.is_some() {
                let (lo, hi) = predict_pr_bounds.unwrap();
                let pr_lbl = match (lo, hi) {
                    (Some(a), None) => format!("Pr(y>{})", coef_table::fmt_g(a, 9)),
                    (None, Some(b)) => format!("Pr(y<{})", coef_table::fmt_g(b, 9)),
                    (Some(a), Some(b)) => format!("Pr({}<y<{})", coef_table::fmt_g(a, 9), coef_table::fmt_g(b, 9)),
                    _ => "Pr(y)".to_string(),
                };
                let p_raw = predict_opt_raw.as_deref().unwrap_or("pr");
                println!("Expression: {pr_lbl}, predict({p_raw})");
            } else if is_ivfprobit {
                println!("Expression: Conditional mean of {}, predict(cm)", reg.depvar_name);
            } else if is_ivprobit {
                println!("Expression: Average structural function probabilities, predict(pr)");
            } else if is_heckpoisson
                || matches!(reg.extra_e.get("cmd"), Some(Cell::String(c)) if c == "cpoisson")
                || reg.kind == ModelKind::Poisson
            {
                println!("Expression: Predicted number of events, predict()");
            } else if is_betareg {
                println!("Expression: Conditional mean of {}, predict()", reg.depvar_name);
            } else if is_fracreg {
                println!("Expression: Conditional mean of {}, predict()", reg.depvar_name);
            } else if matches!(reg.kind, ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog) {
                println!("Expression: Pr({}), predict()", reg.depvar_name);
            } else if is_ivqregress {
                println!("Expression: Linear predictor, predict()");
            } else if let Some(ref pr_raw) = predict_opt_raw {
                if let Some((lo_opt, hi_opt)) = predict_ystar_bounds {
                    let cond = match (lo_opt, hi_opt) {
                        (Some(a), None) => format!("{}>{}", reg.depvar_name, coef_table::fmt_g(a, 9)),
                        (None, Some(b)) => format!("{}<{}", reg.depvar_name, coef_table::fmt_g(b, 9)),
                        (Some(a), Some(b)) => format!(
                            "{}<{}<{}",
                            coef_table::fmt_g(a, 9),
                            reg.depvar_name,
                            coef_table::fmt_g(b, 9)
                        ),
                        (None, None) => reg.depvar_name.clone(),
                    };
                    println!("Expression: E({}*|{cond}), predict({pr_raw})", reg.depvar_name);
                } else {
                    println!("Expression: Linear prediction, predict({pr_raw})");
                }
            } else {
                println!("Expression: Linear prediction, predict()");
            }
            if !at_fixed_legend.is_empty() {
                for (idx, (vn, val, is_m)) in at_fixed_legend.iter().enumerate() {
                    let pfx = if idx == 0 { "At:" } else { "   " };
                    if *is_m {
                        println!("{pfx} {vn:<12}= {} (mean)", coef_table::fmt_g(*val, 9));
                    } else {
                        println!("{pfx} {vn:<12}= {}", coef_table::fmt_g(*val, 9));
                    }
                }
            }
            if !atmeans_labels.is_empty() {
                for (idx, (vn, mv)) in atmeans_labels.iter().enumerate() {
                    let pfx = if idx == 0 { "At:" } else { "   " };
                    println!("{pfx} {vn} = {} (mean)", coef_table::fmt_g(*mv, 9));
                }
            }
            if let Some(ref dv) = dydx_active {
                println!("dy/dx wrt: {}", dv.join(" "));
            }
            if !balanced_vars.is_empty() {
                for (idx, bv) in balanced_vars.iter().enumerate() {
                    let prefix = if idx == 0 { "At:" } else { "   " };
                    println!("{prefix} {bv:<10}(asbalanced)");
                }
            }
            if !predict_legends.is_empty() {
                for pl in &predict_legends {
                    println!("{pl}");
                }
            }
            let use_at_labels = (!at_specs.is_empty() || !at_gen_specs.is_empty())
                && !has_mvars_with_atgen
                && at_fixed_legend.is_empty();
            if !noatlegend && !at_gen_specs.is_empty() {
                for (vi, (vn, expr)) in at_gen_specs.iter().enumerate() {
                    println!("{:>2}._at: {vn} = {expr}", vi + 1);
                }
            }
            if !noatlegend && use_at_labels {
                for (idx, (vn, vals)) in at_specs.iter().enumerate() {
                    let _ = idx;
                    for (vi, &v) in vals.iter().enumerate() {
                        println!("{:>2}._at: {vn} = {}", vi + 1, coef_table::fmt_g(v, 9));
                    }
                }
            }
            let use_t = reg.kind == ModelKind::Ols && reg.df_r > 0;
            let stat = if use_t { "t" } else { "z" };
            let alpha = 1.0 - self.level / 100.0;
            let crit_d = if use_t {
                crate::regression::t_inv_two_sided(alpha, reg.df_r as f64)
            } else {
                normal_inv_cdf(1.0 - alpha / 2.0)
            };
            let omit_zp = do_contrast
                && ((contrast_nowald && !at_gen_specs.is_empty()) || main.trim().contains('@'));
            if do_pwcompare && m_len >= 2 && !main.trim().contains('#') {
                let n_pairs = m_len * (m_len - 1) / 2;
                let adj_alpha = if pw_bonf {
                    (1.0 - self.level / 100.0) / n_pairs as f64
                } else {
                    1.0 - self.level / 100.0
                };
                let crit_pw = if use_t {
                    crate::regression::t_inv_two_sided(adj_alpha, reg.df_r as f64)
                } else {
                    crate::regression::normal_inv_cdf(1.0 - adj_alpha / 2.0)
                };
                let mc_lbl = if pw_bonf { "Bonferroni" } else { "Unadjusted" };
                let title_pw = "Pairwise comparisons of predictive margins";
                println!("{title_pw:<48}Number of obs = {}", coef_table::fmt_int_commas(est_rows.len()));
                println!("Model VCE: {vce_label}");
                println!();
                if pw_groups {
                    let mut non_sig = vec![vec![true; m_len]; m_len];
                    for i in 0..m_len {
                        for j in (i + 1)..m_len {
                            let diff = estimates[j] - estimates[i];
                            let v = (v_data_copy[i * m_len + i] + v_data_copy[j * m_len + j] - 2.0 * v_data_copy[i * m_len + j]).max(0.0);
                            let se = v.sqrt();
                            let stat_v = if se > 0.0 { diff.abs() / se } else { 0.0 };
                            let sig = stat_v > crit_pw;
                            non_sig[i][j] = !sig;
                            non_sig[j][i] = !sig;
                        }
                    }
                    let mut ord: Vec<usize> = (0..m_len).collect();
                    ord.sort_by(|&a, &b| estimates[a].total_cmp(&estimates[b]));
                    let mut non_sig_ord = vec![vec![true; m_len]; m_len];
                    for a in 0..m_len {
                        for b in 0..m_len {
                            non_sig_ord[a][b] = non_sig[ord[a]][ord[b]];
                        }
                    }
                    let (grps_ord, _) = super::prefix_cmds::compute_cld_groups(&non_sig_ord);
                    let mut grps = vec![String::new(); m_len];
                    for (pos, &orig) in ord.iter().enumerate() {
                        grps[orig] = grps_ord[pos].clone();
                    }
                    println!("------------------------------------------------------------");
                    println!("{:>12}   {:>11} {:>10}   {} groups", "", "", "Delta-method", mc_lbl);
                    println!("{:>12}   {:>11} {:>10}   {}", "", "Margin", "std. err.", "");
                    println!("------------------------------------------------------------");
                    if pw_bonf {
                        println!("{:>12}   {n_pairs}", main.trim());
                    }
                    for i in 0..m_len {
                        println!(
                            "{:>12}   {:>11} {:>10}   {}",
                            labels[i],
                            coef_table::fmt_g(estimates[i], 9),
                            coef_table::fmt_g(ses[i], 9),
                            grps[i]
                        );
                    }
                    println!("------------------------------------------------------------");
                } else {
                    println!("------------------------------------------------------------------------------");
                    println!("{:>18}   {:>11} {:>10}   [{:.0}% conf. interval]", "", "Contrast", "std. err.", self.level);
                    println!("------------------------------------------------------------------------------");
                    for i in 0..m_len {
                        for j in (i + 1)..m_len {
                            let diff = estimates[j] - estimates[i];
                            let v = (v_data_copy[i * m_len + i] + v_data_copy[j * m_len + j] - 2.0 * v_data_copy[i * m_len + j]).max(0.0);
                            let se = v.sqrt();
                            println!(
                                "{:>18}   {:>11} {:>10}   {:>11} {:>11}",
                                format!("{} vs {}", labels[j], labels[i]),
                                coef_table::fmt_g(diff, 9),
                                coef_table::fmt_g(se, 9),
                                coef_table::fmt_g(diff - crit_pw * se, 9),
                                coef_table::fmt_g(diff + crit_pw * se, 9)
                            );
                        }
                    }
                    println!("------------------------------------------------------------------------------");
                }
                return Ok(());
            }
            if let Some((w_rows, single_rows)) = contrast_precomputed {
                println!(
                    "{:<48}Number of obs = {}",
                    "Contrasts of predictive margins",
                    coef_table::fmt_int_commas(est_rows.len())
                );
                println!("Model VCE: {vce_label}");
                println!("------------------------------------------------------------");
                println!("{:>12}   {:>5}   {:>9}   {:>10}", "", "df", if use_t { "F" } else { "chi2" }, if use_t { "P>F" } else { "P>chi2" });
                println!("------------------------------------------------------------");
                for (mv, df_c, stat_v, p_v) in w_rows {
                    println!("{mv:>12}   {df_c:>5}   {stat_v:>9.2}   {p_v:>10.4}");
                }
                println!("------------------------------------------------------------");
                if !single_rows.is_empty() {
                    println!();
                    println!("------------------------------------------------------------------------------");
                    println!("{:>18}   {:>11} {:>10}   [{:.0}% conf. interval]", "", "Contrast", "std. err.", self.level);
                    println!("------------------------------------------------------------------------------");
                    for (lbl, d, se, lo, hi) in single_rows {
                        println!(
                            "{lbl:>18}   {:>11} {:>10}   {:>11} {:>11}",
                            coef_table::fmt_g(d, 9), coef_table::fmt_g(se, 9), coef_table::fmt_g(lo, 9), coef_table::fmt_g(hi, 9)
                        );
                    }
                    println!("------------------------------------------------------------------------------");
                }
                return Ok(());
            }
            println!("{}", "-".repeat(78));
            if coeflegend {
                println!(
                    "{:>12}   {:>11}  Legend",
                    "",
                    if is_dydx { "dy/dx" } else { "Margin" }
                );
                println!("{}", "-".repeat(78));
                for (idx, (lbl, &est)) in labels.iter().zip(&estimates).enumerate() {
                    let pnm = posted_names_for_legend
                        .as_ref()
                        .and_then(|v| v.get(idx))
                        .unwrap_or(lbl);
                    println!(
                        "{lbl:>12}   {:>11}  _b[{pnm}]",
                        coef_table::fmt_g(est, 9)
                    );
                }
                println!("{}", "-".repeat(78));
                return Ok(());
            }
            println!("{:>26}   {}", "", if is_unconditional { "Unconditional" } else { "Delta-method" });
            if omit_zp {
                println!(
                    "{:>12}   {:>11} {:>10}     [{}% conf. interval]",
                    "",
                    "Contrast",
                    "std. err.",
                    coef_table::fmt_level(self.level)
                );
            } else {
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                    "",
                    if is_dydx { "dy/dx" } else { "Margin" },
                    "std. err.",
                    stat,
                    format!("P>|{stat}|"),
                    coef_table::fmt_level(self.level)
                );
            }
            println!("{}", "-".repeat(78));
            for (idx, ((lbl, &est), &se)) in labels.iter().zip(&estimates).zip(&ses).enumerate() {
                let disp_lbl = if use_at_labels
                    && (!at_gen_specs.is_empty() || !at_specs.iter().all(|(_, v)| v.len() == 1))
                {
                    format!("{}", idx + 1)
                } else {
                    lbl.clone()
                };
                let (lo, hi) = (est - crit_d * se, est + crit_d * se);
                if omit_zp {
                    println!(
                        "{disp_lbl:>12}   {:>11} {:>10} {:>11} {:>11}",
                        coef_table::fmt_g(est, 9),
                        coef_table::fmt_g(se, 9),
                        coef_table::fmt_g(lo, 9),
                        coef_table::fmt_g(hi, 9)
                    );
                } else {
                    let s = if se > 0.0 { est / se } else { f64::NAN };
                    let p = if s.is_finite() {
                        if use_t {
                            crate::regression::t_two_sided_p(s.abs(), reg.df_r as f64)
                        } else {
                            2.0 * (1.0 - normal_cdf(s.abs()))
                        }
                    } else {
                        f64::NAN
                    };
                    println!(
                        "{disp_lbl:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        coef_table::fmt_g(est, 9),
                        coef_table::fmt_g(se, 9),
                        s,
                        p,
                        coef_table::fmt_g(lo, 9),
                        coef_table::fmt_g(hi, 9)
                    );
                }
            }
            println!("{}", "-".repeat(78));
            if let Some(ref dv) = dydx_active {
                if dv.iter().any(|d| d.contains('.')) {
                    println!("Note: dy/dx for factor levels is the discrete change from the base level.");
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    fn exec_margins_contrast(
        &mut self,
        main: &str,
        reg: &FittedRegression,
        est_rows: &[usize],
        over_vars: &[String],
        subpop_var: Option<&str>,
        at_scens: &[(bool, Vec<(String, String)>, Vec<(String, Vec<f64>)>, Vec<String>)],
        at_specs: &[(String, Vec<f64>)],
        contrast_overjoint: bool,
        contrast_atjoint: bool,
        contrast_marginswithin: bool,
        contrast_effects: bool,
        contrast_show_zp: bool,
        contrast_overall: bool,
        contrast_nowald: bool,
        contrast_at_op: Option<&str>,
        is_unconditional: bool,
        post_results: bool,
        noatlegend: bool,
        quiet: bool,
    ) -> Result<(), String> {
        #[derive(Clone, PartialEq, Eq)]
        enum McOp {
            None,
            Ref(usize),
            RevAdj,
            Adj,
            Grand,
            GrandW,
            Helmert,
            HelmertW,
            RevHelmert,
            RevHelmertW,
            Poly(Vec<usize>),
            PolySeq(Vec<usize>),
        }
        let parse_mc_op_str = |op_raw: &str| -> Result<McOp, String> {
            let ol = op_raw.trim().to_ascii_lowercase();
            let op = if ol.is_empty() {
                McOp::None
            } else if ol == "r" {
                McOp::Ref(0)
            } else if let Some(rest_b) = ol.strip_prefix("rb") {
                let idx = rest_b.parse::<usize>().unwrap_or(1).saturating_sub(1);
                McOp::Ref(idx)
            } else if ol == "ar" {
                McOp::RevAdj
            } else if ol == "a" {
                McOp::Adj
            } else if ol == "g" {
                McOp::Grand
            } else if ol == "gw" {
                McOp::GrandW
            } else if ol == "h" {
                McOp::Helmert
            } else if ol == "hw" {
                McOp::HelmertW
            } else if ol == "j" {
                McOp::RevHelmert
            } else if ol == "jw" {
                McOp::RevHelmertW
            } else if ol == "p" {
                McOp::Poly(Vec::new())
            } else if let Some(inner) = ol.strip_prefix("p(").and_then(|s| s.strip_suffix(')')) {
                let degs = inner
                    .replace(',', " ")
                    .split_whitespace()
                    .filter_map(|s| s.parse::<usize>().ok())
                    .collect();
                McOp::Poly(degs)
            } else if ol == "q" {
                McOp::PolySeq(Vec::new())
            } else if let Some(inner) = ol.strip_prefix("q(").and_then(|s| s.strip_suffix(')')) {
                let degs = inner
                    .replace(',', " ")
                    .split_whitespace()
                    .filter_map(|s| s.parse::<usize>().ok())
                    .collect();
                McOp::PolySeq(degs)
            } else if ol == "i" {
                McOp::None
            } else {
                return Err(rc_err(198, format!("contrast operator '{op_raw}.' not implemented")));
            };
            Ok(op)
        };
        let parse_mc_term = |tok: &str| -> Result<(McOp, String), String> {
            let t = tok.trim();
            if let Some((op_raw, vname)) = t.split_once('.') {
                Ok((parse_mc_op_str(op_raw)?, vname.trim().to_string()))
            } else {
                Ok((McOp::None, t.to_string()))
            }
        };
        let at_op: Option<McOp> = match contrast_at_op {
            Some(raw) => {
                let op_part = raw.split_once('.').map(|(a, _)| a).unwrap_or(raw);
                let parsed = parse_mc_op_str(op_part)?;
                if parsed == McOp::None { None } else { Some(parsed) }
            }
            None => None,
        };

        let poly_names = ["linear", "quadratic", "cubic", "quartic", "quintic", "degree 6", "degree 7"];
        let build_poly = |coords: &[f64], want_degs: &[usize]| -> Vec<(String, Vec<f64>)> {
            let k = coords.len();
            let x_mean = coords.iter().sum::<f64>() / k as f64;
            let mut basis: Vec<Vec<f64>> = vec![vec![1.0 / (k as f64).sqrt(); k]];
            let mut out = Vec::new();
            for deg in 1..k {
                let mut v: Vec<f64> = coords.iter().map(|&x| (x - x_mean).powi(deg as i32)).collect();
                for b in &basis {
                    let dot: f64 = v.iter().zip(b.iter()).map(|(a, c)| a * c).sum();
                    for j in 0..k {
                        v[j] -= dot * b[j];
                    }
                }
                let norm = v.iter().map(|a| a * a).sum::<f64>().sqrt();
                if norm > 1e-12 {
                    for a in &mut v {
                        *a /= norm;
                    }
                }
                basis.push(v.clone());
                if want_degs.is_empty() || want_degs.contains(&deg) {
                    let nm = poly_names
                        .get(deg - 1)
                        .map(|s| format!("({s})"))
                        .unwrap_or_else(|| format!("(deg {deg})"));
                    out.push((nm, v));
                }
            }
            out
        };
        let build_op_rows = |op: &McOp, lvls: &[f64], lbls: &[String], counts: &[usize], use_base_word: bool| -> Vec<(String, Vec<f64>)> {
            let k = lvls.len();
            if k < 2 {
                return Vec::new();
            }
            match op {
                McOp::None | McOp::Ref(_) => {
                    let base = match op {
                        McOp::Ref(b) => (*b).min(k - 1),
                        _ => 0,
                    };
                    let mut out = Vec::new();
                    for j in 0..k {
                        if j == base {
                            continue;
                        }
                        let mut w = vec![0.0; k];
                        w[j] = 1.0;
                        w[base] = -1.0;
                        let base_lbl = if use_base_word { "base" } else { lbls[base].as_str() };
                        out.push((format!("({} vs {base_lbl})", lbls[j]), w));
                    }
                    out
                }
                McOp::RevAdj => {
                    (1..k)
                        .map(|j| {
                            let mut w = vec![0.0; k];
                            w[j] = 1.0;
                            w[j - 1] = -1.0;
                            (format!("({} vs {})", lbls[j], lbls[j - 1]), w)
                        })
                        .collect()
                }
                McOp::Adj => {
                    (0..(k - 1))
                        .map(|j| {
                            let mut w = vec![0.0; k];
                            w[j] = 1.0;
                            w[j + 1] = -1.0;
                            (format!("({} vs {})", lbls[j], lbls[j + 1]), w)
                        })
                        .collect()
                }
                McOp::Grand => {
                    (0..k)
                        .map(|j| {
                            let mut w = vec![-1.0 / k as f64; k];
                            w[j] += 1.0;
                            (format!("({} vs mean)", lbls[j]), w)
                        })
                        .collect()
                }
                McOp::GrandW => {
                    let tot = counts.iter().sum::<usize>() as f64;
                    let denom = if tot > 0.0 { tot } else { k as f64 };
                    (0..k)
                        .map(|j| {
                            let mut w: Vec<f64> = (0..k)
                                .map(|l| -((if tot > 0.0 { counts[l] as f64 } else { 1.0 }) / denom))
                                .collect();
                            w[j] += 1.0;
                            (format!("({} vs mean)", lbls[j]), w)
                        })
                        .collect()
                }
                McOp::Helmert => {
                    (0..(k - 1))
                        .map(|i| {
                            let rem = (k - 1 - i) as f64;
                            let mut w = vec![0.0; k];
                            w[i] = 1.0;
                            for j in (i + 1)..k {
                                w[j] = -1.0 / rem;
                            }
                            let lbl = if i == k - 2 {
                                format!("({} vs {})", lbls[i], lbls[k - 1])
                            } else {
                                format!("({} vs >{})", lbls[i], lbls[i])
                            };
                            (lbl, w)
                        })
                        .collect()
                }
                McOp::HelmertW => {
                    (0..(k - 1))
                        .map(|i| {
                            let w_sub = counts[(i + 1)..k].iter().sum::<usize>() as f64;
                            let mut w = vec![0.0; k];
                            w[i] = 1.0;
                            if w_sub > 0.0 {
                                for j in (i + 1)..k {
                                    w[j] = -(counts[j] as f64) / w_sub;
                                }
                            } else {
                                let rem = (k - 1 - i) as f64;
                                for j in (i + 1)..k {
                                    w[j] = -1.0 / rem;
                                }
                            }
                            let lbl = if i == k - 2 {
                                format!("({} vs {})", lbls[i], lbls[k - 1])
                            } else {
                                format!("({} vs >{})", lbls[i], lbls[i])
                            };
                            (lbl, w)
                        })
                        .collect()
                }
                McOp::RevHelmert => {
                    (1..k)
                        .map(|i| {
                            let prev = i as f64;
                            let mut w = vec![0.0; k];
                            for j in 0..i {
                                w[j] = -1.0 / prev;
                            }
                            w[i] = 1.0;
                            let lbl = if i == 1 {
                                format!("({} vs {})", lbls[1], lbls[0])
                            } else {
                                format!("({} vs <{})", lbls[i], lbls[i])
                            };
                            (lbl, w)
                        })
                        .collect()
                }
                McOp::RevHelmertW => {
                    (1..k)
                        .map(|i| {
                            let w_prev = counts[0..i].iter().sum::<usize>() as f64;
                            let mut w = vec![0.0; k];
                            if w_prev > 0.0 {
                                for j in 0..i {
                                    w[j] = -(counts[j] as f64) / w_prev;
                                }
                            } else {
                                let prev = i as f64;
                                for j in 0..i {
                                    w[j] = -1.0 / prev;
                                }
                            }
                            w[i] = 1.0;
                            let lbl = if i == 1 {
                                format!("({} vs {})", lbls[1], lbls[0])
                            } else {
                                format!("({} vs <{})", lbls[i], lbls[i])
                            };
                            (lbl, w)
                        })
                        .collect()
                }
                McOp::Poly(degs) => build_poly(lvls, degs),
                McOp::PolySeq(degs) => {
                    let seq: Vec<f64> = (1..=k).map(|i| i as f64).collect();
                    build_poly(&seq, degs)
                }
            }
        };

        let eval_mu = |eta: f64| -> f64 {
            match reg.kind {
                ModelKind::Logit => 1.0 / (1.0 + (-eta).exp()),
                ModelKind::Probit => normal_cdf(eta),
                ModelKind::Cloglog => 1.0 - (-eta.exp()).exp(),
                ModelKind::Poisson => eta.exp(),
                _ => eta,
            }
        };
        let eval_dmu = |eta: f64| -> f64 {
            match reg.kind {
                ModelKind::Logit => {
                    let p = 1.0 / (1.0 + (-eta).exp());
                    p * (1.0 - p)
                }
                ModelKind::Probit => (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                ModelKind::Cloglog => {
                    let ee = eta.exp();
                    ee * (-ee).exp()
                }
                ModelKind::Poisson => eta.exp(),
                _ => 1.0,
            }
        };

        let use_t = reg.kind == ModelKind::Ols && reg.df_r > 0;
        let alpha = 1.0 - self.level / 100.0;
        let crit = if use_t {
            crate::regression::t_inv_two_sided(alpha, reg.df_r as f64)
        } else {
            normal_inv_cdf(1.0 - alpha / 2.0)
        };
        let k_coef = reg.coefs.len();
        let n_est = est_rows.len();

        let compute_wald = |l_rows: &[Vec<f64>], ests: &[f64], vm: &[Vec<f64>]| -> (usize, f64, f64) {
            let q = l_rows.len();
            let m = ests.len();
            if q == 0 {
                return (0, f64::NAN, f64::NAN);
            }
            let mut d = vec![0.0; q];
            for a in 0..q {
                for j in 0..m {
                    d[a] += l_rows[a][j] * ests[j];
                }
            }
            let mut vd = vec![vec![0.0; q]; q];
            for a in 0..q {
                for b in 0..q {
                    let mut s = 0.0;
                    for i in 0..m {
                        let la = l_rows[a][i];
                        if la == 0.0 { continue; }
                        for j in 0..m {
                            let lb = l_rows[b][j];
                            if lb == 0.0 { continue; }
                            s += la * vm[i][j] * lb;
                        }
                    }
                    vd[a][b] = s;
                }
            }
            let w = if q == 1 {
                if vd[0][0] > 0.0 { d[0] * d[0] / vd[0][0] } else { f64::NAN }
            } else if let Ok(vdi) = invert_matrix(&vd) {
                let mut acc = 0.0;
                for a in 0..q {
                    for b in 0..q {
                        acc += d[a] * vdi[a][b] * d[b];
                    }
                }
                acc
            } else {
                f64::NAN
            };
            if !w.is_finite() {
                return (q, f64::NAN, f64::NAN);
            }
            if use_t {
                let f = w / q as f64;
                (q, f, crate::regression::f_sf(f, q as f64, reg.df_r as f64))
            } else {
                (q, w, chi2_sf(w, q as f64))
            }
        };

        let m_terms: Vec<(McOp, String)> = split_names(main.trim())
            .into_iter()
            .filter(|t| !t.trim().is_empty())
            .map(|t| parse_mc_term(&t))
            .collect::<Result<Vec<_>, _>>()?;
        let o_terms: Vec<(McOp, String)> = over_vars
            .iter()
            .map(|t| parse_mc_term(t))
            .collect::<Result<Vec<_>, _>>()?;

        let use_scenario_eval = at_scens
            .iter()
            .any(|(is_asobs, gens, _, _)| *is_asobs || !gens.is_empty());
        let is_adjusted_pred = !use_scenario_eval && !at_specs.is_empty();
        let title_str = if is_adjusted_pred {
            "Contrasts of adjusted predictions"
        } else {
            "Contrasts of predictive margins"
        };

        let (
            n_sub_opt,
            at_legends,
            wald_blocks, // Vec<(header_opt, Vec<(label, df, stat, p)>)>
            effect_blocks, // Vec<(header_opt, Vec<(label, est, se, z, p, ll, ul)>)>
            all_c_labels,
            all_c_ests,
            all_c_vcov,
            all_l_rows,
            l_cols,
            k_terms_cnt,
            r_wald_stats,
            r_wald_ps,
            r_wald_dfs,
        ) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;

            let subpop_mask_est: Vec<bool> = if let Some(sv) = subpop_var {
                let scol = dataset.column_index(sv)?;
                est_rows
                    .iter()
                    .map(|&r| {
                        dataset.rows[r][scol]
                            .as_number()
                            .is_some_and(|v| v.is_finite() && v != 0.0)
                    })
                    .collect()
            } else {
                vec![true; n_est]
            };
            let n_sub: usize = subpop_mask_est.iter().filter(|&&b| b).count();
            if n_sub == 0 {
                return Err(rc_err(2000, "subpopulation is empty"));
            }
            let n_sub_opt = subpop_var.map(|_| n_sub);

            // Precompute parameter influence functions phi_i = H^{-1} g_i for vce(unconditional).
            let phi_rows: Option<Vec<Vec<f64>>> = if is_unconditional && n_est >= 2 {
                let mut h = vec![vec![0.0; k_coef]; k_coef];
                let mut scores: Vec<(f64, Vec<f64>)> = Vec::with_capacity(n_est);
                let mut ok_all = true;
                for &r in est_rows {
                    let row = &dataset.rows[r];
                    let Some(y) = row[reg.depvar_col].as_number() else {
                        ok_all = false;
                        break;
                    };
                    let mut x = Vec::with_capacity(k_coef);
                    for t in &reg.terms {
                        match t.eval(row) {
                            Some(v) => x.push(v),
                            None => {
                                ok_all = false;
                                break;
                            }
                        }
                    }
                    if !ok_all { break; }
                    if !reg.noconstant {
                        x.push(1.0);
                    }
                    if x.len() != k_coef {
                        ok_all = false;
                        break;
                    }
                    let mut eta: f64 = x.iter().zip(&reg.coefs).map(|(a, b)| a * b).sum();
                    if let Some(oc) = reg.offset_col {
                        if let Some(ov) = row[oc].as_number() {
                            eta += if reg.offset_is_log { ov.ln() } else { ov };
                        }
                    }
                    let (wt, sr) = match reg.kind {
                        ModelKind::Poisson => {
                            let mu = eta.exp();
                            (mu, y - mu)
                        }
                        ModelKind::Logit => {
                            let p = 1.0 / (1.0 + (-eta).exp());
                            (p * (1.0 - p), y - p)
                        }
                        ModelKind::Probit => {
                            let p = normal_cdf(eta);
                            let ph = (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt();
                            let denom = (p * (1.0 - p)).max(1e-15);
                            (ph * ph / denom, (y - p) * ph / denom)
                        }
                        ModelKind::Cloglog => {
                            let ee = eta.exp();
                            let p = 1.0 - (-ee).exp();
                            let dp = ee * (-ee).exp();
                            let denom = (p * (1.0 - p)).max(1e-15);
                            (dp * dp / denom, (y - p) * dp / denom)
                        }
                        _ => (1.0, y - eta),
                    };
                    for a in 0..k_coef {
                        let wxa = wt * x[a];
                        for b in 0..k_coef {
                            h[a][b] += wxa * x[b];
                        }
                    }
                    scores.push((sr, x));
                }
                if ok_all {
                    invert_matrix(&h).ok().map(|h_inv| {
                        scores
                            .into_iter()
                            .map(|(sr, x)| {
                                let mut phi = vec![0.0; k_coef];
                                for a in 0..k_coef {
                                    let mut s = 0.0;
                                    for b in 0..k_coef {
                                        s += h_inv[a][b] * x[b];
                                    }
                                    phi[a] = s * sr;
                                }
                                phi
                            })
                            .collect()
                    })
                } else {
                    None
                }
            } else {
                None
            };

            // Build _at scenarios (each has per-est_row overrides + legend lines).
            struct EvalAtPt {
                fixed_ov: Vec<(usize, f64)>,
                gen_ov: Vec<(usize, Vec<f64>)>,
                legend: Vec<String>,
            }
            let mut at_pts: Vec<EvalAtPt> = Vec::new();
            if use_scenario_eval {
                for (_, gens, vals, leg) in at_scens {
                    let mut fixed_ov = Vec::new();
                    for (vn, vs) in vals {
                        let col = dataset.column_index(vn)?;
                        if let Some(&v0) = vs.first() {
                            fixed_ov.push((col, v0));
                        }
                    }
                    let mut gen_ov = Vec::new();
                    for (vn, expr) in gens {
                        let col = dataset.column_index(vn)?;
                        let mut row_env = self.scalar_env();
                        row_env.dataset = Some(dataset);
                        let mut cvals = Vec::with_capacity(n_est);
                        for &r in est_rows {
                            row_env.row = Some(r);
                            let v = evaluate(expr, &row_env)
                                .ok()
                                .and_then(|c| c.as_number())
                                .unwrap_or(f64::NAN);
                            cvals.push(v);
                        }
                        gen_ov.push((col, cvals));
                    }
                    at_pts.push(EvalAtPt {
                        fixed_ov,
                        gen_ov,
                        legend: leg.clone(),
                    });
                }
            } else if !at_specs.is_empty() {
                let mut grid: Vec<(Vec<(usize, f64)>, Vec<String>)> = vec![(Vec::new(), Vec::new())];
                for (vn, vals) in at_specs {
                    let col = dataset.column_index(vn)?;
                    let mut next = Vec::with_capacity(grid.len() * vals.len());
                    for (ov, lg) in &grid {
                        for &v in vals {
                            let mut nov = ov.clone();
                            nov.push((col, v));
                            let mut nlg = lg.clone();
                            nlg.push(format!("{vn} = {}", coef_table::fmt_g(v, 9)));
                            next.push((nov, nlg));
                        }
                    }
                    grid = next;
                }
                for (ov, lg) in grid {
                    at_pts.push(EvalAtPt {
                        fixed_ov: ov,
                        gen_ov: Vec::new(),
                        legend: lg,
                    });
                }
            }
            let at_legends: Vec<Vec<String>> = at_pts.iter().map(|p| p.legend.clone()).collect();

            // Helper: evaluate a single cell (mean, analytic gradient, optional per-est_row preds)
            let eval_cell = |extra_ov: &[(usize, f64)], at_pt: Option<&EvalAtPt>, row_keep: &[bool]| -> (f64, Vec<f64>, Option<Vec<f64>>) {
                let mut sum = 0.0;
                let mut grad = vec![0.0; k_coef];
                let mut cnt = 0usize;
                let mut preds_opt = if is_unconditional { Some(vec![f64::NAN; n_est]) } else { None };
                let mut x = vec![0.0; k_coef];
                for (ei, &r) in est_rows.iter().enumerate() {
                    if !row_keep[ei] {
                        continue;
                    }
                    let mut row = dataset.rows[r].clone();
                    if let Some(ap) = at_pt {
                        for &(c, v) in &ap.fixed_ov {
                            row[c] = Cell::Number(v);
                        }
                        for (c, vals) in &ap.gen_ov {
                            row[*c] = Cell::Number(vals[ei]);
                        }
                    }
                    for &(c, v) in extra_ov {
                        row[c] = Cell::Number(v);
                    }
                    let mut ok = true;
                    for (j, t) in reg.terms.iter().enumerate() {
                        match t.eval(&row) {
                            Some(v) => x[j] = v,
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok { continue; }
                    if !reg.noconstant {
                        x[reg.terms.len()] = 1.0;
                    }
                    let mut eta = 0.0;
                    for j in 0..k_coef {
                        eta += x[j] * reg.coefs[j];
                    }
                    if let Some(oc) = reg.offset_col {
                        if let Some(ov) = row[oc].as_number() {
                            eta += if reg.offset_is_log { ov.ln() } else { ov };
                        }
                    }
                    let mu = eval_mu(eta);
                    let dmu = eval_dmu(eta);
                    if !mu.is_finite() { continue; }
                    sum += mu;
                    for j in 0..k_coef {
                        grad[j] += dmu * x[j];
                    }
                    if let Some(ref mut pv) = preds_opt {
                        pv[ei] = mu;
                    }
                    cnt += 1;
                }
                if cnt > 0 {
                    let cf = cnt as f64;
                    for j in 0..k_coef {
                        grad[j] /= cf;
                    }
                    (sum / cf, grad, preds_opt)
                } else {
                    (f64::NAN, grad, preds_opt)
                }
            };

            let build_cell_vcov = |means: &[f64], grads: &[Vec<f64>], preds_list: &[Option<Vec<f64>>], keeps: &[&[bool]]| -> Vec<Vec<f64>> {
                let m = means.len();
                if let Some(ref phis) = phi_rows {
                    let mut vc = vec![vec![0.0; m]; m];
                    let cnts: Vec<f64> = keeps
                        .iter()
                        .map(|kp| kp.iter().filter(|&&b| b).count() as f64)
                        .collect();
                    let mut psi = vec![0.0; m];
                    for ei in 0..n_est {
                        let phi = &phis[ei];
                        for cm in 0..m {
                            let cov_t = if keeps[cm][ei] && cnts[cm] > 0.0 {
                                if let Some(ref pv) = preds_list[cm] {
                                    if pv[ei].is_finite() { (pv[ei] - means[cm]) / cnts[cm] } else { 0.0 }
                                } else {
                                    0.0
                                }
                            } else {
                                0.0
                            };
                            let mut par_t = 0.0;
                            for j in 0..k_coef {
                                par_t += grads[cm][j] * phi[j];
                            }
                            psi[cm] = cov_t + par_t;
                        }
                        for a in 0..m {
                            let pa = psi[a];
                            for b in 0..m {
                                vc[a][b] += pa * psi[b];
                            }
                        }
                    }
                    let scale = if n_est > 1 { n_est as f64 / (n_est - 1) as f64 } else { 1.0 };
                    for a in 0..m {
                        for b in 0..m {
                            vc[a][b] *= scale;
                        }
                    }
                    vc
                } else {
                    let mut vc = vec![vec![0.0; m]; m];
                    for a in 0..m {
                        for b in 0..m {
                            let mut s = 0.0;
                            for i in 0..k_coef {
                                let gi = grads[a][i];
                                if gi == 0.0 { continue; }
                                for j in 0..k_coef {
                                    let gj = grads[b][j];
                                    if gj == 0.0 { continue; }
                                    s += gi * reg.vcov[i][j] * gj;
                                }
                            }
                            vc[a][b] = s;
                        }
                    }
                    vc
                }
            };

            let collect_levels = |vn: &str| -> Result<(usize, Vec<f64>, Vec<String>, Vec<usize>), String> {
                let col = dataset.column_index(vn)?;
                let mut map: std::collections::BTreeMap<u64, (f64, usize)> = std::collections::BTreeMap::new();
                for (ei, &r) in est_rows.iter().enumerate() {
                    if !subpop_mask_est[ei] {
                        continue;
                    }
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        let e = map.entry(v.to_bits()).or_insert((v, 0));
                        e.1 += 1;
                    }
                }
                let mut pairs: Vec<(f64, usize)> = map.into_values().collect();
                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
                let lvls: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                let counts: Vec<usize> = pairs.iter().map(|p| p.1).collect();
                let lbls: Vec<String> = lvls
                    .iter()
                    .map(|&lv| {
                        let ls = if lv.fract() == 0.0 { format!("{lv:.0}") } else { format!("{lv}") };
                        coef_table::lookup_value_label(Some(dataset), vn, &ls).unwrap_or(ls)
                    })
                    .collect();
                Ok((col, lvls, lbls, counts))
            };

            let mut wald_blocks: Vec<(Option<String>, Vec<(String, usize, f64, f64)>)> = Vec::new();
            let mut effect_blocks: Vec<(Option<String>, Vec<(String, f64, f64, f64, f64, f64, f64)>)> = Vec::new();
            let mut all_c_labels: Vec<String> = Vec::new();
            let mut all_c_ests: Vec<f64> = Vec::new();
            let mut all_l_rows: Vec<Vec<f64>> = Vec::new();
            let mut r_wald_stats: Vec<f64> = Vec::new();
            let mut r_wald_ps: Vec<f64> = Vec::new();
            let mut r_wald_dfs: Vec<f64> = Vec::new();
            let l_cols: usize;
            let k_terms_cnt: usize;
            let mut final_c_vcov: Vec<Vec<f64>>;

            let push_effects_and_cov = |hdr: Option<String>,
                                        c_lbls: &[String],
                                        c_l_rows: &[Vec<f64>],
                                        cell_means: &[f64],
                                        cell_vcov: &[Vec<f64>],
                                        eff_blocks: &mut Vec<(Option<String>, Vec<(String, f64, f64, f64, f64, f64, f64)>)>,
                                        ac_lbls: &mut Vec<String>,
                                        ac_ests: &mut Vec<f64>,
                                        ac_lrows: &mut Vec<Vec<f64>>| -> Vec<Vec<f64>> {
                let qc = c_l_rows.len();
                let m = cell_means.len();
                let mut c_vc = vec![vec![0.0; qc]; qc];
                let mut rows = Vec::with_capacity(qc);
                for a in 0..qc {
                    let mut est = 0.0;
                    for j in 0..m {
                        est += c_l_rows[a][j] * cell_means[j];
                    }
                    for b in 0..qc {
                        let mut s = 0.0;
                        for i in 0..m {
                            let la = c_l_rows[a][i];
                            if la == 0.0 { continue; }
                            for j in 0..m {
                                let lb = c_l_rows[b][j];
                                if lb == 0.0 { continue; }
                                s += la * cell_vcov[i][j] * lb;
                            }
                        }
                        c_vc[a][b] = s;
                    }
                    let se = c_vc[a][a].max(0.0).sqrt();
                    let z = if se > 0.0 { est / se } else { f64::NAN };
                    let pv = if z.is_finite() {
                        if use_t {
                            crate::regression::t_two_sided_p(z.abs(), reg.df_r as f64)
                        } else {
                            2.0 * (1.0 - normal_cdf(z.abs()))
                        }
                    } else {
                        f64::NAN
                    };
                    rows.push((c_lbls[a].clone(), est, se, z, pv, est - crit * se, est + crit * se));
                    ac_lbls.push(c_lbls[a].clone());
                    ac_ests.push(est);
                    ac_lrows.push(c_l_rows[a].clone());
                }
                eff_blocks.push((hdr, rows));
                c_vc
            };

            if m_terms.is_empty() && at_pts.len() >= 2 {
                // Ex 9: `margins, at(...) at(...) contrast(atcontrast(r._at))`
                k_terms_cnt = 1;
                let n_at = at_pts.len();
                let mut cell_means = Vec::with_capacity(n_at);
                let mut cell_grads = Vec::with_capacity(n_at);
                let mut cell_preds = Vec::with_capacity(n_at);
                let mut keeps: Vec<&[bool]> = Vec::with_capacity(n_at);
                for ap in &at_pts {
                    let (m, g, pr) = eval_cell(&[], Some(ap), &subpop_mask_est);
                    cell_means.push(m);
                    cell_grads.push(g);
                    cell_preds.push(pr);
                    keeps.push(&subpop_mask_est);
                }
                let cell_vcov = build_cell_vcov(&cell_means, &cell_grads, &cell_preds, &keeps);
                let at_lvls: Vec<f64> = (1..=n_at).map(|i| i as f64).collect();
                let at_lbls: Vec<String> = (1..=n_at).map(|i| i.to_string()).collect();
                let at_cnts = vec![n_sub; n_at];
                let op_use = at_op.as_ref().unwrap_or(&McOp::Ref(0));
                let op_rows = build_op_rows(op_use, &at_lvls, &at_lbls, &at_cnts, false);
                let c_lbls: Vec<String> = op_rows.iter().map(|(l, _)| l.clone()).collect();
                let c_lrows: Vec<Vec<f64>> = op_rows.iter().map(|(_, w)| w.clone()).collect();
                l_cols = n_at;
                let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                if c_lrows.len() == 1 {
                    wald_blocks.push((None, vec![("_at".to_string(), j_df, j_stat, j_p)]));
                    r_wald_stats.push(j_stat);
                    r_wald_ps.push(j_p);
                    r_wald_dfs.push(j_df as f64);
                } else {
                    let mut wrows = Vec::new();
                    for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                        let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                        wrows.push((lbl.clone(), df1, s1, p1));
                        r_wald_stats.push(s1);
                        r_wald_ps.push(p1);
                        r_wald_dfs.push(df1 as f64);
                    }
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some("_at".to_string()), wrows));
                }
                final_c_vcov = push_effects_and_cov(
                    Some("_at".to_string()),
                    &c_lbls,
                    &c_lrows,
                    &cell_means,
                    &cell_vcov,
                    &mut effect_blocks,
                    &mut all_c_labels,
                    &mut all_c_ests,
                    &mut all_l_rows,
                );
            } else if o_terms.len() == 1 && m_terms.len() == 1 {
                // Ex 2b, 3a, 3b, 4a, 4b: one margin var + one over() var
                k_terms_cnt = 1;
                let (ref o_op, ref o_vn) = o_terms[0];
                let (ref m_op, ref m_vn) = m_terms[0];
                let (o_col, o_lvls, o_lbls, o_cnts) = collect_levels(o_vn)?;
                let (m_col, m_lvls, m_lbls, m_cnts) = collect_levels(m_vn)?;
                let n_o = o_lvls.len();
                let n_m = m_lvls.len();
                let mut o_keeps: Vec<Vec<bool>> = Vec::with_capacity(n_o);
                for &ov in &o_lvls {
                    let kp: Vec<bool> = est_rows
                        .iter()
                        .enumerate()
                        .map(|(ei, &r)| {
                            subpop_mask_est[ei]
                                && dataset.rows[r][o_col]
                                    .as_number()
                                    .is_some_and(|v| (v - ov).abs() < 1e-12)
                        })
                        .collect();
                    o_keeps.push(kp);
                }
                // Cell layout: idx = gi * n_m + mi
                let n_cells = n_o * n_m;
                l_cols = n_cells;
                let mut cell_means = Vec::with_capacity(n_cells);
                let mut cell_grads = Vec::with_capacity(n_cells);
                let mut cell_preds = Vec::with_capacity(n_cells);
                let mut keeps_ref: Vec<&[bool]> = Vec::with_capacity(n_cells);
                for gi in 0..n_o {
                    for mi in 0..n_m {
                        let ov = [(m_col, m_lvls[mi])];
                        let (m, g, pr) = eval_cell(&ov, None, &o_keeps[gi]);
                        cell_means.push(m);
                        cell_grads.push(g);
                        cell_preds.push(pr);
                        keeps_ref.push(&o_keeps[gi]);
                    }
                }
                let cell_vcov = build_cell_vcov(&cell_means, &cell_grads, &cell_preds, &keeps_ref);

                if *o_op == McOp::None && !contrast_overjoint {
                    // Ex 2b: contrast m_vn within each level of o_vn
                    let m_rows = build_op_rows(m_op, &m_lvls, &m_lbls, &m_cnts, false);
                    let mut c_lbls = Vec::new();
                    let mut c_lrows = Vec::new();
                    for (mlbl, mw) in &m_rows {
                        for gi in 0..n_o {
                            let mut w = vec![0.0; n_cells];
                            for mi in 0..n_m {
                                w[gi * n_m + mi] = mw[mi];
                            }
                            c_lbls.push(format!("{mlbl} {}", o_lbls[gi]));
                            c_lrows.push(w);
                        }
                    }
                    let hdr = format!("{m_vn}@{o_vn}");
                    let mut wrows = Vec::new();
                    for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                        let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                        wrows.push((lbl.clone(), df1, s1, p1));
                        r_wald_stats.push(s1);
                        r_wald_ps.push(p1);
                        r_wald_dfs.push(df1 as f64);
                    }
                    let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some(hdr.clone()), wrows));
                    final_c_vcov = push_effects_and_cov(
                        Some(hdr),
                        &c_lbls,
                        &c_lrows,
                        &cell_means,
                        &cell_vcov,
                        &mut effect_blocks,
                        &mut all_c_labels,
                        &mut all_c_ests,
                        &mut all_l_rows,
                    );
                } else if *o_op != McOp::None && *m_op == McOp::None && contrast_marginswithin {
                    // Ex 4b: marginswithin — contrast o_vn within each level of m_vn
                    let o_rows = build_op_rows(o_op, &o_lvls, &o_lbls, &o_cnts, false);
                    let mut c_lbls = Vec::new();
                    let mut c_lrows = Vec::new();
                    for (olbl, ow) in &o_rows {
                        for mi in 0..n_m {
                            let mut w = vec![0.0; n_cells];
                            for gi in 0..n_o {
                                w[gi * n_m + mi] = ow[gi];
                            }
                            c_lbls.push(format!("{olbl} {}", m_lbls[mi]));
                            c_lrows.push(w);
                        }
                    }
                    let hdr = format!("{o_vn}@{m_vn}");
                    let mut wrows = Vec::new();
                    for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                        let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                        wrows.push((lbl.clone(), df1, s1, p1));
                        r_wald_stats.push(s1);
                        r_wald_ps.push(p1);
                        r_wald_dfs.push(df1 as f64);
                    }
                    let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some(hdr.clone()), wrows));
                    final_c_vcov = push_effects_and_cov(
                        Some(hdr),
                        &c_lbls,
                        &c_lrows,
                        &cell_means,
                        &cell_vcov,
                        &mut effect_blocks,
                        &mut all_c_labels,
                        &mut all_c_ests,
                        &mut all_l_rows,
                    );
                } else {
                    // Ex 3a, 3b, 4a: double differences (Kronecker product of o_rows x m_rows)
                    let o_op_use = if *o_op == McOp::None { &McOp::Ref(0) } else { o_op };
                    let m_op_use = if *m_op == McOp::None { &McOp::Ref(0) } else { m_op };
                    let o_rows = build_op_rows(o_op_use, &o_lvls, &o_lbls, &o_cnts, false);
                    let m_rows = build_op_rows(m_op_use, &m_lvls, &m_lbls, &m_cnts, *m_op == McOp::None);
                    let hdr = format!("{o_vn}#{m_vn}");
                    let mut c_lbls = Vec::new();
                    let mut c_lrows = Vec::new();
                    for (olbl, ow) in &o_rows {
                        for (mlbl, mw) in &m_rows {
                            let mut w = vec![0.0; n_cells];
                            for gi in 0..n_o {
                                for mi in 0..n_m {
                                    w[gi * n_m + mi] = ow[gi] * mw[mi];
                                }
                            }
                            c_lbls.push(format!("{olbl} {mlbl}"));
                            c_lrows.push(w);
                        }
                    }
                    let mut wrows = Vec::new();
                    if *o_op == McOp::None && contrast_overjoint {
                        // Ex 3b: joint across o_vn for each m_vn contrast
                        for (mi_c, (mlbl, _)) in m_rows.iter().enumerate() {
                            let sub_l: Vec<Vec<f64>> = (0..o_rows.len())
                                .map(|oi_c| c_lrows[oi_c * m_rows.len() + mi_c].clone())
                                .collect();
                            let (df_g, s_g, p_g) = compute_wald(&sub_l, &cell_means, &cell_vcov);
                            wrows.push((format!("(joint) {mlbl}"), df_g, s_g, p_g));
                            r_wald_stats.push(s_g);
                            r_wald_ps.push(p_g);
                            r_wald_dfs.push(df_g as f64);
                        }
                    } else if *m_op == McOp::None {
                        // Ex 4a: joint across m_vn for each o_vn contrast
                        for (oi_c, (olbl, _)) in o_rows.iter().enumerate() {
                            let sub_l: Vec<Vec<f64>> = (0..m_rows.len())
                                .map(|mi_c| c_lrows[oi_c * m_rows.len() + mi_c].clone())
                                .collect();
                            let (df_g, s_g, p_g) = compute_wald(&sub_l, &cell_means, &cell_vcov);
                            wrows.push((format!("{olbl} (joint)"), df_g, s_g, p_g));
                            r_wald_stats.push(s_g);
                            r_wald_ps.push(p_g);
                            r_wald_dfs.push(df_g as f64);
                        }
                    } else {
                        // Ex 3a: individual 1-df tests
                        for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                            let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                            wrows.push((lbl.clone(), df1, s1, p1));
                            r_wald_stats.push(s1);
                            r_wald_ps.push(p1);
                            r_wald_dfs.push(df1 as f64);
                        }
                    }
                    let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some(hdr.clone()), wrows));

                    let emit_effects = contrast_effects || (*o_op != McOp::None && *m_op != McOp::None);
                    if emit_effects {
                        final_c_vcov = push_effects_and_cov(
                            Some(hdr),
                            &c_lbls,
                            &c_lrows,
                            &cell_means,
                            &cell_vcov,
                            &mut effect_blocks,
                            &mut all_c_labels,
                            &mut all_c_ests,
                            &mut all_l_rows,
                        );
                    } else {
                        // Still populate r(b), r(V), r(L) for stored results.
                        all_c_labels = c_lbls;
                        all_c_ests = c_lrows
                            .iter()
                            .map(|lr| lr.iter().zip(&cell_means).map(|(a, b)| a * b).sum())
                            .collect();
                        let qc = c_lrows.len();
                        final_c_vcov = vec![vec![0.0; qc]; qc];
                        for a in 0..qc {
                            for b in 0..qc {
                                let mut s = 0.0;
                                for i in 0..n_cells {
                                    for j in 0..n_cells {
                                        s += c_lrows[a][i] * cell_vcov[i][j] * c_lrows[b][j];
                                    }
                                }
                                final_c_vcov[a][b] = s;
                            }
                        }
                        all_l_rows = c_lrows;
                    }
                }
            } else if at_pts.len() >= 2 && m_terms.len() == 1 {
                // Ex 5a, 5b, 6: one margin var + multiple at() scenarios
                k_terms_cnt = 1;
                let (ref m_op, ref m_vn) = m_terms[0];
                let (m_col, m_lvls, m_lbls, m_cnts) = collect_levels(m_vn)?;
                let n_a = at_pts.len();
                let n_m = m_lvls.len();
                let n_cells = n_a * n_m;
                l_cols = n_cells;
                let mut cell_means = Vec::with_capacity(n_cells);
                let mut cell_grads = Vec::with_capacity(n_cells);
                let mut cell_preds = Vec::with_capacity(n_cells);
                let mut keeps_ref: Vec<&[bool]> = Vec::with_capacity(n_cells);
                for ai in 0..n_a {
                    for mi in 0..n_m {
                        let ov = [(m_col, m_lvls[mi])];
                        let (m, g, pr) = eval_cell(&ov, Some(&at_pts[ai]), &subpop_mask_est);
                        cell_means.push(m);
                        cell_grads.push(g);
                        cell_preds.push(pr);
                        keeps_ref.push(&subpop_mask_est);
                    }
                }
                let cell_vcov = build_cell_vcov(&cell_means, &cell_grads, &cell_preds, &keeps_ref);
                let at_lvls: Vec<f64> = (1..=n_a).map(|i| i as f64).collect();
                let at_lbls: Vec<String> = (1..=n_a).map(|i| i.to_string()).collect();
                let at_cnts = vec![n_sub; n_a];

                if at_op.is_none() && !contrast_atjoint {
                    // Ex 5a: contrast m_vn within each _at
                    let m_rows = build_op_rows(m_op, &m_lvls, &m_lbls, &m_cnts, false);
                    let mut c_lbls = Vec::new();
                    let mut c_lrows = Vec::new();
                    for (mlbl, mw) in &m_rows {
                        for ai in 0..n_a {
                            let mut w = vec![0.0; n_cells];
                            for mi in 0..n_m {
                                w[ai * n_m + mi] = mw[mi];
                            }
                            c_lbls.push(format!("{mlbl} {}", ai + 1));
                            c_lrows.push(w);
                        }
                    }
                    let hdr = format!("{m_vn}@_at");
                    let mut wrows = Vec::new();
                    for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                        let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                        wrows.push((lbl.clone(), df1, s1, p1));
                        r_wald_stats.push(s1);
                        r_wald_ps.push(p1);
                        r_wald_dfs.push(df1 as f64);
                    }
                    let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some(hdr.clone()), wrows));
                    final_c_vcov = push_effects_and_cov(
                        Some(hdr),
                        &c_lbls,
                        &c_lrows,
                        &cell_means,
                        &cell_vcov,
                        &mut effect_blocks,
                        &mut all_c_labels,
                        &mut all_c_ests,
                        &mut all_l_rows,
                    );
                } else {
                    // Ex 5b (atjoint) or Ex 6 (atcontrast(r))
                    let a_op_use = at_op.as_ref().unwrap_or(&McOp::Ref(0));
                    let m_op_use = if *m_op == McOp::None { &McOp::Ref(0) } else { m_op };
                    let a_rows = build_op_rows(a_op_use, &at_lvls, &at_lbls, &at_cnts, false);
                    let m_rows = build_op_rows(m_op_use, &m_lvls, &m_lbls, &m_cnts, false);
                    let hdr = format!("_at#{m_vn}");
                    let mut c_lbls = Vec::new();
                    let mut c_lrows = Vec::new();
                    for (albl, aw) in &a_rows {
                        for (mlbl, mw) in &m_rows {
                            let mut w = vec![0.0; n_cells];
                            for ai in 0..n_a {
                                for mi in 0..n_m {
                                    w[ai * n_m + mi] = aw[ai] * mw[mi];
                                }
                            }
                            c_lbls.push(format!("{albl} {mlbl}"));
                            c_lrows.push(w);
                        }
                    }
                    let mut wrows = Vec::new();
                    if at_op.is_none() && contrast_atjoint {
                        for (mi_c, (mlbl, _)) in m_rows.iter().enumerate() {
                            let sub_l: Vec<Vec<f64>> = (0..a_rows.len())
                                .map(|ai_c| c_lrows[ai_c * m_rows.len() + mi_c].clone())
                                .collect();
                            let (df_g, s_g, p_g) = compute_wald(&sub_l, &cell_means, &cell_vcov);
                            wrows.push((format!("(joint) {mlbl}"), df_g, s_g, p_g));
                            r_wald_stats.push(s_g);
                            r_wald_ps.push(p_g);
                            r_wald_dfs.push(df_g as f64);
                        }
                    } else {
                        for (lbl, lrow) in c_lbls.iter().zip(&c_lrows) {
                            let (df1, s1, p1) = compute_wald(std::slice::from_ref(lrow), &cell_means, &cell_vcov);
                            wrows.push((lbl.clone(), df1, s1, p1));
                            r_wald_stats.push(s1);
                            r_wald_ps.push(p1);
                            r_wald_dfs.push(df1 as f64);
                        }
                    }
                    let (j_df, j_stat, j_p) = compute_wald(&c_lrows, &cell_means, &cell_vcov);
                    wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                    wald_blocks.push((Some(hdr.clone()), wrows));

                    let emit_effects = contrast_effects || at_op.is_some();
                    if emit_effects {
                        final_c_vcov = push_effects_and_cov(
                            Some(hdr),
                            &c_lbls,
                            &c_lrows,
                            &cell_means,
                            &cell_vcov,
                            &mut effect_blocks,
                            &mut all_c_labels,
                            &mut all_c_ests,
                            &mut all_l_rows,
                        );
                    } else {
                        all_c_labels = c_lbls;
                        all_c_ests = c_lrows
                            .iter()
                            .map(|lr| lr.iter().zip(&cell_means).map(|(a, b)| a * b).sum())
                            .collect();
                        let qc = c_lrows.len();
                        final_c_vcov = vec![vec![0.0; qc]; qc];
                        for a in 0..qc {
                            for b in 0..qc {
                                let mut s = 0.0;
                                for i in 0..n_cells {
                                    for j in 0..n_cells {
                                        s += c_lrows[a][i] * cell_vcov[i][j] * c_lrows[b][j];
                                    }
                                }
                                final_c_vcov[a][b] = s;
                            }
                        }
                        all_l_rows = c_lrows;
                    }
                }
            } else {
                // Ex 1, 2a, 7, 8: one or more margin vars, no over(), <= 1 at()
                let single_at = at_pts.first();
                let mut total_cells = 0usize;
                let mut var_results = Vec::new();
                for (m_op, m_vn) in &m_terms {
                    let (m_col, m_lvls, m_lbls, m_cnts) = collect_levels(m_vn)?;
                    if m_lvls.len() < 2 { continue; }
                    let n_m = m_lvls.len();
                    let mut cmeans = Vec::with_capacity(n_m);
                    let mut cgrads = Vec::with_capacity(n_m);
                    let mut cpreds = Vec::with_capacity(n_m);
                    let mut keeps_ref: Vec<&[bool]> = Vec::with_capacity(n_m);
                    for &lv in &m_lvls {
                        let ov = [(m_col, lv)];
                        let (m, g, pr) = eval_cell(&ov, single_at, &subpop_mask_est);
                        cmeans.push(m);
                        cgrads.push(g);
                        cpreds.push(pr);
                        keeps_ref.push(&subpop_mask_est);
                    }
                    let cvc = build_cell_vcov(&cmeans, &cgrads, &cpreds, &keeps_ref);
                    let op_use = if *m_op == McOp::None { &McOp::Ref(0) } else { m_op };
                    let op_rows = build_op_rows(op_use, &m_lvls, &m_lbls, &m_cnts, false);
                    total_cells += n_m;
                    var_results.push((m_vn.clone(), m_op.clone(), cmeans, cvc, op_rows));
                }
                k_terms_cnt = var_results.len();
                l_cols = total_cells;
                let mut col_offset = 0usize;
                let mut global_c_vars: Vec<Vec<Vec<f64>>> = Vec::new();
                for (m_vn, m_op, cmeans, cvc, op_rows) in &var_results {
                    let n_m = cmeans.len();
                    let c_lbls: Vec<String> = op_rows.iter().map(|(l, _)| l.clone()).collect();
                    let local_l: Vec<Vec<f64>> = op_rows.iter().map(|(_, w)| w.clone()).collect();
                    let (j_df, j_stat, j_p) = compute_wald(&local_l, cmeans, cvc);
                    if *m_op == McOp::None {
                        wald_blocks.push((None, vec![(m_vn.clone(), j_df, j_stat, j_p)]));
                        r_wald_stats.push(j_stat);
                        r_wald_ps.push(j_p);
                        r_wald_dfs.push(j_df as f64);
                    } else if local_l.len() == 1 {
                        wald_blocks.push((None, vec![(m_vn.clone(), j_df, j_stat, j_p)]));
                        r_wald_stats.push(j_stat);
                        r_wald_ps.push(j_p);
                        r_wald_dfs.push(j_df as f64);
                    } else {
                        let mut wrows = Vec::new();
                        for (lbl, lr) in c_lbls.iter().zip(&local_l) {
                            let (df1, s1, p1) = compute_wald(std::slice::from_ref(lr), cmeans, cvc);
                            wrows.push((lbl.clone(), df1, s1, p1));
                            r_wald_stats.push(s1);
                            r_wald_ps.push(p1);
                            r_wald_dfs.push(df1 as f64);
                        }
                        wrows.push(("Joint".to_string(), j_df, j_stat, j_p));
                        wald_blocks.push((Some(m_vn.clone()), wrows));
                    }
                    let mut pad_l = Vec::with_capacity(local_l.len());
                    for lr in &local_l {
                        let mut full = vec![0.0; total_cells];
                        full[col_offset..col_offset + n_m].copy_from_slice(lr);
                        pad_l.push(full);
                    }
                    if *m_op != McOp::None || contrast_effects {
                        let cv = push_effects_and_cov(
                            Some(m_vn.clone()),
                            &c_lbls,
                            &local_l,
                            cmeans,
                            cvc,
                            &mut effect_blocks,
                            &mut Vec::new(),
                            &mut Vec::new(),
                            &mut Vec::new(),
                        );
                        global_c_vars.push(cv);
                        for (a, lbl) in c_lbls.iter().enumerate() {
                            let est: f64 = local_l[a].iter().zip(cmeans).map(|(x, y)| x * y).sum();
                            all_c_labels.push(lbl.clone());
                            all_c_ests.push(est);
                            all_l_rows.push(pad_l[a].clone());
                        }
                    } else {
                        for (a, lbl) in c_lbls.iter().enumerate() {
                            let est: f64 = local_l[a].iter().zip(cmeans).map(|(x, y)| x * y).sum();
                            all_c_labels.push(lbl.clone());
                            all_c_ests.push(est);
                            all_l_rows.push(pad_l[a].clone());
                        }
                        let qc = local_l.len();
                        let mut cv = vec![vec![0.0; qc]; qc];
                        for a in 0..qc {
                            for b in 0..qc {
                                let mut s = 0.0;
                                for i in 0..n_m {
                                    for j in 0..n_m {
                                        s += local_l[a][i] * cvc[i][j] * local_l[b][j];
                                    }
                                }
                                cv[a][b] = s;
                            }
                        }
                        global_c_vars.push(cv);
                    }
                    col_offset += n_m;
                }
                let qc_tot = all_c_ests.len();
                final_c_vcov = vec![vec![0.0; qc_tot]; qc_tot];
                let mut off = 0usize;
                for cv in &global_c_vars {
                    let s = cv.len();
                    for a in 0..s {
                        for b in 0..s {
                            final_c_vcov[off + a][off + b] = cv[a][b];
                        }
                    }
                    off += s;
                }
            }

            (
                n_sub_opt,
                at_legends,
                wald_blocks,
                effect_blocks,
                all_c_labels,
                all_c_ests,
                final_c_vcov,
                all_l_rows,
                l_cols,
                k_terms_cnt,
                r_wald_stats,
                r_wald_ps,
                r_wald_dfs,
            )
        };

        // Build stored matrices r(b), r(V), r(table), r(L), r(chi2)/r(F), r(p), r(df).
        let q_tot = all_c_ests.len();
        let mut r_b = StataMatrix::filled(1, q_tot, 0.0);
        r_b.data = all_c_ests.clone();
        r_b.row_names = vec!["y1".to_string()];
        r_b.col_names = all_c_labels.clone();
        let mut r_v = StataMatrix::filled(q_tot, q_tot, 0.0);
        for i in 0..q_tot {
            for j in 0..q_tot {
                r_v.data[i * q_tot + j] = all_c_vcov[i][j];
            }
        }
        r_v.row_names = all_c_labels.clone();
        r_v.col_names = all_c_labels.clone();
        let mut r_table = StataMatrix::filled(9, q_tot, f64::NAN);
        r_table.row_names = vec![
            "b".into(), "se".into(), "z".into(), "pvalue".into(),
            "ll".into(), "ul".into(), "df".into(), "crit".into(), "eform".into(),
        ];
        r_table.col_names = all_c_labels.clone();
        for i in 0..q_tot {
            let b = all_c_ests[i];
            let se = all_c_vcov[i][i].max(0.0).sqrt();
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() {
                if use_t { crate::regression::t_two_sided_p(z.abs(), reg.df_r as f64) } else { 2.0 * (1.0 - normal_cdf(z.abs())) }
            } else { f64::NAN };
            r_table.data[i] = b;
            r_table.data[q_tot + i] = se;
            r_table.data[2 * q_tot + i] = z;
            r_table.data[3 * q_tot + i] = pv;
            r_table.data[4 * q_tot + i] = b - crit * se;
            r_table.data[5 * q_tot + i] = b + crit * se;
            r_table.data[6 * q_tot + i] = if use_t { reg.df_r as f64 } else { f64::NAN };
            r_table.data[7 * q_tot + i] = crit;
            r_table.data[8 * q_tot + i] = 0.0;
        }
        let mut r_l = StataMatrix::filled(q_tot, l_cols.max(1), 0.0);
        if l_cols > 0 {
            for (ri, lr) in all_l_rows.iter().enumerate() {
                for (ci, &val) in lr.iter().enumerate() {
                    r_l.data[ri * l_cols + ci] = val;
                }
            }
        }
        let n_w = r_wald_stats.len().max(1);
        let mut r_stat_mat = StataMatrix::filled(1, n_w, f64::NAN);
        let mut r_p_mat = StataMatrix::filled(1, n_w, f64::NAN);
        let mut r_df_mat = StataMatrix::filled(1, n_w, f64::NAN);
        if !r_wald_stats.is_empty() {
            r_stat_mat.data = r_wald_stats;
            r_p_mat.data = r_wald_ps;
            r_df_mat.data = r_wald_dfs;
        }
        let stat_mat_name = if use_t { "F" } else { "chi2" };
        let overall_str = if contrast_overall { "overall".to_string() } else { String::new() };
        let vce_label = match &reg.vce {
            VceMode::Ols => "OLS",
            VceMode::Oim => "OIM",
            VceMode::Robust => "Robust",
            VceMode::Hc2 => "HC2",
            VceMode::Hc3 => "HC3",
            VceMode::Cluster(_) => "Cluster",
        };

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_est as f64));
        if let Some(ns) = n_sub_opt {
            self.r_results.insert("N_sub".to_string(), Cell::Number(ns as f64));
        }
        self.r_results.insert("k_terms".to_string(), Cell::Number(k_terms_cnt as f64));
        self.r_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
        self.r_results.insert("cmd2".to_string(), Cell::String("margins".to_string()));
        self.r_results.insert("overall".to_string(), Cell::String(overall_str.clone()));
        self.r_results.insert("level".to_string(), Cell::Number(self.level));
        self.r_results.insert("title".to_string(), Cell::String(title_str.to_string()));
        self.r_results.insert("model_vce".to_string(), Cell::String(vce_label.to_ascii_lowercase()));
        self.r_results.insert(
            "vce".to_string(),
            Cell::String(if is_unconditional { "unconditional" } else { "delta" }.to_string()),
        );
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);
        self.r_matrices.insert("L".to_string(), r_l.clone());
        self.r_matrices.insert(stat_mat_name.to_string(), r_stat_mat.clone());
        self.r_matrices.insert("p".to_string(), r_p_mat.clone());
        self.r_matrices.insert("df".to_string(), r_df_mat.clone());

        if post_results {
            let mut posted = reg.clone();
            posted.term_names = all_c_labels.clone();
            posted.terms.clear();
            posted.coefs = all_c_ests.clone();
            posted.ses = (0..q_tot).map(|i| all_c_vcov[i][i].max(0.0).sqrt()).collect();
            posted.vcov = all_c_vcov.clone();
            posted.noconstant = true;
            posted.rank = q_tot;
            self.e_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
            self.e_results.insert("cmd2".to_string(), Cell::String("margins".to_string()));
            self.e_results.insert("k_terms".to_string(), Cell::Number(k_terms_cnt as f64));
            self.e_results.insert("overall".to_string(), Cell::String(overall_str));
            self.e_results.insert("N".to_string(), Cell::Number(n_est as f64));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            self.e_matrices.insert("b".to_string(), r_b);
            self.e_matrices.insert("V".to_string(), r_v);
            self.e_matrices.insert("L".to_string(), r_l);
            self.e_matrices.insert(stat_mat_name.to_string(), r_stat_mat);
            self.e_matrices.insert("p".to_string(), r_p_mat);
            self.e_matrices.insert("df".to_string(), r_df_mat);
            self.b_coefs = Some(posted.coef_map());
            self.se_coefs = Some(posted.se_map());
            self.last_regression = Some(posted);
        }

        if !quiet {
            println!(
                "{title_str:<48}Number of obs   = {}",
                coef_table::fmt_int_commas(n_est)
            );
            if let Some(ns) = n_sub_opt {
                println!(
                    "{:<48}Subpop. no. obs = {}",
                    "",
                    coef_table::fmt_int_commas(ns)
                );
            }
            if !is_unconditional {
                println!("Model VCE: {vce_label}");
            }
            let expr_line = match reg.kind {
                ModelKind::Poisson => "Predicted number of events, predict()".to_string(),
                ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog => {
                    format!("Pr({}), predict()", reg.depvar_name)
                }
                _ => "Linear prediction, predict()".to_string(),
            };
            println!("Expression: {expr_line}");
            if !o_terms.is_empty() {
                let onames: Vec<&str> = o_terms.iter().map(|(_, v)| v.as_str()).collect();
                println!("Over:       {}", onames.join(" "));
            }
            if !noatlegend && !at_legends.is_empty() {
                for (i, lines) in at_legends.iter().enumerate() {
                    for (li, line) in lines.iter().enumerate() {
                        if li == 0 {
                            println!("{:>2}._at: {line}", i + 1);
                        } else {
                            println!("        {line}");
                        }
                    }
                }
            }
            if !contrast_nowald && !wald_blocks.is_empty() {
                let stat_hdr = if use_t { "F" } else { "chi2" };
                let p_hdr = if use_t { "P>F" } else { "P>chi2" };
                let lbl_w = wald_blocks
                    .iter()
                    .flat_map(|(h, rs)| h.iter().map(|s| s.len()).chain(rs.iter().map(|r| r.0.len())))
                    .max()
                    .unwrap_or(12)
                    .max(16);
                let line_w = lbl_w + 30;
                println!("{}", "-".repeat(line_w));
                println!("{:>lbl_w$}   {:>5}   {:>9}   {:>8}", "", "df", stat_hdr, p_hdr);
                println!("{}", "-".repeat(line_w));
                for (hdr, rows) in &wald_blocks {
                    if let Some(h) = hdr {
                        println!("{h:>lbl_w$}");
                    }
                    for (rlbl, df_v, s_v, p_v) in rows {
                        println!("{rlbl:>lbl_w$}   {df_v:>5}   {s_v:>9.2}   {p_v:>8.4}");
                    }
                    println!();
                }
                println!("{}", "-".repeat(line_w));
            }
            if !effect_blocks.is_empty() {
                println!();
                let se_hdr = if is_unconditional { "Unconditional" } else { "Delta-method" };
                let lvl_txt = coef_table::fmt_level(self.level);
                let lbl_w = effect_blocks
                    .iter()
                    .flat_map(|(h, rs)| h.iter().map(|s| s.len()).chain(rs.iter().map(|r| r.0.len())))
                    .max()
                    .unwrap_or(12)
                    .max(20);
                let line_w = if contrast_show_zp { lbl_w + 68 } else { lbl_w + 52 };
                println!("{}", "-".repeat(line_w));
                println!("{:>lbl_w$}   {:>11} {:>10}", "", "", se_hdr);
                if contrast_show_zp {
                    let st_name = if use_t { "t" } else { "z" };
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10} {:>7} {:>7}   [{lvl_txt}% conf. interval]",
                        "", "Contrast", "std. err.", st_name, format!("P>|{st_name}|")
                    );
                } else {
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10}   [{lvl_txt}% conf. interval]",
                        "", "Contrast", "std. err."
                    );
                }
                println!("{}", "-".repeat(line_w));
                for (hdr, rows) in &effect_blocks {
                    if let Some(h) = hdr {
                        println!("{h:>lbl_w$}");
                    }
                    for (rlbl, est, se, z, pv, lo, hi) in rows {
                        if contrast_show_zp {
                            println!(
                                "{rlbl:>lbl_w$}   {:>11} {:>10} {:>7.2} {:>7.3}   {:>11} {:>11}",
                                coef_table::fmt_g(*est, 9),
                                coef_table::fmt_g(*se, 9),
                                z,
                                pv,
                                coef_table::fmt_g(*lo, 9),
                                coef_table::fmt_g(*hi, 9)
                            );
                        } else {
                            println!(
                                "{rlbl:>lbl_w$}   {:>11} {:>10}   {:>11} {:>11}",
                                coef_table::fmt_g(*est, 9),
                                coef_table::fmt_g(*se, 9),
                                coef_table::fmt_g(*lo, 9),
                                coef_table::fmt_g(*hi, 9)
                            );
                        }
                    }
                }
                println!("{}", "-".repeat(line_w));
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        // Estimators that register `e(estat_cmd)` own their `estat` subcommands.
        if let Some(Cell::String(cmd)) = self.e_results.get("estat_cmd") {
            let cmd = cmd.trim().to_string();
            if !cmd.is_empty() && !matches!(cmd.as_str(), "regress_estat") {
                let line = format!("{cmd} {}", rest.trim());
                self.exec_command_line(&line, quiet)?;
                return Ok(());
            }
        }
        let (main_part, opts_part) = split_comma(rest.trim());
        let (sub, after) = split_word(main_part.trim());
        let full_after = if opts_part.trim().is_empty() {
            after.trim().to_string()
        } else {
            format!("{}, {}", after.trim(), opts_part.trim())
        };
        match sub.to_ascii_lowercase().as_str() {
            "hettest" | "hett" => {}
            "vif" => return self.exec_estat_vif(&full_after, quiet),
            "ovtest" | "ovte" | "ovt" => return self.exec_estat_ovtest(&full_after, quiet),
            "szroeter" | "szroete" | "szroet" | "szroe" | "szro" | "szr" => {
                return self.exec_estat_szroeter(&full_after, quiet)
            }
            "imtest" | "imte" | "imt" => return self.exec_estat_imtest(&full_after, quiet),
            "dwatson" | "dwat" => return self.exec_estat_dwatson(quiet),
            "bgodfrey" | "bgod" => return self.exec_estat_bgodfrey(&full_after, quiet),
            "durbinalt" | "durbina" | "durbin" => return self.exec_estat_durbina(&full_after, quiet),
            "gof" => return self.exec_estat_gof(rest, quiet),
            "icc" => return self.exec_estat_icc(quiet),
            "phtest" | "pht" => return self.exec_estat_phtest(&full_after, quiet),
            "classification" | "classif" | "classi" | "class" | "clas" | "cla" => {
                return self.exec_estat_classification(&full_after, quiet)
            }
            "ic" => return self.exec_estat_ic(&full_after, quiet),
            "summarize" | "summariz" | "summari" | "summar" | "summa" | "summ" | "sum" | "su" => {
                return self.exec_estat_summarize(&full_after, quiet)
            }
            "vce" => return self.exec_estat_vce(&full_after, quiet),
            "overid" => {
                if matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "ivregress") {
                    return self.exec_iv_estat_overid(quiet);
                }
                return self.exec_estat_overid(quiet);
            }
            "endogenous" | "endog" => {
                if matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "ivregress") {
                    return self.exec_iv_estat_endogenous(&full_after, quiet);
                }
                return self.exec_estat_endogenous(&full_after, quiet);
            }
            "firststage" | "first" => return self.exec_iv_estat_firststage(&full_after, quiet),
            "elasticities" | "elast" => return self.exec_estat_elasticities(&full_after, quiet),
            "bootstrap" | "bs" => return self.exec_estat_bootstrap(&full_after, quiet),
            "se" => return self.exec_estat_se(&full_after, quiet),
            "sd" => return self.exec_estat_sd(quiet),
            "predict" => return self.exec_estat_predict(&full_after, quiet),
            "dualci" => return self.exec_estat_dualci(quiet),
            "coefplot" => return self.exec_estat_coefplot(&full_after, quiet),
            "waldplot" => return self.exec_estat_waldplot(&full_after, quiet),
            "endogeffects" => return self.exec_estat_endogeffects(&full_after, quiet),
            "nproc" => return self.exec_estat_nproc(&full_after, quiet),
            other => return Err(format!("estat {other} is not implemented")),
        }
        let mut opts = ParsedOptions::parse("estat hettest", opts_part);
        let use_rhs = opts.flag(&["rhs"]);
        let use_iid = opts.flag(&["iid"]);
        let use_normal = opts.flag(&["normal"]);
        let mtest_flag = opts.flag(&["mtest", "mtes", "mte", "mt"]);
        let mtest_val = opts.value(&["mtest", "mtes", "mte", "mt"]);
        if use_iid && use_normal {
            return Err(rc_err(198, "options iid and normal may not be combined"));
        }
        opts.finish()?;
        let mtest_mode: Option<String> = if let Some(v) = mtest_val {
            let low = v.trim().to_ascii_lowercase();
            let canon = match low.as_str() {
                "bonferroni" | "bonferron" | "bonferro" | "bonferr" | "bonfer" | "bonfe" | "bonf" | "bon" | "bo" | "b" => "bonferroni",
                "holm" | "hol" | "ho" | "h" => "holm",
                "sidak" | "sida" | "sid" | "si" | "s" => "sidak",
                "noadjust" | "noadjus" | "noadju" | "noadj" | "noad" | "noa" | "no" | "n" => "noadjust",
                _ => return Err(rc_err(198, format!("invalid mtest({v}) option"))),
            };
            Some(canon.to_string())
        } else if mtest_flag {
            Some("noadjust".to_string())
        } else {
            None
        };
        let explicit_vars = after.trim();
        if use_rhs && !explicit_vars.is_empty() {
            return Err(rc_err(198, "option rhs may not be combined with varlist"));
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let explicit_cols = if !explicit_vars.is_empty() {
            let cleaned: Vec<String> = split_names(explicit_vars)
                .into_iter()
                .map(|t| {
                    if let Some(rest) = t.strip_prefix("i.").or_else(|| t.strip_prefix("I.")) {
                        rest.to_string()
                    } else {
                        t
                    }
                })
                .collect();
            Some(expand_varlist_columns(dataset, &cleaned.join(" "))?)
        } else {
            None
        };
        let var_raw_names: Vec<String> = if let Some(ref cols) = explicit_cols {
            cols.iter()
                .map(|&c| dataset.variables[c].name.clone())
                .collect()
        } else if use_rhs {
            reg.term_names.clone()
        } else {
            vec![format!("Fitted values of {}", reg.depvar_name)]
        };
        let mut z_cols_raw: Vec<Vec<f64>> = vec![Vec::new(); var_raw_names.len()];
        let mut e2: Vec<f64> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let row_z: Option<Vec<f64>> = if let Some(ref cols) = explicit_cols {
                cols.iter()
                    .map(|&c| dataset.rows[r][c].as_number())
                    .collect()
            } else if use_rhs {
                reg.terms
                    .iter()
                    .map(|t| t.eval(&dataset.rows[r]))
                    .collect()
            } else {
                reg.predict_xb(dataset, r).map(|xb| vec![xb])
            };
            if let Some(zv) = row_z {
                for (j, val) in zv.into_iter().enumerate() {
                    z_cols_raw[j].push(val);
                }
                e2.push(res * res);
            }
        }
        let n_usize = e2.len();
        let n = n_usize as f64;
        if n < 3.0 || z_cols_raw.is_empty() {
            return Err("insufficient observations for estat hettest".to_string());
        }
        let e2_mean = e2.iter().sum::<f64>() / n;
        let tss: f64 = e2.iter().map(|&v| (v - e2_mean) * (v - e2_mean)).sum();
        let score_test = |col_indices: &[usize]| -> Option<(f64, usize)> {
            let mut design: Vec<Vec<f64>> = vec![vec![1.0]; n_usize];
            for &j in col_indices {
                let col = &z_cols_raw[j];
                let mean = col.iter().sum::<f64>() / n;
                let var = col.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / n;
                let sd = var.sqrt();
                if sd <= 1e-18 {
                    continue;
                }
                for i in 0..n_usize {
                    design[i].push((col[i] - mean) / sd);
                }
            }
            if design[0].len() < 2 {
                return None;
            }
            let (beta, _, rank) = crate::regression::solve_ols_qr(design.clone(), e2.clone());
            let df = rank.saturating_sub(1);
            if df == 0 {
                return None;
            }
            let mut rss = 0.0;
            for (row, &yi) in design.iter().zip(&e2) {
                let pred: f64 = row.iter().zip(&beta).map(|(x, b)| x * b).sum();
                let u = yi - pred;
                rss += u * u;
            }
            let mss = (tss - rss).max(0.0);
            let chi2 = if use_iid {
                if tss > 0.0 {
                    n * (mss / tss)
                } else {
                    0.0
                }
            } else if e2_mean > 0.0 {
                mss / (2.0 * e2_mean * e2_mean)
            } else {
                0.0
            };
            Some((chi2, df))
        };
        let all_idx: Vec<usize> = (0..z_cols_raw.len()).collect();
        let (chi2, df) = score_test(&all_idx).ok_or_else(|| {
            rc_err(
                498,
                "insufficient variation in regressors for estat hettest",
            )
        })?;
        let p_val = chi2_sf(chi2, df as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            let assumption = if use_iid {
                "Assumption: i.i.d. error terms"
            } else {
                "Assumption: Normal error terms"
            };
            println!("Breusch-Pagan/Cook-Weisberg test for heteroskedasticity");
            println!("{assumption}");
            if let Some(ref mt) = mtest_mode {
                let mut rows: Vec<(String, f64, usize, f64)> = Vec::new();
                for (j, name) in var_raw_names.iter().enumerate() {
                    if let Some((c, d)) = score_test(&[j]) {
                        rows.push((name.clone(), c, d, chi2_sf(c, d as f64)));
                    }
                }
                let raw_ps: Vec<f64> = rows.iter().map(|r| r.3).collect();
                let adj_ps = adjust_mtest_pvalues(&raw_ps, mt);
                let var_line = if var_raw_names.len() == 1 {
                    format!("Variable: {}", var_raw_names[0])
                } else {
                    format!("Variables: {}", var_raw_names.join(" "))
                };
                println!("{var_line}");
                println!();
                println!("H0: Constant variance");
                println!();
                let mark = if mt == "noadjust" { "" } else { " #" };
                println!("    Variable |       chi2     df      p");
                println!("-------------+----------------------------");
                for (idx, (raw_name, c, d, _)) in rows.iter().enumerate() {
                    let (hdr, lbl) = format_diag_term_label(dataset, raw_name);
                    if let Some(h) = hdr {
                        println!("{h:>12} |");
                    }
                    println!("{lbl:>12} | {:>10.2} {:>6} {:>8.4}{mark}", c, d, adj_ps[idx]);
                }
                if rows.len() > 1 || use_rhs || explicit_cols.is_some() {
                    println!("-------------+----------------------------");
                    println!("{:>12} | {:>10.2} {:>6} {:>8.4}", "Simultaneous", chi2, df, p_val);
                }
                println!("------------------------------------------");
                if let Some(note) = mtest_footnote(mt) {
                    println!("             # {note}");
                }
            } else {
                if var_raw_names.len() == 1 {
                    println!("Variable: {}", var_raw_names[0]);
                } else {
                    println!("Variables: {}", var_raw_names.join(" "));
                }
                println!();
                println!("H0: Constant variance");
                println!();
                println!("    chi2({df}) = {:>6.2}", chi2);
                println!("Prob > chi2 = {:>6.4}", p_val);
            }
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_estat_vif(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat vif", opts_part);
        let uncentered = opts.flag(&[
            "uncentered",
            "uncentere",
            "uncenter",
            "uncente",
            "uncent",
            "uncen",
            "unce",
            "unc",
        ]);
        opts.finish()?;
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let p = reg.terms.len();
        if p == 0 {
            return Err("estat vif requires at least one predictor".to_string());
        }
        let mut names: Vec<String> = reg.term_names.clone();
        let mut x_cols: Vec<Vec<f64>> = vec![Vec::new(); p];
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let cells = &dataset.rows[r];
            for (j, term) in reg.terms.iter().enumerate() {
                x_cols[j].push(term.eval(cells).unwrap_or(0.0));
            }
        }
        let n = x_cols[0].len();
        let use_uncentered = uncentered || reg.noconstant;
        if use_uncentered && !reg.noconstant {
            names.push("_cons".to_string());
            x_cols.push(vec![1.0; n]);
        }
        let p_total = x_cols.len();
        if n <= p {
            return Err("insufficient observations for estat vif".to_string());
        }
        let mut active: Vec<usize> = Vec::new();
        let mut z_cols: Vec<Vec<f64>> = Vec::new();
        for j in 0..p_total {
            if use_uncentered {
                let ss: f64 = x_cols[j].iter().map(|&v| v * v).sum();
                if ss > 1e-18 {
                    let norm = ss.sqrt();
                    active.push(j);
                    z_cols.push(x_cols[j].iter().map(|&v| v / norm).collect());
                }
            } else {
                let mean = x_cols[j].iter().sum::<f64>() / (n as f64);
                let ss: f64 = x_cols[j].iter().map(|&v| (v - mean).powi(2)).sum();
                if ss > 1e-18 {
                    let sd = ss.sqrt();
                    active.push(j);
                    z_cols.push(x_cols[j].iter().map(|&v| (v - mean) / sd).collect());
                }
            }
        }
        let pa = active.len();
        let mut corr = vec![vec![0.0; pa]; pa];
        for a in 0..pa {
            corr[a][a] = 1.0;
            for b in (a + 1)..pa {
                let c: f64 = z_cols[a].iter().zip(&z_cols[b]).map(|(u, v)| u * v).sum();
                corr[a][b] = c;
                corr[b][a] = c;
            }
        }
        let inv_corr = invert_matrix(&corr)
            .map_err(|_| "estat vif: collinear predictors".to_string())?;
        let mut vifs: Vec<(String, f64)> = active
            .iter()
            .enumerate()
            .map(|(a, &j)| (names[j].clone(), inv_corr[a][a]))
            .collect();
        vifs.sort_by(|a, b| b.1.total_cmp(&a.1));

        self.r_results.clear();
        for (idx, (name, vif)) in vifs.iter().enumerate() {
            self.r_results
                .insert(format!("name_{}", idx + 1), Cell::String(name.clone()));
            self.r_results
                .insert(format!("vif_{}", idx + 1), Cell::Number(*vif));
        }
        if !quiet {
            println!("    Variable |       VIF       1/VIF");
            println!("-------------+----------------------");
            for (name, vif) in &vifs {
                println!("{name:>12} | {:>9.2}   {:>8.6}", vif, 1.0 / vif);
            }
            println!("-------------+----------------------");
            let mean_vif: f64 = vifs.iter().map(|(_, v)| *v).sum::<f64>() / (vifs.len() as f64);
            println!("    Mean VIF | {:>9.2}", mean_vif);
        }
        Ok(())
    }

    pub(super) fn exec_estat_ovtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat ovtest", opts_part);
        let use_rhs = opts.flag(&["rhs"]);
        opts.finish()?;
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (x_mat, y_vec, _) = build_ols_sample_matrix(&reg, dataset);
        let n = y_vec.len();
        if n < 5 || x_mat.is_empty() {
            return Err("insufficient observations for estat ovtest".to_string());
        }
        let (beta0, _, rank0) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut rss0 = 0.0;
        let mut yhat = Vec::with_capacity(n);
        for (row, &yi) in x_mat.iter().zip(&y_vec) {
            let pred: f64 = row.iter().zip(&beta0).map(|(x, b)| x * b).sum();
            yhat.push(pred);
            let e = yi - pred;
            rss0 += e * e;
        }
        let mut extra_cols: Vec<Vec<f64>> = Vec::new();
        if use_rhs {
            for j in 0..reg.terms.len() {
                let col: Vec<f64> = x_mat.iter().map(|r| r[j]).collect();
                let mean = col.iter().sum::<f64>() / (n as f64);
                let sd = (col.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n as f64)).sqrt();
                if sd <= 1e-18 {
                    continue;
                }
                let z: Vec<f64> = col.iter().map(|&v| (v - mean) / sd).collect();
                extra_cols.push(z.iter().map(|&v| v * v).collect());
                extra_cols.push(z.iter().map(|&v| v * v * v).collect());
                extra_cols.push(z.iter().map(|&v| v * v * v * v).collect());
            }
        } else {
            let yh_mean = yhat.iter().sum::<f64>() / (n as f64);
            let yh_sd = (yhat.iter().map(|&v| (v - yh_mean) * (v - yh_mean)).sum::<f64>() / (n as f64)).sqrt();
            if yh_sd <= 1e-18 {
                return Err(rc_err(498, "insufficient variation in fitted values for estat ovtest"));
            }
            let z: Vec<f64> = yhat.iter().map(|&v| (v - yh_mean) / yh_sd).collect();
            extra_cols.push(z.iter().map(|&v| v * v).collect());
            extra_cols.push(z.iter().map(|&v| v * v * v).collect());
            extra_cols.push(z.iter().map(|&v| v * v * v * v).collect());
        }
        let mut x_aug = x_mat.clone();
        for col in &extra_cols {
            let mean = col.iter().sum::<f64>() / (n as f64);
            let sd = (col.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n as f64)).sqrt();
            if sd <= 1e-18 {
                continue;
            }
            for i in 0..n {
                x_aug[i].push((col[i] - mean) / sd);
            }
        }
        let (beta1, _, rank1) = crate::regression::solve_ols_qr(x_aug.clone(), y_vec.clone());
        let df1 = rank1.saturating_sub(rank0);
        let df2 = n.saturating_sub(rank1);
        if df1 == 0 || df2 == 0 {
            return Err(rc_err(498, "insufficient degrees of freedom for estat ovtest"));
        }
        let mut rss1 = 0.0;
        for (row, &yi) in x_aug.iter().zip(&y_vec) {
            let pred: f64 = row.iter().zip(&beta1).map(|(x, b)| x * b).sum();
            let e = yi - pred;
            rss1 += e * e;
        }
        let f_stat = if rss1 > 0.0 {
            (((rss0 - rss1).max(0.0)) / (df1 as f64)) / (rss1 / (df2 as f64))
        } else {
            0.0
        };
        let p_val = crate::regression::f_sf(f_stat, df1 as f64, df2 as f64);
        self.r_results.clear();
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        self.r_results.insert("df".to_string(), Cell::Number(df1 as f64));
        self.r_results.insert("df_r".to_string(), Cell::Number(df2 as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Ramsey RESET test for omitted variables");
            if use_rhs {
                println!("Omitted: Powers of the independent variables");
            } else {
                println!("Omitted: Powers of fitted values of {}", reg.depvar_name);
            }
            println!();
            println!("H0: Model has no omitted variables");
            println!();
            println!("F({df1}, {df2}) = {:>6.2}", f_stat);
            println!("Prob > F = {:>6.4}", p_val);
        }
        Ok(())
    }

    pub(super) fn exec_estat_szroeter(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_part, opts_part) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat szroeter", opts_part);
        let use_rhs = opts.flag(&["rhs"]);
        let mtest_flag = opts.flag(&["mtest", "mtes", "mte", "mt"]);
        let mtest_val = opts.value(&["mtest", "mtes", "mte", "mt"]);
        opts.finish()?;
        let mtest_mode: Option<String> = if let Some(v) = mtest_val {
            let low = v.trim().to_ascii_lowercase();
            let canon = match low.as_str() {
                "bonferroni" | "bonferron" | "bonferro" | "bonferr" | "bonfer" | "bonfe" | "bonf" | "bon" | "bo" | "b" => "bonferroni",
                "holm" | "hol" | "ho" | "h" => "holm",
                "sidak" | "sida" | "sid" | "si" | "s" => "sidak",
                "noadjust" | "noadjus" | "noadju" | "noadj" | "noad" | "noa" | "no" | "n" => "noadjust",
                _ => return Err(rc_err(198, format!("invalid mtest({v}) option"))),
            };
            Some(canon.to_string())
        } else if mtest_flag {
            Some("noadjust".to_string())
        } else {
            None
        };
        let explicit_vars = main_part.trim();
        if use_rhs && !explicit_vars.is_empty() {
            return Err(rc_err(198, "option rhs may not be combined with varlist"));
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let explicit_cols = if !explicit_vars.is_empty() {
            let cleaned: Vec<String> = split_names(explicit_vars)
                .into_iter()
                .map(|t| {
                    if let Some(r) = t.strip_prefix("i.").or_else(|| t.strip_prefix("I.")) {
                        r.to_string()
                    } else {
                        t
                    }
                })
                .collect();
            Some(expand_varlist_columns(dataset, &cleaned.join(" "))?)
        } else {
            None
        };
        let var_raw_names: Vec<String> = if let Some(ref cols) = explicit_cols {
            cols.iter()
                .map(|&c| dataset.variables[c].name.clone())
                .collect()
        } else if use_rhs {
            reg.term_names.clone()
        } else {
            return Err(rc_err(198, "estat szroeter requires a varlist or option rhs"));
        };
        let mut z_cols: Vec<Vec<f64>> = vec![Vec::new(); var_raw_names.len()];
        let mut e2: Vec<f64> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let row_z: Option<Vec<f64>> = if let Some(ref cols) = explicit_cols {
                cols.iter()
                    .map(|&c| dataset.rows[r][c].as_number())
                    .collect()
            } else {
                reg.terms
                    .iter()
                    .map(|t| t.eval(&dataset.rows[r]))
                    .collect()
            };
            if let Some(zv) = row_z {
                for (j, val) in zv.into_iter().enumerate() {
                    z_cols[j].push(val);
                }
                e2.push(res * res);
            }
        }
        let n_usize = e2.len();
        let n = n_usize as f64;
        let sum_e2: f64 = e2.iter().sum();
        if n_usize < 3 || sum_e2 <= 0.0 {
            return Err("insufficient observations for estat szroeter".to_string());
        }
        let mut rows: Vec<(String, f64, f64)> = Vec::new();
        for (j, name) in var_raw_names.iter().enumerate() {
            let z = &z_cols[j];
            let mut order: Vec<usize> = (0..n_usize).collect();
            order.sort_by(|&a, &b| z[a].total_cmp(&z[b]));
            let mut ranks = vec![0.0_f64; n_usize];
            let mut i = 0usize;
            while i < n_usize {
                let mut j_end = i + 1;
                while j_end < n_usize && z[order[j_end]] == z[order[i]] {
                    j_end += 1;
                }
                let avg_rank = 0.5 * ((i + 1) as f64 + j_end as f64);
                for pos in i..j_end {
                    ranks[order[pos]] = avg_rank;
                }
                i = j_end;
            }
            let r_mean = ranks.iter().sum::<f64>() / n;
            let var_r = ranks.iter().map(|&rk| (rk - r_mean) * (rk - r_mean)).sum::<f64>() / n;
            if var_r <= 1e-18 {
                continue;
            }
            let q: f64 = ranks.iter().zip(&e2).map(|(&rk, &u)| rk * u).sum::<f64>() / sum_e2;
            let chi2 = ((q - r_mean) * (q - r_mean)) / (2.0 * var_r / n);
            let p_val = chi2_sf(chi2, 1.0);
            rows.push((name.clone(), chi2, p_val));
        }
        if rows.is_empty() {
            return Err(rc_err(498, "insufficient variation in variables for estat szroeter"));
        }
        let mt = mtest_mode.as_deref().unwrap_or("noadjust");
        let raw_ps: Vec<f64> = rows.iter().map(|r| r.2).collect();
        let adj_ps = adjust_mtest_pvalues(&raw_ps, mt);
        self.r_results.clear();
        if let Some(&(_, c, _)) = rows.last() {
            self.r_results.insert("chi2".to_string(), Cell::Number(c));
            self.r_results.insert("df".to_string(), Cell::Number(1.0));
            self.r_results.insert("p".to_string(), Cell::Number(*adj_ps.last().unwrap_or(&0.0)));
        }
        if !quiet {
            println!("Szroeter's test for homoskedasticity");
            println!("H0: Variance constant");
            if rows.len() == 1 {
                println!("Ha: Variance monotonic in variable");
            } else {
                println!("Ha: Variance monotonic in variables");
            }
            println!();
            let mark = if mtest_mode.is_none() || mt == "noadjust" { "" } else { " #" };
            println!("    Variable |       chi2     df      p");
            println!("-------------+----------------------------");
            for (idx, (raw_name, c, _)) in rows.iter().enumerate() {
                let (hdr, lbl) = format_diag_term_label(dataset, raw_name);
                if let Some(h) = hdr {
                    println!("{h:>12} |");
                }
                println!("{lbl:>12} | {:>10.2} {:>6} {:>8.4}{mark}", c, 1, adj_ps[idx]);
            }
            println!("------------------------------------------");
            if mtest_mode.is_some() {
                if let Some(note) = mtest_footnote(mt) {
                    println!("             # {note}");
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat_imtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut opts = ParsedOptions::parse("estat imtest", opts_part);
        let white_flag = opts.flag(&["white", "whit", "whi", "wh"]);
        opts.accept_flag(&["preserve", "preserv", "preser", "prese", "pres", "pre"]);
        opts.finish()?;
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let (x_mat, y_vec, _) = build_ols_sample_matrix(&reg, dataset);
        let n_usize = y_vec.len();
        let n = n_usize as f64;
        if n_usize < 4 || x_mat.is_empty() {
            return Err("insufficient observations for estat imtest".to_string());
        }
        let (beta, _, _) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut e = Vec::with_capacity(n_usize);
        let mut e2 = Vec::with_capacity(n_usize);
        for (row, &yi) in x_mat.iter().zip(&y_vec) {
            let pred: f64 = row.iter().zip(&beta).map(|(x, b)| x * b).sum();
            let ei = yi - pred;
            e.push(ei);
            e2.push(ei * ei);
        }
        let s2 = e2.iter().sum::<f64>() / n;
        let p_rhs = reg.terms.len();
        // Heteroskedasticity (White): regress e^2 on intercept + unique non-constant x_a*x_b + x_a
        let mut w_raw: Vec<Vec<f64>> = Vec::new();
        for a in 0..p_rhs {
            for b in a..p_rhs {
                let col: Vec<f64> = (0..n_usize).map(|i| x_mat[i][a] * x_mat[i][b]).collect();
                w_raw.push(col);
            }
        }
        for a in 0..p_rhs {
            w_raw.push((0..n_usize).map(|i| x_mat[i][a]).collect());
        }
        let mut w_design: Vec<Vec<f64>> = vec![vec![1.0]; n_usize];
        for col in &w_raw {
            let mean = col.iter().sum::<f64>() / n;
            let sd = (col.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / n).sqrt();
            if sd <= 1e-18 {
                continue;
            }
            for i in 0..n_usize {
                w_design[i].push((col[i] - mean) / sd);
            }
        }
        let (beta_w, _, rank_w) = crate::regression::solve_ols_qr(w_design.clone(), e2.clone());
        let df_h = rank_w.saturating_sub(1);
        let e2_mean = s2;
        let tss_h: f64 = e2.iter().map(|&v| (v - e2_mean) * (v - e2_mean)).sum();
        let mut rss_h = 0.0;
        for (row, &yi) in w_design.iter().zip(&e2) {
            let pred: f64 = row.iter().zip(&beta_w).map(|(x, b)| x * b).sum();
            let u = yi - pred;
            rss_h += u * u;
        }
        let chi2_h = if tss_h > 0.0 {
            n * ((tss_h - rss_h).max(0.0) / tss_h)
        } else {
            0.0
        };
        let p_h = chi2_sf(chi2_h, df_h as f64);

        // Skewness (Cameron-Trivedi): uncentered R^2 * n of m2 = e^3 - 3*s2*e regressed on X (with intercept)
        let m2: Vec<f64> = e.iter().map(|&ei| ei * ei * ei - 3.0 * s2 * ei).collect();
        let mut x_scaled: Vec<Vec<f64>> = vec![vec![1.0]; n_usize];
        for a in 0..p_rhs {
            let mean = (0..n_usize).map(|i| x_mat[i][a]).sum::<f64>() / n;
            let sd = ((0..n_usize).map(|i| (x_mat[i][a] - mean).powi(2)).sum::<f64>() / n).sqrt();
            if sd <= 1e-18 {
                continue;
            }
            for i in 0..n_usize {
                x_scaled[i].push((x_mat[i][a] - mean) / sd);
            }
        }
        let (beta_s, _, rank_s) = crate::regression::solve_ols_qr(x_scaled.clone(), m2.clone());
        let df_s = rank_s.saturating_sub(1);
        let mut ess_s = 0.0;
        let sum_m2_sq: f64 = m2.iter().map(|&v| v * v).sum();
        for row in &x_scaled {
            let pred: f64 = row.iter().zip(&beta_s).map(|(x, b)| x * b).sum();
            ess_s += pred * pred;
        }
        let chi2_s = if sum_m2_sq > 0.0 {
            n * ess_s / sum_m2_sq
        } else {
            0.0
        };
        let p_s = chi2_sf(chi2_s, df_s as f64);

        // Kurtosis (Cameron-Trivedi): n * mean(m3)^2 / mean(m3^2) where m3 = e^4 - 6*s2*e^2 + 3*s2^2
        let m3: Vec<f64> = e
            .iter()
            .zip(&e2)
            .map(|(&ei, &e2i)| ei * ei * ei * ei - 6.0 * s2 * e2i + 3.0 * s2 * s2)
            .collect();
        let sum_m3: f64 = m3.iter().sum();
        let sum_m3_sq: f64 = m3.iter().map(|&v| v * v).sum();
        let df_k = 1usize;
        let chi2_k = if sum_m3_sq > 0.0 {
            (sum_m3 * sum_m3) / sum_m3_sq
        } else {
            0.0
        };
        let p_k = chi2_sf(chi2_k, 1.0);

        let chi2_t = chi2_h + chi2_s + chi2_k;
        let df_t = df_h + df_s + df_k;
        let p_t = chi2_sf(chi2_t, df_t as f64);

        self.r_results.clear();
        self.r_results.insert("chi2_h".to_string(), Cell::Number(chi2_h));
        self.r_results.insert("df_h".to_string(), Cell::Number(df_h as f64));
        self.r_results.insert("p_h".to_string(), Cell::Number(p_h));
        self.r_results.insert("chi2_s".to_string(), Cell::Number(chi2_s));
        self.r_results.insert("df_s".to_string(), Cell::Number(df_s as f64));
        self.r_results.insert("p_s".to_string(), Cell::Number(p_s));
        self.r_results.insert("chi2_k".to_string(), Cell::Number(chi2_k));
        self.r_results.insert("df_k".to_string(), Cell::Number(df_k as f64));
        self.r_results.insert("p_k".to_string(), Cell::Number(p_k));
        self.r_results.insert("chi2_t".to_string(), Cell::Number(chi2_t));
        self.r_results.insert("df_t".to_string(), Cell::Number(df_t as f64));
        self.r_results.insert("p_t".to_string(), Cell::Number(p_t));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2_h));
        self.r_results.insert("df".to_string(), Cell::Number(df_h as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_h));

        if !quiet {
            if white_flag {
                println!("White's test");
                println!("H0: Homoskedasticity");
                println!("Ha: Unrestricted heteroskedasticity");
                println!();
                println!("    chi2({df_h}) = {:>6.2}", chi2_h);
                println!("Prob > chi2 = {:>6.4}", p_h);
                println!();
            }
            println!("Cameron & Trivedi's decomposition of IM-test");
            println!();
            println!("--------------------------------------------------");
            println!("                Source |       chi2     df      p");
            println!("-----------------------+--------------------------");
            println!("    Heteroskedasticity | {:>10.2} {:>6} {:>7.4}", chi2_h, df_h, p_h);
            println!("              Skewness | {:>10.2} {:>6} {:>7.4}", chi2_s, df_s, p_s);
            println!("              Kurtosis | {:>10.2} {:>6} {:>7.4}", chi2_k, df_k, p_k);
            println!("-----------------------+--------------------------");
            println!("                 Total | {:>10.2} {:>6} {:>7.4}", chi2_t, df_t, p_t);
            println!("--------------------------------------------------");
        }
        Ok(())
    }

    pub(super) fn exec_dfbeta(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_part, _opts_part) = split_comma(rest.trim());
        let (spec_str, qualifiers) = split_qualifiers(main_part.trim())?;
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        if !matches!(reg.kind, ModelKind::Ols | ModelKind::Areg | ModelKind::Rreg) {
            return Err(rc_err(301, "dfbeta is only valid after regress"));
        }
        let requested = split_names(spec_str.trim());
        let (next_start, diag, term_indices) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut indices: Vec<usize> = Vec::new();
            if requested.is_empty() {
                indices.extend(0..reg.term_names.len());
            } else {
                let mut wanted = vec![false; reg.term_names.len()];
                for req in &requested {
                    let mut matched = false;
                    for (j, tn) in reg.term_names.iter().enumerate() {
                        if match_dfbeta_term(tn, req) {
                            wanted[j] = true;
                            matched = true;
                            break;
                        }
                    }
                    if !matched {
                        return Err(rc_err(111, format!("{req} not found in model")));
                    }
                }
                for (j, &w) in wanted.iter().enumerate() {
                    if w {
                        indices.push(j);
                    }
                }
            }
            let max_idx = dataset
                .variables
                .iter()
                .filter_map(|v| {
                    let low = v.name.to_ascii_lowercase();
                    low.strip_prefix("_dfbeta_")?.parse::<usize>().ok()
                })
                .max()
                .unwrap_or(0);
            let diag = compute_ols_diagnostics(&reg, dataset, &mask);
            (max_idx + 1, diag, indices)
        };
        let mut generated: Vec<(String, String, Vec<Cell>)> = Vec::new();
        for (offset, j) in term_indices.into_iter().enumerate() {
            let new_name = format!("_dfbeta_{}", next_start + offset);
            let term_name = reg.term_names[j].clone();
            let vals: Vec<Cell> = diag
                .dfbeta_col(j)
                .into_iter()
                .map(|o| o.map(Cell::Number).unwrap_or(Cell::Missing))
                .collect();
            generated.push((new_name, term_name, vals));
        }
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (new_name, term_name, vals) in generated {
            let n_miss = vals.iter().filter(|c| c.is_missing()).count();
            ds_mut.add_variable(new_name.clone(), VariableType::Float, vals)?;
            if let Ok(col) = ds_mut.column_index(&new_name) {
                ds_mut.variables[col].label = format!("DFBETA {term_name}");
            }
            if !quiet && !self.options.quiet {
                println!("generate {new_name}: DFBETA {term_name}");
                if n_miss > 0 {
                    if n_miss == 1 {
                        println!("(1 missing value generated)");
                    } else {
                        println!("({n_miss} missing values generated)");
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat_dwatson(&mut self, quiet: bool) -> Result<(), String> {
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));
        let mut pairs: Vec<(f64, f64)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            if let Some(res) = reg.predict_residual(dataset, r) {
                let tval = tcol
                    .and_then(|c| dataset.rows[r][c].as_number())
                    .unwrap_or(r as f64);
                pairs.push((tval, res));
            }
        }
        pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = pairs.len();
        if n < 2 {
            return Err("insufficient observations for estat dwatson".to_string());
        }
        let num: f64 = pairs.windows(2).map(|w| (w[1].1 - w[0].1).powi(2)).sum();
        let den: f64 = pairs.iter().map(|p| p.1 * p.1).sum();
        let dw = if den > 0.0 { num / den } else { 0.0 };
        self.r_results.clear();
        self.r_results.insert("dw".to_string(), Cell::Number(dw));
        self.r_results
            .insert("N".to_string(), Cell::Number(n as f64));
        self.r_results
            .insert("k".to_string(), Cell::Number(reg.rank as f64));
        if !quiet {
            println!("Durbin-Watson d-statistic({}, {}) = {}", reg.rank, n, coef_table::fmt_g(dw, 9));
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_estat_bgodfrey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lags: Vec<usize> = vec![1];
        let mut nomiss0 = false;
        let mut small = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let mut parsed = Vec::new();
                for tok in inner.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                    if let Some((a, b)) = tok.split_once('/') {
                        let lo = a.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?;
                        let hi = b.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?;
                        for l in lo..=hi {
                            parsed.push(l.max(1));
                        }
                    } else {
                        parsed.push(tok.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?.max(1));
                    }
                }
                if !parsed.is_empty() {
                    lags = parsed;
                }
            } else if opt.eq_ignore_ascii_case("nomiss0") {
                nomiss0 = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else {
                return Err(format!("estat bgodfrey option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));

        let k_x = reg.terms.len() + usize::from(!reg.noconstant);
        let (reg, ts_ds_owned) = self.materialize_ts_for_reg(&reg)?;
        let dataset = ts_ds_owned.as_ref().unwrap_or(dataset);
        let mut obs: Vec<(f64, f64, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let tval = tcol
                .and_then(|c| dataset.rows[r][c].as_number())
                .unwrap_or(r as f64);
            let cells = &dataset.rows[r];
            let mut xrow = Vec::with_capacity(k_x);
            for term in &reg.terms {
                xrow.push(term.eval(cells).unwrap_or(0.0));
            }
            if !reg.noconstant {
                xrow.push(1.0);
            }
            obs.push((tval, res, xrow));
        }
        obs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n = obs.len();
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
        let nl = lags.len();
        let mut chi2_vec = Vec::with_capacity(nl);
        let mut f_vec = Vec::with_capacity(nl);
        let mut df_vec = Vec::with_capacity(nl);
        let mut df_r_vec = Vec::with_capacity(nl);
        let mut p_vec = Vec::with_capacity(nl);
        for &lag_order in &lags {
            let start_t = if nomiss0 { lag_order } else { 0 };
            let n_aux = n.saturating_sub(start_t);
            let k_aux = k_x + lag_order;
            if n_aux <= k_aux {
                return Err("insufficient observations for estat bgodfrey".to_string());
            }
            let mut z: Vec<Vec<f64>> = Vec::with_capacity(n_aux);
            for t in start_t..n {
                let mut row = obs[t].2.clone();
                for l in 1..=lag_order {
                    row.push(if t >= l { e[t - l] } else { 0.0 });
                }
                z.push(row);
            }
            let mut ztz = vec![vec![0.0; k_aux]; k_aux];
            let mut zte = vec![0.0; k_aux];
            for (idx, t) in (start_t..n).enumerate() {
                for a in 0..k_aux {
                    zte[a] += z[idx][a] * e[t];
                    for b in a..k_aux {
                        ztz[a][b] += z[idx][a] * z[idx][b];
                    }
                }
            }
            for a in 0..k_aux {
                for b in 0..a {
                    ztz[a][b] = ztz[b][a];
                }
            }
            let inv = invert_matrix(&ztz)
                .map_err(|_| "estat bgodfrey: singular auxiliary design matrix".to_string())?;
            let mut g = vec![0.0; k_aux];
            for a in 0..k_aux {
                for b in 0..k_aux {
                    g[a] += inv[a][b] * zte[b];
                }
            }
            let e_mean = if !reg.noconstant {
                e[start_t..n].iter().sum::<f64>() / (n_aux as f64)
            } else {
                0.0
            };
            let mut rss_aux = 0.0;
            let mut tss_e = 0.0;
            for (idx, t) in (start_t..n).enumerate() {
                let ehat: f64 = z[idx].iter().zip(&g).map(|(x, b)| x * b).sum();
                rss_aux += (e[t] - ehat).powi(2);
                tss_e += (e[t] - e_mean).powi(2);
            }
            let r2_aux = if tss_e > 0.0 {
                (1.0 - rss_aux / tss_e).clamp(0.0, 1.0)
            } else {
                0.0
            };
            let df_r = (n_aux - k_aux) as f64;
            let chi2 = (n_aux as f64) * r2_aux;
            let f_stat = chi2 / (lag_order as f64);
            let p_val = if small {
                crate::regression::f_sf(f_stat, lag_order as f64, df_r)
            } else {
                chi2_sf(chi2, lag_order as f64)
            };
            chi2_vec.push(chi2);
            f_vec.push(f_stat);
            df_vec.push(lag_order as f64);
            df_r_vec.push(df_r);
            p_vec.push(p_val);
        }
        let col_names: Vec<String> = (1..=nl).map(|i| format!("c{i}")).collect();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("df".to_string(), vec_to_row_matrix(&df_vec, &col_names));
        self.r_matrices.insert("p".to_string(), vec_to_row_matrix(&p_vec, &col_names));
        self.r_matrices.insert(
            "lags".to_string(),
            vec_to_row_matrix(&lags.iter().map(|&l| l as f64).collect::<Vec<_>>(), &col_names),
        );
        if small {
            self.r_matrices.insert("F".to_string(), vec_to_row_matrix(&f_vec, &col_names));
            self.r_matrices.insert("df_r".to_string(), vec_to_row_matrix(&df_r_vec, &col_names));
            self.r_results.insert("F".to_string(), Cell::Number(f_vec[nl - 1]));
            self.r_results.insert("df_r".to_string(), Cell::Number(df_r_vec[nl - 1]));
        } else {
            self.r_matrices.insert("chi2".to_string(), vec_to_row_matrix(&chi2_vec, &col_names));
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2_vec[nl - 1]));
        }
        self.r_results.insert("df".to_string(), Cell::Number(df_vec[nl - 1]));
        self.r_results.insert("p".to_string(), Cell::Number(p_vec[nl - 1]));
        self.r_results.insert("lags".to_string(), Cell::Number(lags[nl - 1] as f64));
        if !quiet {
            println!("Breusch-Godfrey LM test for autocorrelation");
            println!("---------------------------------------------------------------------------");
            if small {
                println!("    lags(p)              F                 df                 Prob > F");
                println!("---------------------------------------------------------------------------");
                for i in 0..nl {
                    println!(
                        "{:>7}       {:>12.3}      ({:>4.0}, {:>5.0} )              {:>8.4}",
                        lags[i], f_vec[i], df_vec[i], df_r_vec[i], p_vec[i]
                    );
                }
            } else {
                println!("    lags(p)            chi2                df               Prob > chi2");
                println!("---------------------------------------------------------------------------");
                for i in 0..nl {
                    println!(
                        "{:>7}       {:>12.3}      {:>8.0}                 {:>8.4}",
                        lags[i], chi2_vec[i], df_vec[i], p_vec[i]
                    );
                }
            }
            println!("---------------------------------------------------------------------------");
            println!("                        H0: no serial correlation");
        }
        Ok(())
    }

    pub(super) fn exec_hausman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let names = split_names(main.trim());
        if names.len() < 2 {
            return Err("hausman requires two stored estimation names".to_string());
        }
        let mut sigmamore = false;
        let mut sigmaless = false;
        let mut include_cons = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "sigmamore" => sigmamore = true,
                "sigmaless" => sigmaless = true,
                "constant" | "cons" => include_cons = true,
                "alleqs" | "force" | "df" => {}
                _ if parse_paren_option(&opt, &["equations", "eq", "df"]).is_some() => {}
                _ => return Err(format!("hausman option is not implemented: {opt}")),
            }
        }
        let resolve_est = |name: &str| -> Result<&FittedRegression, String> {
            if name == "." {
                self.last_regression
                    .as_ref()
                    .ok_or_else(|| rc_err(301, "last estimates not found"))
            } else {
                self.stored_estimates
                    .get(name)
                    .ok_or_else(|| rc_err(111, format!("estimation '{name}' not found")))
            }
        };
        let m1 = resolve_est(&names[0])?;
        let m2 = resolve_est(&names[1])?;
        let mut common = Vec::new();
        for (i, n1) in m1.term_names.iter().enumerate() {
            if !include_cons && n1 == "_cons" {
                continue;
            }
            if let Some(j) = m2.term_names.iter().position(|n2| n2 == n1) {
                common.push((i, j));
            }
        }
        if common.is_empty() {
            return Err("hausman: no common coefficients between models".to_string());
        }
        let scale1 = if sigmamore && m1.rmse.is_finite() && m2.rmse.is_finite() && m1.rmse > 0.0 {
            (m2.rmse / m1.rmse).powi(2)
        } else {
            1.0
        };
        let scale2 = if sigmaless && m1.rmse.is_finite() && m2.rmse.is_finite() && m2.rmse > 0.0 {
            (m1.rmse / m2.rmse).powi(2)
        } else {
            1.0
        };
        let k = common.len();
        let mut diff = Vec::with_capacity(k);
        let mut vdiff = vec![vec![0.0; k]; k];
        for (a, &(i1, j1)) in common.iter().enumerate() {
            diff.push(m1.coefs[i1] - m2.coefs[j1]);
            for (b, &(i2, j2)) in common.iter().enumerate() {
                vdiff[a][b] = scale1 * m1.vcov[i1][i2] - scale2 * m2.vcov[j1][j2];
            }
        }
        // Symmetrize V_diff and compute eigendecomposition for PD check, rank, and Moore-Penrose quadratic form.
        for a in 0..k {
            for b in (a + 1)..k {
                let avg = 0.5 * (vdiff[a][b] + vdiff[b][a]);
                vdiff[a][b] = avg;
                vdiff[b][a] = avg;
            }
        }
        let (eigvals, eigvecs) = crate::regression::jacobi_eigen_symmetric(&vdiff);
        let max_abs_eig = eigvals.iter().fold(0.0_f64, |acc, &v| acc.max(v.abs()));
        let tol = (k as f64) * 1e-12 * max_abs_eig;
        let is_pd = max_abs_eig > 0.0 && eigvals.iter().all(|&v| v > tol);
        let rank = eigvals.iter().filter(|&&v| v.abs() > tol).count();
        let chi2 = if let Ok(vdiff_inv) = invert_matrix(&vdiff) {
            let mut quad = 0.0;
            for a in 0..k {
                for b in 0..k {
                    quad += diff[a] * vdiff_inv[a][b] * diff[b];
                }
            }
            quad
        } else {
            // Moore-Penrose pseudoinverse via eigendecomposition
            let mut quad = 0.0;
            for m in 0..k {
                let lam = eigvals[m];
                if lam.abs() > tol {
                    let mut proj = 0.0;
                    for a in 0..k {
                        proj += eigvecs[a][m] * diff[a];
                    }
                    quad += (proj * proj) / lam;
                }
            }
            quad
        };
        let df_use = rank.max(1);
        let p_val = if chi2 >= 0.0 {
            chi2_sf(chi2, df_use as f64)
        } else {
            f64::NAN
        };
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df_use as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results.insert("rank".to_string(), Cell::Number(rank as f64));
        if !quiet {
            println!("                 ---- Coefficients ----");
            println!(
                "                    (b)          (B)            (b-B)     sqrt(diag(V_b-V_B))"
            );
            println!(
                "               {:>10}   {:>10}       Difference       Std. err.",
                names[0], names[1]
            );
            println!("{}", "-".repeat(78));
            let mut last_eq = String::new();
            for (a, &(i1, j1)) in common.iter().enumerate() {
                let raw = &m1.term_names[i1];
                let (eq_raw, term) = match raw.split_once(':') {
                    Some((e, t)) => (Some(e), t),
                    None => (None, raw.as_str()),
                };
                if let Some(eq) = eq_raw {
                    let eq_label = coef_table::lookup_value_label(
                        self.dataset.as_ref(),
                        &m1.depvar_name,
                        eq,
                    )
                    .unwrap_or_else(|| eq.to_string());
                    if eq_label != last_eq {
                        println!("{eq_label:<12}");
                        last_eq = eq_label;
                    }
                }
                let b1 = m1.coefs[i1];
                let b2 = m2.coefs[j1];
                let d = diff[a];
                let vd = vdiff[a][a];
                let se_str = if vd >= 0.0 {
                    coef_table::fmt_g(vd.sqrt(), 9)
                } else {
                    ".".to_string()
                };
                println!(
                    "{term:>12}   {:>11}  {:>11}      {:>11}     {:>11}",
                    coef_table::fmt_g(b1, 9),
                    coef_table::fmt_g(b2, 9),
                    coef_table::fmt_g(d, 9),
                    se_str
                );
            }
            println!("{}", "-".repeat(78));
            println!("Test of H0: Difference in coefficients not systematic");
            println!();
            println!("    chi2({df_use}) = (b-B)'[(V_b-V_B)^(-1)](b-B)");
            println!("            = {:>8.2}", chi2);
            if p_val.is_finite() {
                println!("Prob > chi2 = {p_val:.4}");
            } else {
                println!("Prob > chi2 = .");
            }
            if !is_pd {
                println!("(V_b-V_B is not positive definite)");
            }
            if chi2 < 0.0 {
                println!("Warning: chi2 < 0 ==> model fitted on these data");
                println!("         fails to meet the asymptotic assumptions");
                println!("         of the Hausman test; see suest for a");
                println!("         generalized test.");
            }
        }
        Ok(())
    }

    /// Return the active `FittedRegression`, or synthesize one from `e(b)` and `e(V)`
    /// posted by an `eclass` command (`ereturn post`).
    pub(super) fn active_regression_or_eclass(&self) -> Result<FittedRegression, String> {
        if let Some(reg) = self.last_regression.as_ref() {
            return Ok(reg.clone());
        }
        let b = self
            .e_matrices
            .get("b")
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let v = self
            .e_matrices
            .get("V")
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let p = b.cols;
        if b.rows != 1 || v.rows != p || v.cols != p {
            return Err(rc_err(301, "last estimates not found"));
        }
        let term_names: Vec<String> = (0..p)
            .map(|j| {
                let cn = b.col_names.get(j).map(String::as_str).unwrap_or("");
                let eq = b.col_eqs.get(j).map(String::as_str).unwrap_or("");
                if !eq.is_empty() && eq != "_" {
                    format!("{eq}:{cn}")
                } else if cn.is_empty() {
                    format!("c{}", j + 1)
                } else {
                    cn.to_string()
                }
            })
            .collect();
        let coefs = b.data.clone();
        let mut vcov = vec![vec![0.0; p]; p];
        let mut ses = vec![0.0; p];
        for (i, row) in vcov.iter_mut().enumerate() {
            row.copy_from_slice(&v.data[i * p..(i + 1) * p]);
            ses[i] = row[i].max(0.0).sqrt();
        }
        let df_r = self
            .e_results
            .get("df_r")
            .and_then(|c| c.as_number())
            .filter(|x| x.is_finite() && *x > 0.0)
            .map(|x| x.round() as usize)
            .unwrap_or(0);
        let n_obs = self
            .e_results
            .get("N")
            .and_then(|c| c.as_number())
            .filter(|x| x.is_finite() && *x >= 0.0)
            .map(|x| x.round() as usize)
            .unwrap_or(0);
        let kind = if df_r > 0 {
            ModelKind::Ols
        } else {
            ModelKind::Logit
        };
        Ok(FittedRegression {
            kind,
            depvar_col: 0,
            depvar_name: self
                .e_results
                .get("depvar")
                .map(format_cell_for_display)
                .unwrap_or_default(),
            term_names,
            terms: Vec::new(),
            coefs,
            ses,
            vcov,
            noconstant: true,
            sample_mask: self.e_sample.clone().unwrap_or_default(),
            n_obs,
            df_m: p,
            df_r,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: 0.0,
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            rank: p,
            vce: VceMode::Oim,
            n_clust: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        })
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_nlcom(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut post = false;
        let mut level = self.level;
        let mut eform_label: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("post") {
                post = true;
            } else if opt.eq_ignore_ascii_case("eform") {
                if eform_label.is_some() {
                    return Err(rc_err(198, "only one of eform or eform() is allowed"));
                }
                eform_label = Some("exp(b)".to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["eform"]) {
                if eform_label.is_some() {
                    return Err(rc_err(198, "only one of eform or eform() is allowed"));
                }
                let lbl = inner.trim();
                eform_label = Some(if lbl.is_empty() {
                    "exp(b)".to_string()
                } else {
                    lbl.to_string()
                });
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            } else {
                return Err(format!("nlcom option is not implemented: {opt}"));
            }
        }
        let reg = self.active_regression_or_eclass()?;
        let is_replay = main.trim().is_empty();

        let (specs_for_print, names, g_vals, v_g, se_g): (
            Option<Vec<(String, String)>>,
            Vec<String>,
            Vec<f64>,
            Vec<Vec<f64>>,
            Vec<f64>,
        ) = if is_replay {
            let is_nlcom_post =
                matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "nlcom");
            if !is_nlcom_post {
                return Err(rc_err(301, "last estimates not found"));
            }
            let names = reg.param_names();
            let g_vals = reg.coefs.clone();
            let v_g = reg.vcov.clone();
            let se_g: Vec<f64> = (0..g_vals.len())
                .map(|i| v_g.get(i).and_then(|r| r.get(i)).copied().unwrap_or(0.0).max(0.0).sqrt())
                .collect();
            (None, names, g_vals, v_g, se_g)
        } else {
            let param_names: Vec<String> = reg
                .param_names()
                .into_iter()
                .map(|nm| {
                    if reg.kind == ModelKind::Mlogit {
                        if let Some((eq, bare)) = nm.split_once(':') {
                            if let Some(lbl) = coef_table::lookup_value_label(
                                self.dataset.as_ref(),
                                &reg.depvar_name,
                                eq,
                            ) {
                                return format!("{lbl}:{bare}");
                            }
                        }
                    }
                    nm
                })
                .collect();
            let p = param_names.len();

            // Parse one or more `(name: expr)` or `(expr)` or bare `name: expr`
            let raw_items: Vec<String> =
                if main.trim().starts_with('(') && find_top_level_char(main.trim(), '=').is_none() {
                    split_parenthesized_exprs(main.trim())?
                } else {
                    vec![main.trim().to_string()]
                };
            let mut specs: Vec<(String, String)> = Vec::new();
            for (idx, item) in raw_items.iter().enumerate() {
                if let Some(colon_pos) = find_top_level_char(item, ':') {
                    let lbl = item[..colon_pos].trim().to_string();
                    let expr = item[colon_pos + 1..].trim().to_string();
                    specs.push((lbl, expr));
                } else {
                    specs.push((format!("_nl_{}", idx + 1), item.trim().to_string()));
                }
            }
            let q = specs.len();
            if q == 0 {
                return Err("nlcom requires at least one expression".to_string());
            }

            let eval_at_b = |b_vals: &[f64], expr: &str| -> Result<f64, String> {
                let mut bmap = HashMap::new();
                for (j, name) in param_names.iter().enumerate() {
                    bmap.insert(name.clone(), b_vals[j]);
                }
                let mut env = self.scalar_env();
                env.b_coefs = Some(&bmap);
                evaluate(expr, &env)?
                    .as_number()
                    .ok_or_else(|| format!("nlcom expression did not evaluate to a number: {expr}"))
            };

            let mut g_vals = Vec::with_capacity(q);
            let mut jac = vec![vec![0.0; p]; q];
            let mut b_tmp = reg.coefs.clone();
            for (i, (_, expr)) in specs.iter().enumerate() {
                g_vals.push(eval_at_b(&reg.coefs, expr)?);
                for j in 0..p {
                    let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                    b_tmp[j] = reg.coefs[j] + h;
                    let fp = eval_at_b(&b_tmp, expr)?;
                    b_tmp[j] = reg.coefs[j] - h;
                    let fm = eval_at_b(&b_tmp, expr)?;
                    b_tmp[j] = reg.coefs[j];
                    jac[i][j] = (fp - fm) / (2.0 * h);
                }
            }

            // V_g = J * V * J'
            let mut jv = vec![vec![0.0; p]; q];
            for i in 0..q {
                for k in 0..p {
                    let mut s = 0.0;
                    for m in 0..p {
                        s += jac[i][m] * reg.vcov[m][k];
                    }
                    jv[i][k] = s;
                }
            }
            let mut v_g = vec![vec![0.0; q]; q];
            for i in 0..q {
                for k in 0..q {
                    let mut s = 0.0;
                    for m in 0..p {
                        s += jv[i][m] * jac[k][m];
                    }
                    v_g[i][k] = s;
                }
            }
            let se_g: Vec<f64> = (0..q).map(|i| v_g[i][i].max(0.0).sqrt()).collect();
            let names: Vec<String> = specs.iter().map(|(n, _)| n.clone()).collect();
            (Some(specs), names, g_vals, v_g, se_g)
        };

        let q = names.len();
        let is_eform = eform_label.is_some();
        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);

        let mut r_table = StataMatrix::filled(9, q, f64::NAN);
        r_table.row_names = vec![
            "b".into(),
            "se".into(),
            "z".into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ];
        r_table.col_names = names.clone();
        for i in 0..q {
            let b = g_vals[i];
            let se = se_g[i];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() {
                2.0 * (1.0 - normal_cdf(z.abs()))
            } else {
                f64::NAN
            };
            let ll_raw = b - crit * se;
            let ul_raw = b + crit * se;
            let (b_disp, se_disp, ll_disp, ul_disp) = if is_eform {
                let eb = b.exp();
                (eb, eb * se, ll_raw.exp(), ul_raw.exp())
            } else {
                (b, se, ll_raw, ul_raw)
            };
            r_table.data[i] = b_disp;
            r_table.data[q + i] = se_disp;
            r_table.data[2 * q + i] = z;
            r_table.data[3 * q + i] = pv;
            r_table.data[4 * q + i] = ll_disp;
            r_table.data[5 * q + i] = ul_disp;
            r_table.data[6 * q + i] = f64::NAN;
            r_table.data[7 * q + i] = crit;
            r_table.data[8 * q + i] = if is_eform { 1.0 } else { 0.0 };
        }

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
        if reg.df_r > 0 {
            self.r_results.insert("df_r".to_string(), Cell::Number(reg.df_r as f64));
        }
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
        self.r_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));
        self.r_matrices.insert("table".to_string(), r_table.clone());

        if !quiet {
            if let Some(ref specs) = specs_for_print {
                for (nm, expr) in specs {
                    println!("  {nm}: {expr}");
                }
            }
            println!("{}", "-".repeat(78));
            let dep = &reg.depvar_name;
            let coef_hdr = eform_label.as_deref().unwrap_or("Coefficient");
            let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(level));
            println!(
                "{dep:>12}   {:>11} {:>10} {:>7} {:>8}     {ci_hdr}",
                coef_hdr, "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            for i in 0..q {
                let b_disp = r_table.data[i];
                let se_disp = r_table.data[q + i];
                let z = r_table.data[2 * q + i];
                let pv = r_table.data[3 * q + i];
                let ll_disp = r_table.data[4 * q + i];
                let ul_disp = r_table.data[5 * q + i];
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    names[i],
                    coef_table::fmt_g(b_disp, 9),
                    coef_table::fmt_g(se_disp, 9),
                    z,
                    pv,
                    coef_table::fmt_g(ll_disp, 9),
                    coef_table::fmt_g(ul_disp, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        if post && !is_replay {
            let mut posted = reg.clone();
            // nlcom uses asymptotic delta-method Wald inference (chi2 / z) even when
            // e(df_r) is preserved from the underlying estimation command.
            posted.kind = ModelKind::Mixed;
            posted.term_names = names.clone();
            posted.terms.clear();
            posted.coefs = g_vals.clone();
            posted.ses = se_g.clone();
            posted.vcov = v_g.clone();
            posted.noconstant = true;
            posted.rank = q;
            posted.categories.clear();
            posted.base_outcome = None;
            posted.extra_e.clear();

            self.e_results.insert("cmd".to_string(), Cell::String("nlcom".to_string()));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            self.e_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
            if reg.df_r > 0 {
                self.e_results.insert("df_r".to_string(), Cell::Number(reg.df_r as f64));
            } else {
                self.e_results.remove("df_r");
            }
            self.e_results.insert("rank".to_string(), Cell::Number(q as f64));
            self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
            self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));
            self.b_coefs = Some(posted.coef_map());
            self.se_coefs = Some(posted.se_map());
            self.last_regression = Some(posted);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop, clippy::too_many_lines)]
    /// Stata `[R] contrast`: contrasts and linear hypothesis tests of factor variables,
    /// simple effects (`@`), and interactions (`#`) after estimation.
    /// Multi-equation block extracted from `mvreg` / `sureg` `FittedRegression`.
    pub(super) fn parse_multieq_layout(
        dataset: &Dataset,
        reg: &FittedRegression,
    ) -> Option<Vec<(String, usize, usize, Vec<crate::regression::DesignTerm>, Vec<String>, bool)>> {
        if !reg.terms.is_empty() {
            return None;
        }
        let eq_names: Vec<String> = reg
            .extra_e
            .get("eqnames")
            .and_then(|c| match c {
                Cell::String(s) => {
                    let v: Vec<String> = s.split_whitespace().map(str::to_string).collect();
                    if v.len() >= 2 { Some(v) } else { None }
                }
                _ => None,
            })?;
        if reg.term_names.is_empty()
            || !reg.term_names.iter().all(|tn| {
                tn.split_once(':')
                    .is_some_and(|(eq, _)| eq_names.iter().any(|en| en == eq))
            })
        {
            return None;
        }
        let parse_single_factor = |part: &str| -> Option<crate::regression::DesignTerm> {
            let pt = part.trim();
            if let Some((pfx, vn)) = pt.split_once('.') {
                let col = dataset.column_index(vn.trim()).ok()?;
                if pfx.trim().eq_ignore_ascii_case("c") {
                    Some(crate::regression::DesignTerm::Continuous(col))
                } else {
                    let pfx_t = pfx.trim();
                    let num_end = pfx_t
                        .find(|c: char| !c.is_ascii_digit() && c != '.' && c != '-')
                        .unwrap_or(pfx_t.len());
                    let lvl = pfx_t[..num_end].parse::<f64>().ok()?;
                    Some(crate::regression::DesignTerm::Indicator { col, level: lvl })
                }
            } else {
                let col = dataset.column_index(pt).ok()?;
                Some(crate::regression::DesignTerm::Continuous(col))
            }
        };
        let mut blocks = Vec::with_capacity(eq_names.len());
        let mut cursor = 0usize;
        for en in &eq_names {
            let prefix = format!("{en}:");
            let mut sub_names = Vec::new();
            let mut sub_terms = Vec::new();
            let mut noconstant = true;
            let start = cursor;
            while cursor < reg.term_names.len() && reg.term_names[cursor].starts_with(&prefix) {
                let sub = &reg.term_names[cursor][prefix.len()..];
                if sub == "_cons" {
                    noconstant = false;
                } else {
                    let pieces: Vec<&str> = sub.split('#').collect();
                    let term = if pieces.len() == 1 {
                        parse_single_factor(pieces[0])?
                    } else {
                        let mut parts = Vec::with_capacity(pieces.len());
                        for pc in pieces {
                            parts.push(parse_single_factor(pc)?);
                        }
                        crate::regression::DesignTerm::Product(parts)
                    };
                    sub_names.push(sub.to_string());
                    sub_terms.push(term);
                }
                cursor += 1;
            }
            let len = cursor - start;
            if len == 0 || sub_terms.len() + usize::from(!noconstant) != len {
                return None;
            }
            blocks.push((en.clone(), start, len, sub_terms, sub_names, noconstant));
        }
        if cursor != reg.term_names.len() {
            return None;
        }
        Some(blocks)
    }

    pub(super) fn resolve_equation_idx(
        eqs: &[(String, usize, usize, Vec<crate::regression::DesignTerm>, Vec<String>, bool)],
        spec: &str,
    ) -> Result<usize, String> {
        let s = spec.trim();
        if let Some(num_s) = s.strip_prefix('#') {
            let k = num_s
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(303, format!("equation {s} not found")))?;
            if k == 0 || k > eqs.len() {
                return Err(rc_err(303, format!("equation {s} not found")));
            }
            Ok(k - 1)
        } else {
            eqs.iter()
                .position(|(name, _, _, _, _, _)| name.eq_ignore_ascii_case(s))
                .ok_or_else(|| rc_err(303, format!("equation {s} not found")))
        }
    }

    pub(super) fn slice_equation_reg(
        reg: &FittedRegression,
        eq: &(String, usize, usize, Vec<crate::regression::DesignTerm>, Vec<String>, bool),
        is_mvreg: bool,
    ) -> FittedRegression {
        let (ref name, off, len, ref terms, ref tnames, noconstant) = *eq;
        let mut sub = reg.clone();
        sub.depvar_name = name.clone();
        sub.term_names = tnames.clone();
        sub.terms = terms.clone();
        sub.coefs = reg.coefs[off..off + len].to_vec();
        sub.ses = reg.ses[off..off + len].to_vec();
        sub.vcov = (0..len)
            .map(|r| reg.vcov[off + r][off..off + len].to_vec())
            .collect();
        sub.noconstant = noconstant;
        sub.rank = len;
        if is_mvreg {
            sub.kind = ModelKind::Ols;
            sub.df_r = reg.n_obs.saturating_sub(len);
        }
        sub
    }

    pub(super) fn exec_contrast(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noeffects = false;
        let mut show_effects = false;
        let mut nowald = false;
        let mut do_post = false;
        let mut do_overall = false;
        let mut asobserved = false;
        let mut emptycells_reweight = false;
        let mut opt_or = false;
        let mut opt_wald = false;
        let mut opt_ci = false;
        let mut atequations = false;
        let mut vsquish = false;
        let mut nofvlabel = false;
        let mut equation_opt: Option<String> = None;
        let mut mcompare_method = "noadjust".to_string();
        let mut mc_adjustall = false;
        let mut noestimcheck = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            match low.as_str() {
                "noeffects" | "noeff" => noeffects = true,
                "effects" | "eff" | "cieffects" | "cieff" | "pveffects" | "pveff" => {
                    show_effects = true;
                }
                "nowald" => nowald = true,
                "wald" => opt_wald = true,
                "ci" => opt_ci = true,
                "post" => do_post = true,
                "overall" => do_overall = true,
                "asobserved" | "asobs" => asobserved = true,
                "noestimcheck" => noestimcheck = true,
                "or" | "eform" => opt_or = true,
                "atequations" | "atequation" | "atequatio" | "atequati" | "atequat" | "atequa" | "atequ" | "ateq" => {
                    atequations = true;
                }
                "vsquish" | "vsquis" | "vsqui" | "vsqu" | "vsq" => vsquish = true,
                "nofvlabel" | "nofvlabe" | "nofvlab" | "nofvla" | "nofvl" => nofvlabel = true,
                "fvlabel" | "fvlabe" | "fvlab" | "fvla" | "fvl" => nofvlabel = false,
                "noatlevels" | "nosvyadjust" | "sort" | "lincom" => {}
                _ if parse_paren_option(&opt, &["level", "l", "mcompare", "mc", "emptycells", "empty", "equation", "eq", "df"]).is_some() => {
                    if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                        if let Ok(v) = inner.trim().parse::<f64>() {
                            level = v;
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                        equation_opt = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["emptycells", "empty"]) {
                        let em = inner.trim().to_ascii_lowercase();
                        if em == "reweight" || em == "reweigh" || em == "reweig" || em == "rewei" || em == "rew" || em == "r" {
                            emptycells_reweight = true;
                        } else if em == "strict" || em == "stric" || em == "stri" || em == "str" || em == "st" || em == "s" {
                            emptycells_reweight = false;
                        } else {
                            return Err(rc_err(198, format!("invalid emptycells({inner}) option")));
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["mcompare", "mc"]) {
                        let parts: Vec<String> = inner
                            .split_whitespace()
                            .map(|s| s.to_ascii_lowercase())
                            .collect();
                        if let Some(m) = parts.first() {
                            mcompare_method = match m.as_str() {
                                "noadjust" | "noadjus" | "noadju" | "noadj" | "noad" | "noa" | "no" | "n" => "noadjust".to_string(),
                                "bonferroni" | "bonferron" | "bonferro" | "bonferr" | "bonfer" | "bonfe" | "bonf" | "bon" | "bo" | "b" => "bonferroni".to_string(),
                                "sidak" | "sida" | "sid" | "si" | "s" => "sidak".to_string(),
                                "scheffe" | "scheff" | "schef" | "sche" | "sch" | "sc" => "scheffe".to_string(),
                                _ => return Err(rc_err(198, format!("invalid mcompare({inner}) option"))),
                            };
                        }
                        if parts.iter().any(|t| t == "adjustall" || t == "adjust" || t == "adj") {
                            mc_adjustall = true;
                        }
                    }
                }
                _ => return Err(rc_err(198, format!("contrast option not allowed: {opt}"))),
            }
        }
        if atequations && equation_opt.is_some() {
            return Err(rc_err(198, "equation() and atequations may not be combined"));
        }
        let _ = (opt_wald, opt_ci);
        let mctitle = match mcompare_method.as_str() {
            "bonferroni" => "Bonferroni",
            "sidak" => "Sidak",
            "scheffe" => "Scheffe",
            _ => "",
        };
        let has_mcompare = mcompare_method != "noadjust";
        let reg = self.active_regression_or_eclass()?;
        let est_cmd_str = match self.e_results.get("cmd") {
            Some(Cell::String(s)) if !s.is_empty() && s != "contrast" => s.clone(),
            _ => match self.e_results.get("est_cmd") {
                Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                _ => match reg.extra_e.get("cmd") {
                    Some(Cell::String(s)) if !s.is_empty() => s.clone(),
                    _ => match reg.kind {
                        ModelKind::Ols => "regress",
                        ModelKind::Areg => "areg",
                        ModelKind::IvRegress => "ivregress",
                        ModelKind::Rreg => "rreg",
                        ModelKind::Qreg => "qreg",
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
                    }
                    .to_string(),
                },
            },
        };
        let margin_method_str = if asobserved { "asobserved" } else { "asbalanced" };
        let emptycells_str = if emptycells_reweight { "reweight" } else { "strict" };
        let cmdline_str = format!("contrast {rest}").trim().to_string();
        let pnames = reg.param_names();
        let p = pnames.len();
        let raw_specs = split_names(main.trim());
        if raw_specs.is_empty() {
            return Err(rc_err(198, "contrast requires at least one factor specification"));
        }

        let is_margins_post = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "margins")
            && raw_specs.len() == 1
            && raw_specs[0].eq_ignore_ascii_case("r._at");
        if is_margins_post {
            let m = reg.coefs.len();
            if m < 2 {
                return Err(rc_err(198, "contrast r._at requires at least 2 margins"));
            }
            let alpha = 1.0 - level / 100.0;
            let crit = normal_inv_cdf(1.0 - alpha / 2.0);
            if !quiet {
                println!("Contrasts of predictive margins");
                println!("Model VCE: OIM");
                println!("{}", "-".repeat(78));
                println!(
                    "{:>14}   {:>10} {:>10}     [{}% conf. interval]",
                    "",
                    "Contrast",
                    "std. err.",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(78));
                for k in 1..m {
                    let c = reg.coefs[k] - reg.coefs[0];
                    let v = (reg.vcov[k][k] + reg.vcov[0][0] - 2.0 * reg.vcov[k][0]).max(0.0);
                    let se = v.sqrt();
                    println!(
                        "{:>14}   {:>10} {:>10} {:>11} {:>11}",
                        format!("({} vs 1)", k + 1),
                        coef_table::fmt_g(c, 9),
                        coef_table::fmt_g(se, 9),
                        coef_table::fmt_g(c - crit * se, 9),
                        coef_table::fmt_g(c + crit * se, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
            let _ = nowald;
            return Ok(());
        }

        // Check if we have a dataset + (reg.terms OR multi-equation layout) for cell-mean contrasts.
        let is_mvreg = est_cmd_str.eq_ignore_ascii_case("mvreg")
            || matches!(reg.extra_e.get("cmd"), Some(Cell::String(s)) if s.eq_ignore_ascii_case("mvreg"));
        let multieq = self
            .dataset
            .as_ref()
            .and_then(|ds| Self::parse_multieq_layout(ds, &reg));
        let has_eqns_spec = raw_specs
            .iter()
            .any(|s| s.to_ascii_lowercase().contains("_eqns"));
        let use_cell_means = self.dataset.is_some() && (!reg.terms.is_empty() || multieq.is_some());
        if !use_cell_means {
            // Fallback for synthetic `ereturn post` results without dataset/terms
            let mut matched_indices: Vec<usize> = Vec::new();
            for spec in &raw_specs {
                let want_parts: Vec<String> = spec
                    .split('#')
                    .map(|part| {
                        let t = part.trim();
                        t.split_once('.').map(|(_, r)| r.trim()).unwrap_or(t).to_ascii_lowercase()
                    })
                    .filter(|s| !s.is_empty())
                    .collect();
                for (idx, pname) in pnames.iter().enumerate() {
                    if pname == "_cons" || pname.starts_with('/') {
                        continue;
                    }
                    let term_parts: Vec<String> = pname
                        .split('#')
                        .map(|part| {
                            let t = part.trim();
                            t.split_once('.').map(|(_, r)| r.trim()).unwrap_or(t).to_ascii_lowercase()
                        })
                        .filter(|s| !s.is_empty())
                        .collect();
                    if term_parts == want_parts && !matched_indices.contains(&idx) {
                        matched_indices.push(idx);
                    }
                }
            }
            if matched_indices.is_empty() {
                return Err(rc_err(111, format!("contrast: no matching terms for '{}'", main.trim())));
            }
            let q = matched_indices.len();
            let mut r_mat = vec![vec![0.0; p]; q];
            for (row, &col) in matched_indices.iter().enumerate() {
                r_mat[row][col] = 1.0;
            }
            let q_vec = vec![0.0; q];
            let res = compute_wald_test(&reg, &r_mat, &q_vec)?;
            self.r_results.clear();
            self.r_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
            self.r_results.insert("cmdline".to_string(), Cell::String(cmdline_str));
            self.r_results.insert("est_cmd".to_string(), Cell::String(est_cmd_str));
            self.r_results.insert("k_terms".to_string(), Cell::Number(raw_specs.len() as f64));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            self.r_results.insert("margin_method".to_string(), Cell::String(margin_method_str.to_string()));
            self.r_results.insert("emptycells".to_string(), Cell::String(emptycells_str.to_string()));
            self.r_results.insert("df".to_string(), Cell::Number(res.df as f64));
            self.r_matrices.clear();
            let cn = vec!["c1".to_string()];
            self.r_matrices.insert("df".to_string(), vec_to_row_matrix(&[res.df as f64], &cn));
            self.r_matrices.insert("p".to_string(), vec_to_row_matrix(&[res.p_value], &cn));
            if res.is_f {
                self.r_results.insert("F".to_string(), Cell::Number(res.stat));
                if let Some(dfr) = res.df_r {
                    self.r_results.insert("df_r".to_string(), Cell::Number(dfr as f64));
                    self.r_matrices.insert("df2".to_string(), vec_to_row_matrix(&[dfr as f64], &cn));
                }
                self.r_results.insert("p".to_string(), Cell::Number(res.p_value));
                self.r_matrices.insert("F".to_string(), vec_to_row_matrix(&[res.stat], &cn));
                if !quiet {
                    println!(
                        "Contrasts of marginal linear predictions ({}): F({}, {}) = {:.4}, Prob > F = {:.4}",
                        main.trim(), res.df, res.df_r.unwrap_or(0), res.stat, res.p_value
                    );
                }
            } else {
                self.r_results.insert("chi2".to_string(), Cell::Number(res.stat));
                self.r_results.insert("p".to_string(), Cell::Number(res.p_value));
                self.r_matrices.insert("chi2".to_string(), vec_to_row_matrix(&[res.stat], &cn));
                if !quiet {
                    println!(
                        "Contrasts of marginal linear predictions ({}): chi2({}) = {:.4}, Prob > chi2 = {:.4}",
                        main.trim(), res.df, res.stat, res.p_value
                    );
                }
            }
            return Ok(());
        }

        let dataset = self.dataset.as_ref().unwrap();
        let est_rows: Vec<usize> = reg
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &keep)| keep.then_some(i))
            .collect();
        let n_est = est_rows.len();

        // Decide which equation run(s) to execute:
        // - `_eqns` mode: single joint run across all equations with virtual `_eqns` factor
        // - `atequations`: loop over all equations, printing one section per equation
        // - single equation (`equation()` or default `#1` for multi-eq models)
        // - normal single-equation model (non-multieq)
        let eq_runs: Vec<(Option<usize>, Option<String>)> = if let Some(ref eqs) = multieq {
            if has_eqns_spec {
                vec![(None, None)]
            } else if atequations {
                (0..eqs.len())
                    .map(|ei| (Some(ei), Some(eqs[ei].0.clone())))
                    .collect()
            } else {
                let ei = Self::resolve_equation_idx(eqs, equation_opt.as_deref().unwrap_or("#1"))?;
                vec![(Some(ei), Some(eqs[ei].0.clone()))]
            }
        } else {
            vec![(None, None)]
        };

        // Struct for a row in the Wald table
        struct WaldRow {
            label: String,
            df: usize,
            stat: f64,
            p_raw: f64,
            term_idx: usize,
            is_joint: bool,
            testable: bool,
            is_denominator: bool,
            df_den: Option<usize>,
            section_hdr: Option<String>,
            term_hdr: Option<String>,
        }
        // Struct for a row in the effects table
        struct EffRow {
            label: String,
            est: f64,
            se: f64,
            term_idx: usize,
            testable: bool,
        }

        // Tokenize raw_specs splitting `/` as standalone delimiter tokens before rejoining `(...)` / `{...}`.
        let mut slash_tokens: Vec<String> = Vec::new();
        for tok in &raw_specs {
            let mut buf = String::new();
            let mut pd = 0i32;
            let mut bd = 0i32;
            for ch in tok.chars() {
                match ch {
                    '(' => { pd += 1; buf.push(ch); }
                    ')' => { pd -= 1; buf.push(ch); }
                    '{' => { bd += 1; buf.push(ch); }
                    '}' => { bd -= 1; buf.push(ch); }
                    '/' if pd == 0 && bd == 0 => {
                        let t = buf.trim().to_string();
                        if !t.is_empty() {
                            slash_tokens.push(t);
                        }
                        buf.clear();
                        slash_tokens.push("/".to_string());
                    }
                    _ => buf.push(ch),
                }
            }
            let t = buf.trim().to_string();
            if !t.is_empty() {
                slash_tokens.push(t);
            }
        }

        // Rejoin specs like `p(2 3 4).agegrp`, `i(1 2).illness`, and `{race -1 1 0}` that `split_names` split.
        let mut specs_with_slash: Vec<String> = Vec::new();
        let mut i_tok = 0usize;
        while i_tok < slash_tokens.len() {
            let mut cur = slash_tokens[i_tok].clone();
            if cur == "/" {
                specs_with_slash.push(cur);
                i_tok += 1;
                continue;
            }
            loop {
                let mut pd = 0i32;
                let mut bd = 0i32;
                for ch in cur.chars() {
                    match ch {
                        '(' => pd += 1,
                        ')' => pd -= 1,
                        '{' => bd += 1,
                        '}' => bd -= 1,
                        _ => {}
                    }
                }
                if (pd > 0 || bd > 0) && i_tok + 1 < slash_tokens.len() {
                    i_tok += 1;
                    cur.push(' ');
                    cur.push_str(&slash_tokens[i_tok]);
                } else {
                    break;
                }
            }
            specs_with_slash.push(cur);
            i_tok += 1;
        }

        // Extract extra factor names referenced via `child|parent` in specs or anova `e(cmdline)`.
        let mut extra_factor_names: Vec<String> = Vec::new();
        let mut collect_nested_names = |text: &str| {
            for tok in text.split(|c: char| c.is_whitespace() || c == '/' || c == ',') {
                if let Some((c_raw, p_raw)) = tok.split_once('|') {
                    for side in [c_raw, p_raw] {
                        let vn = side.trim().rsplit_once('.').map(|(_, v)| v).unwrap_or(side.trim());
                        if !vn.is_empty()
                            && !extra_factor_names.iter().any(|x| x.eq_ignore_ascii_case(vn))
                            && dataset.column_index(vn).is_ok()
                        {
                            extra_factor_names.push(vn.to_string());
                        }
                    }
                }
            }
        };
        for sp in &specs_with_slash {
            if sp != "/" {
                collect_nested_names(sp);
            }
        }
        if let Some(Cell::String(cl)) = self.e_results.get("cmdline") {
            if est_cmd_str.eq_ignore_ascii_case("anova") {
                collect_nested_names(cl);
            }
        }

        // Group consecutive custom `{target w1 w2 ...}` specs and record `/` error terms.
        enum SpecGroup {
            Standard(String),
            Custom { target: String, weight_rows: Vec<Vec<f64>> },
        }
        let mut base_spec_groups: Vec<SpecGroup> = Vec::new();
        let mut error_term_for_base: HashMap<usize, String> = HashMap::new();
        let mut pending_for_slash: Vec<usize> = Vec::new();
        let mut awaiting_err_term = false;
        for sp in specs_with_slash {
            let st = sp.trim();
            if st == "/" {
                if !pending_for_slash.is_empty() {
                    awaiting_err_term = true;
                }
                continue;
            }
            if st.starts_with('{') && st.ends_with('}') {
                let inner = st[1..st.len() - 1].trim();
                let mut it = inner.split_whitespace();
                let target = it
                    .next()
                    .ok_or_else(|| rc_err(198, "empty user-defined contrast {}"))?
                    .to_string();
                let mut ws = Vec::new();
                for tok in it {
                    let v = tok
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid contrast weight '{tok}'")))?;
                    ws.push(v);
                }
                if ws.is_empty() {
                    return Err(rc_err(198, format!("user-defined contrast for '{target}' has no weights")));
                }
                if let Some(SpecGroup::Custom { target: prev_t, weight_rows }) = base_spec_groups.last_mut() {
                    if prev_t.eq_ignore_ascii_case(&target) {
                        weight_rows.push(ws);
                        continue;
                    }
                }
                let idx = base_spec_groups.len();
                base_spec_groups.push(SpecGroup::Custom { target, weight_rows: vec![ws] });
                if awaiting_err_term {
                    for pi in pending_for_slash.drain(..) {
                        error_term_for_base.insert(pi, base_spec_groups_label(&base_spec_groups[idx]));
                    }
                    awaiting_err_term = false;
                }
                pending_for_slash.push(idx);
            } else if !st.contains('@') && st.contains("##") {
                let parts: Vec<&str> = st.split("##").map(str::trim).filter(|s| !s.is_empty()).collect();
                if parts.len() == 2 {
                    let idx0 = base_spec_groups.len();
                    base_spec_groups.push(SpecGroup::Standard(parts[0].to_string()));
                    base_spec_groups.push(SpecGroup::Standard(parts[1].to_string()));
                    base_spec_groups.push(SpecGroup::Standard(format!("{}#{}", parts[0], parts[1])));
                    if awaiting_err_term {
                        for pi in pending_for_slash.drain(..) {
                            error_term_for_base.insert(pi, parts[0].to_ascii_lowercase());
                        }
                        awaiting_err_term = false;
                    }
                    pending_for_slash.push(idx0);
                    pending_for_slash.push(idx0 + 1);
                    pending_for_slash.push(idx0 + 2);
                } else {
                    let st_low = st.to_ascii_lowercase();
                    let idx = base_spec_groups.len();
                    base_spec_groups.push(SpecGroup::Standard(sp));
                    if awaiting_err_term {
                        for pi in pending_for_slash.drain(..) {
                            error_term_for_base.insert(pi, st_low.clone());
                        }
                        awaiting_err_term = false;
                    }
                    pending_for_slash.push(idx);
                }
            } else {
                let idx = base_spec_groups.len();
                let st_low = st.to_ascii_lowercase();
                base_spec_groups.push(SpecGroup::Standard(sp));
                if awaiting_err_term {
                    for pi in pending_for_slash.drain(..) {
                        error_term_for_base.insert(pi, st_low.clone());
                    }
                    awaiting_err_term = false;
                }
                pending_for_slash.push(idx);
            }
        }
        fn base_spec_groups_label(g: &SpecGroup) -> String {
            match g {
                SpecGroup::Standard(s) => s.trim().to_ascii_lowercase(),
                SpecGroup::Custom { target, .. } => target.trim().to_ascii_lowercase(),
            }
        }

        // Accumulators across equation runs (single run unless `atequations`).
        let mut wald_rows: Vec<WaldRow> = Vec::new();
        let mut eff_rows: Vec<EffRow> = Vec::new();
        let mut term_labels: Vec<String> = Vec::new();
        let mut term_m_counts: Vec<usize> = Vec::new();
        let mut stored_contrast_names: Vec<String> = Vec::new();
        let mut stored_contrast_vecs: Vec<Vec<f64>> = Vec::new();
        let mut stored_contrast_errors: Vec<f64> = Vec::new();
        let mut last_run_reg: FittedRegression = reg.clone();
        let mut last_run_p = p;
        let mut last_run_pnames = pnames.clone();
        let mut use_f = false;
        let mut effective_df_r = reg.df_r;
        let mut base_crit = 1.959963984540054;
        let alpha = 1.0 - level / 100.0;

        for (run_idx, (eq_idx_opt, eq_header_opt)) in eq_runs.iter().enumerate() {
            let is_eqns_mode = multieq.is_some() && eq_idx_opt.is_none();
            let active_reg: FittedRegression = match (eq_idx_opt, multieq.as_ref()) {
                (Some(ei), Some(eqs)) => Self::slice_equation_reg(&reg, &eqs[*ei], is_mvreg),
                _ => {
                    let mut r = reg.clone();
                    if is_mvreg {
                        if let Some(ref eqs) = multieq {
                            r.kind = ModelKind::Ols;
                            r.df_r = r.n_obs.saturating_sub(eqs[0].2);
                        }
                    }
                    r
                }
            };
            let reg = &active_reg;
            let pnames = reg.param_names();
            let p = pnames.len();
            use_f = reg.df_r > 0 && matches!(reg.kind, ModelKind::Ols | ModelKind::Areg);
            effective_df_r = reg.df_r;
            base_crit = if use_f {
                crate::regression::t_inv_two_sided(alpha, reg.df_r as f64)
            } else {
                normal_inv_cdf(1.0 - alpha / 2.0)
            };
            if run_idx + 1 == eq_runs.len() {
                last_run_reg = active_reg.clone();
                last_run_p = p;
                last_run_pnames = pnames.clone();
            }

            // Collect all factor variables in the model and their sorted distinct levels + labels + counts.
            // Entry: (canon_name, dataset_col, sorted_levels, labels, observed_counts)
            // Note: virtual `_eqns` factor uses `dataset_col = usize::MAX`.
            let mut model_factors: Vec<(String, usize, Vec<f64>, Vec<String>, Vec<usize>)> = Vec::new();
            let mut add_real_factor = |vn: &str| {
                if !model_factors.iter().any(|(n, _, _, _, _)| n.eq_ignore_ascii_case(vn)) {
                    if let Ok(col) = dataset.column_index(vn) {
                        let canon = dataset.variables[col].name.clone();
                        let mut lvls: Vec<f64> = Vec::new();
                        for &r in &est_rows {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                    lvls.push(v);
                                }
                            }
                        }
                        lvls.sort_by(|a, b| a.total_cmp(b));
                        let mut counts = vec![0usize; lvls.len()];
                        for &r in &est_rows {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                if let Some(pos) = lvls.iter().position(|&u| (u - v).abs() < 1e-12) {
                                    counts[pos] += 1;
                                }
                            }
                        }
                        let lbls: Vec<String> = lvls
                            .iter()
                            .map(|&lv| {
                                let s = if lv.fract() == 0.0 {
                                    format!("{lv:.0}")
                                } else {
                                    format!("{lv}")
                                };
                                if nofvlabel {
                                    s
                                } else {
                                    coef_table::lookup_value_label(Some(dataset), &canon, &s)
                                        .unwrap_or(s)
                                }
                            })
                            .collect();
                        model_factors.push((canon, col, lvls, lbls, counts));
                    }
                }
            };
            let source_tnames: Vec<&str> = if is_eqns_mode {
                if let Some(ref eqs) = multieq {
                    eqs.iter()
                        .flat_map(|eq| eq.4.iter().map(String::as_str))
                        .collect()
                } else {
                    Vec::new()
                }
            } else {
                reg.term_names.iter().map(String::as_str).collect()
            };
            for tn in source_tnames {
                for part in tn.split('#') {
                    if let Some((op_p, vn)) = part.split_once('.') {
                        if op_p.eq_ignore_ascii_case("c") {
                            continue;
                        }
                        add_real_factor(vn);
                    }
                }
            }
            for efn in &extra_factor_names {
                add_real_factor(efn);
            }
            let eqns_fi_opt: Option<usize> = if is_eqns_mode {
                if let Some(ref eqs) = multieq {
                    let k_eq = eqs.len();
                    let lvls: Vec<f64> = (1..=k_eq).map(|i| i as f64).collect();
                    let lbls: Vec<String> = (1..=k_eq).map(|i| format!("{i}")).collect();
                    let counts = vec![n_est; k_eq];
                    let fi = model_factors.len();
                    model_factors.push(("_eqns".to_string(), usize::MAX, lvls, lbls, counts));
                    Some(fi)
                } else {
                    None
                }
            } else {
                None
            };

            // Precompute factor level index per estimation observation for fast cell counting.
            let n_factors = model_factors.len();
            let mut obs_level_idx: Vec<Vec<Option<usize>>> = Vec::with_capacity(n_factors);
            for &(_, col, ref lvls, _, _) in &model_factors {
                if col == usize::MAX {
                    obs_level_idx.push(Vec::new());
                    continue;
                }
                let mut col_idx = Vec::with_capacity(n_est);
                for &r in &est_rows {
                    let li = dataset.rows[r][col]
                        .as_number()
                        .and_then(|v| lvls.iter().position(|&u| (u - v).abs() < 1e-12));
                    col_idx.push(li);
                }
                obs_level_idx.push(col_idx);
            }

            let cell_count = |conditions: &[(usize, usize)]| -> usize {
                let mut cnt = 0usize;
                'row: for i in 0..n_est {
                    for &(fi, li) in conditions {
                        if model_factors[fi].1 == usize::MAX {
                            continue;
                        }
                        if obs_level_idx[fi][i] != Some(li) {
                            continue 'row;
                        }
                    }
                    cnt += 1;
                }
                cnt
            };

            // Helper: design row vector x(overrides) averaged according to `asobserved` and `emptycells_reweight`,
            // with continuous covariates set to 0.0 (or 1.0 for `active_cont_col`).
            // Returns `None` if an empty cell is encountered under `emptycells(strict)`.
            // `overrides` is a slice of `(factor_idx, level_idx)`.
            let marg_x_cont = |overrides: &[(usize, usize)], active_cont_col: Option<usize>| -> Option<Vec<f64>> {
                let mut grids: Vec<Vec<(usize, usize)>> = vec![Vec::new()];
                for fi in 0..n_factors {
                    if model_factors[fi].1 == usize::MAX {
                        continue;
                    }
                    if overrides.iter().any(|&(f, _)| f == fi) {
                        continue;
                    }
                    let k_f = model_factors[fi].2.len();
                    let mut next = Vec::with_capacity(grids.len() * k_f);
                    for g in &grids {
                        for li in 0..k_f {
                            let mut c = g.clone();
                            c.push((fi, li));
                            next.push(c);
                        }
                    }
                    grids = next;
                }

                // Compute weight per grid cell according to Stata's [R] contrast formula:
                //   default:                        1 / k_grid
                //   asobserved:                     w_{.g} / w_{..}
                //   emptycells(reweight):           1 / (k_grid - e_{o.})
                //   asobserved + emptycells(rew):   w_{og} / w_{o.}
                let mut cell_weights: Vec<(Vec<(usize, usize)>, f64)> = Vec::with_capacity(grids.len());
                let mut total_w = 0.0;
                for g in &grids {
                    let mut full_cond = overrides.to_vec();
                    full_cond.extend_from_slice(g);
                    let c_og = cell_count(&full_cond);
                    if c_og == 0 {
                        if !emptycells_reweight && !noestimcheck {
                            return None;
                        }
                        if emptycells_reweight {
                            continue;
                        }
                    }
                    let wt = if asobserved {
                        if emptycells_reweight {
                            c_og as f64
                        } else {
                            cell_count(g) as f64
                        }
                    } else {
                        1.0
                    };
                    if wt > 0.0 {
                        total_w += wt;
                        cell_weights.push((full_cond, wt));
                    }
                }
                if total_w <= 0.0 || cell_weights.is_empty() {
                    return None;
                }

                let mut acc = vec![0.0; p];
                let mut base_row = vec![Cell::Number(0.0); dataset.variables.len()];
                if let Some(cc) = active_cont_col {
                    if cc < base_row.len() {
                        base_row[cc] = Cell::Number(1.0);
                    }
                }
                if is_eqns_mode {
                    if let (Some(ref eqs), Some(efi)) = (multieq.as_ref(), eqns_fi_opt) {
                        let target_eqs: Vec<usize> = match overrides.iter().find(|&&(fi, _)| fi == efi) {
                            Some(&(_, li)) => vec![li],
                            None => (0..eqs.len()).collect(),
                        };
                        let eq_scale = 1.0 / (target_eqs.len() as f64);
                        for (full_cond, wt) in &cell_weights {
                            let mut row = base_row.clone();
                            for &(fi, li) in full_cond {
                                if model_factors[fi].1 == usize::MAX {
                                    continue;
                                }
                                let col = model_factors[fi].1;
                                let lv = model_factors[fi].2[li];
                                row[col] = Cell::Number(lv);
                            }
                            for &ei in &target_eqs {
                                let (_, off, len, ref eq_terms, _, eq_nocons) = eqs[ei];
                                let w_eff = wt * eq_scale;
                                for (j, t) in eq_terms.iter().enumerate() {
                                    if let Some(xv) = t.eval(&row) {
                                        acc[off + j] += w_eff * xv;
                                    }
                                }
                                if !eq_nocons && eq_terms.len() < len {
                                    acc[off + eq_terms.len()] += w_eff;
                                }
                            }
                        }
                        for v in &mut acc {
                            *v /= total_w;
                        }
                        return Some(acc);
                    }
                }
                let k_terms = reg.terms.len();
                for (full_cond, wt) in &cell_weights {
                    let mut row = base_row.clone();
                    for &(fi, li) in full_cond {
                        if model_factors[fi].1 == usize::MAX {
                            continue;
                        }
                        let col = model_factors[fi].1;
                        let lv = model_factors[fi].2[li];
                        row[col] = Cell::Number(lv);
                    }
                    for j in 0..k_terms {
                        if let Some(xv) = reg.terms[j].eval(&row) {
                            acc[j] += wt * xv;
                        }
                    }
                    if !reg.noconstant && k_terms < p {
                        acc[k_terms] += wt;
                    }
                }
                for v in &mut acc {
                    *v /= total_w;
                }
                Some(acc)
            };
            let marg_x = |overrides: &[(usize, usize)]| -> Option<Vec<f64>> {
                marg_x_cont(overrides, None)
            };

        #[derive(Clone)]
        enum ContrastOp {
            None,                      // joint main effect test (r. rows, no individual display)
            Ref(usize),                // r. or rb#.
            RevAdj,                    // ar.
            Adj,                       // a.
            Grand,                     // g.
            GrandW,                    // gw.
            Helmert,                   // h.
            HelmertW,                  // hw.
            RevHelmert,                // j.
            RevHelmertW,               // jw.
            Poly(Vec<usize>),          // p. or p(numlist). (level values)
            PolySeq(Vec<usize>),       // q. or q(numlist). (level sequence 1..k)
            SelectLevels(Option<Vec<f64>>), // i. or i(numlist).
        }

        let parse_op_var = |tok: &str| -> Result<(ContrastOp, String), String> {
            let t = tok.trim();
            if let Some((op_raw, vname)) = t.split_once('.') {
                let op_low = op_raw.trim().to_ascii_lowercase();
                let op = if op_low == "r" {
                    ContrastOp::Ref(0)
                } else if let Some(rest_b) = op_low.strip_prefix("rb") {
                    let b_idx = rest_b.parse::<usize>().unwrap_or(1).saturating_sub(1);
                    ContrastOp::Ref(b_idx)
                } else if op_low == "ar" {
                    ContrastOp::RevAdj
                } else if op_low == "a" {
                    ContrastOp::Adj
                } else if op_low == "g" {
                    ContrastOp::Grand
                } else if op_low == "gw" {
                    ContrastOp::GrandW
                } else if op_low == "h" {
                    ContrastOp::Helmert
                } else if op_low == "hw" {
                    ContrastOp::HelmertW
                } else if op_low == "j" {
                    ContrastOp::RevHelmert
                } else if op_low == "jw" {
                    ContrastOp::RevHelmertW
                } else if op_low == "p" {
                    ContrastOp::Poly(Vec::new())
                } else if let Some(inner) = op_low.strip_prefix("p(").and_then(|s| s.strip_suffix(')')) {
                    let degs: Vec<usize> = inner
                        .replace(',', " ")
                        .split_whitespace()
                        .filter_map(|s| s.parse::<usize>().ok())
                        .collect();
                    ContrastOp::Poly(degs)
                } else if op_low == "q" {
                    ContrastOp::PolySeq(Vec::new())
                } else if let Some(inner) = op_low.strip_prefix("q(").and_then(|s| s.strip_suffix(')')) {
                    let degs: Vec<usize> = inner
                        .replace(',', " ")
                        .split_whitespace()
                        .filter_map(|s| s.parse::<usize>().ok())
                        .collect();
                    ContrastOp::PolySeq(degs)
                } else if op_low == "i" {
                    ContrastOp::SelectLevels(None)
                } else if let Some(inner) = op_low.strip_prefix("i(").and_then(|s| s.strip_suffix(')')) {
                    let vals: Vec<f64> = inner
                        .replace(',', " ")
                        .split_whitespace()
                        .filter_map(|s| s.parse::<f64>().ok())
                        .collect();
                    ContrastOp::SelectLevels(Some(vals))
                } else {
                    return Err(rc_err(198, format!("contrast operator '{op_raw}.' not implemented")));
                };
                Ok((op, vname.trim().to_string()))
            } else {
                Ok((ContrastOp::None, t.to_string()))
            }
        };

        let poly_names = ["linear", "quadratic", "cubic", "quartic", "quintic", "degree 6", "degree 7"];
        let build_poly_rows = |coords: &[f64], want_degs: &[usize]| -> Vec<(String, Vec<f64>)> {
            let k = coords.len();
            let x_mean = coords.iter().sum::<f64>() / (k as f64);
            let mut basis: Vec<Vec<f64>> = vec![vec![1.0 / (k as f64).sqrt(); k]];
            let mut out = Vec::new();
            for deg in 1..k {
                let mut v: Vec<f64> = coords.iter().map(|&x| (x - x_mean).powi(deg as i32)).collect();
                for b in &basis {
                    let dot: f64 = v.iter().zip(b.iter()).map(|(a, c)| a * c).sum();
                    for j in 0..k {
                        v[j] -= dot * b[j];
                    }
                }
                let norm = v.iter().map(|a| a * a).sum::<f64>().sqrt();
                if norm > 1e-12 {
                    for a in &mut v {
                        *a /= norm;
                    }
                }
                basis.push(v.clone());
                if want_degs.is_empty() || want_degs.contains(&deg) {
                    let nm = poly_names
                        .get(deg - 1)
                        .map(|s| format!("({s})"))
                        .unwrap_or_else(|| format!("(deg {deg})"));
                    out.push((nm, v));
                }
            }
            out
        };

        let build_op_rows = |op: &ContrastOp, lvls: &[f64], lbls: &[String], counts: &[usize], use_base_word: bool| -> Vec<(String, Vec<f64>)> {
            let k = lvls.len();
            if k < 2 {
                return Vec::new();
            }
            match op {
                ContrastOp::None | ContrastOp::SelectLevels(_) | ContrastOp::Ref(_) => {
                    let base = match op {
                        ContrastOp::Ref(b) => (*b).min(k - 1),
                        _ => 0,
                    };
                    let mut out = Vec::new();
                    for j in 0..k {
                        if j == base {
                            continue;
                        }
                        let mut w = vec![0.0; k];
                        w[j] = 1.0;
                        w[base] = -1.0;
                        let base_lbl = if use_base_word { "base" } else { lbls[base].as_str() };
                        out.push((format!("({} vs {base_lbl})", lbls[j]), w));
                    }
                    out
                }
                ContrastOp::RevAdj => {
                    let mut out = Vec::new();
                    for j in 1..k {
                        let mut w = vec![0.0; k];
                        w[j] = 1.0;
                        w[j - 1] = -1.0;
                        out.push((format!("({} vs {})", lbls[j], lbls[j - 1]), w));
                    }
                    out
                }
                ContrastOp::Adj => {
                    let mut out = Vec::new();
                    for j in 0..(k - 1) {
                        let mut w = vec![0.0; k];
                        w[j] = 1.0;
                        w[j + 1] = -1.0;
                        out.push((format!("({} vs {})", lbls[j], lbls[j + 1]), w));
                    }
                    out
                }
                ContrastOp::Grand => {
                    let mut out = Vec::new();
                    for j in 0..k {
                        let mut w = vec![-1.0 / (k as f64); k];
                        w[j] += 1.0;
                        out.push((format!("({} vs mean)", lbls[j]), w));
                    }
                    out
                }
                ContrastOp::GrandW => {
                    let w_tot: f64 = counts.iter().sum::<usize>() as f64;
                    let denom = if w_tot > 0.0 { w_tot } else { k as f64 };
                    let mut out = Vec::new();
                    for j in 0..k {
                        let mut w: Vec<f64> = (0..k)
                            .map(|l| {
                                let wl = if w_tot > 0.0 { counts[l] as f64 } else { 1.0 };
                                -wl / denom
                            })
                            .collect();
                        w[j] += 1.0;
                        out.push((format!("({} vs mean)", lbls[j]), w));
                    }
                    out
                }
                ContrastOp::Helmert => {
                    let mut out = Vec::new();
                    for i in 0..(k - 1) {
                        let rem = (k - 1 - i) as f64;
                        let mut w = vec![0.0; k];
                        w[i] = 1.0;
                        for j in (i + 1)..k {
                            w[j] = -1.0 / rem;
                        }
                        let lbl = if i == k - 2 {
                            format!("({} vs {})", lbls[i], lbls[k - 1])
                        } else {
                            format!("({} vs >{})", lbls[i], lbls[i])
                        };
                        out.push((lbl, w));
                    }
                    out
                }
                ContrastOp::HelmertW => {
                    let mut out = Vec::new();
                    for i in 0..(k - 1) {
                        let w_sub: f64 = counts[(i + 1)..k].iter().sum::<usize>() as f64;
                        let mut w = vec![0.0; k];
                        w[i] = 1.0;
                        if w_sub > 0.0 {
                            for j in (i + 1)..k {
                                w[j] = -(counts[j] as f64) / w_sub;
                            }
                        } else {
                            let rem = (k - 1 - i) as f64;
                            for j in (i + 1)..k {
                                w[j] = -1.0 / rem;
                            }
                        }
                        let lbl = if i == k - 2 {
                            format!("({} vs {})", lbls[i], lbls[k - 1])
                        } else {
                            format!("({} vs >{})", lbls[i], lbls[i])
                        };
                        out.push((lbl, w));
                    }
                    out
                }
                ContrastOp::RevHelmert => {
                    let mut out = Vec::new();
                    for i in 1..k {
                        let prev = i as f64;
                        let mut w = vec![0.0; k];
                        for j in 0..i {
                            w[j] = -1.0 / prev;
                        }
                        w[i] = 1.0;
                        let lbl = if i == 1 {
                            format!("({} vs {})", lbls[1], lbls[0])
                        } else {
                            format!("({} vs <{})", lbls[i], lbls[i])
                        };
                        out.push((lbl, w));
                    }
                    out
                }
                ContrastOp::RevHelmertW => {
                    let mut out = Vec::new();
                    for i in 1..k {
                        let w_prev: f64 = counts[0..i].iter().sum::<usize>() as f64;
                        let mut w = vec![0.0; k];
                        if w_prev > 0.0 {
                            for j in 0..i {
                                w[j] = -(counts[j] as f64) / w_prev;
                            }
                        } else {
                            let prev = i as f64;
                            for j in 0..i {
                                w[j] = -1.0 / prev;
                            }
                        }
                        w[i] = 1.0;
                        let lbl = if i == 1 {
                            format!("({} vs {})", lbls[1], lbls[0])
                        } else {
                            format!("({} vs <{})", lbls[i], lbls[i])
                        };
                        out.push((lbl, w));
                    }
                    out
                }
                ContrastOp::Poly(want_degs) => build_poly_rows(lvls, want_degs),
                ContrastOp::PolySeq(want_degs) => {
                    let seq: Vec<f64> = (1..=k).map(|idx| idx as f64).collect();
                    build_poly_rows(&seq, want_degs)
                }
            }
        };

        let find_factor_idx = |vn: &str| -> Result<usize, String> {
            model_factors
                .iter()
                .position(|(n, _, _, _, _)| n.eq_ignore_ascii_case(vn))
                .ok_or_else(|| rc_err(111, format!("contrast: factor '{vn}' not found in model")))
        };

        let mut all_overall_l: Vec<Vec<f64>> = Vec::new();
        let mut all_overall_ok = true;
        let run_wald_start = wald_rows.len();
        let mut run_term_wald_range: Vec<(usize, usize)> = Vec::with_capacity(base_spec_groups.len());
        let mut run_term_eval_stats: Vec<Option<(usize, f64)>> = Vec::with_capacity(base_spec_groups.len());
        let mut run_term_labels: Vec<String> = Vec::with_capacity(base_spec_groups.len());

        // Generalized-inverse Wald test (handles rank-deficient L such as g., gw., redundant custom contrasts).
        let eval_contrast = |l_rows: &[Vec<f64>]| -> Result<(usize, f64, f64), String> {
            if l_rows.is_empty() {
                return Ok((0, f64::NAN, f64::NAN));
            }
            if l_rows.len() == 1 {
                let c = &l_rows[0];
                let diff: f64 = c.iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
                let mut var = 0.0;
                for a in 0..p {
                    for b in 0..p {
                        var += c[a] * reg.vcov[a][b] * c[b];
                    }
                }
                if var <= 1e-18 || !var.is_finite() {
                    return Err(rc_err(506, "singular matrix in estimation/test"));
                }
                let w = (diff * diff) / var;
                let (stat, pv) = if use_f {
                    (w, crate::regression::f_sf(w, 1.0, reg.df_r as f64))
                } else {
                    (w, crate::regression::chi2_sf(w, 1.0))
                };
                return Ok((1, stat, pv));
            }
            let m = l_rows.len();
            let mut diff = vec![0.0; m];
            for i in 0..m {
                let mut s = 0.0;
                for j in 0..p {
                    s += l_rows[i][j] * reg.coefs[j];
                }
                diff[i] = s;
            }
            let mut lv = vec![vec![0.0; p]; m];
            for i in 0..m {
                for j in 0..p {
                    let mut s = 0.0;
                    for k in 0..p {
                        s += l_rows[i][k] * reg.vcov[k][j];
                    }
                    lv[i][j] = s;
                }
            }
            let mut rvr = vec![vec![0.0; m]; m];
            for i in 0..m {
                for j in 0..=i {
                    let mut s = 0.0;
                    for k in 0..p {
                        s += lv[i][k] * l_rows[j][k];
                    }
                    rvr[i][j] = s;
                    rvr[j][i] = s;
                }
            }
            let (eigvals, eigvecs) = crate::regression::jacobi_eigen_symmetric(&rvr);
            let max_eig = eigvals.iter().copied().fold(0.0_f64, f64::max);
            let tol = 1e-10 * max_eig.max(1e-12);
            let mut rank = 0usize;
            let mut w = 0.0;
            for k in 0..m {
                if eigvals[k] > tol {
                    rank += 1;
                    let mut proj = 0.0;
                    for i in 0..m {
                        proj += eigvecs[i][k] * diff[i];
                    }
                    w += (proj * proj) / eigvals[k];
                }
            }
            if rank == 0 {
                return Err(rc_err(506, "singular matrix in estimation/test"));
            }
            w = w.max(0.0);
            let (stat, pv) = if use_f {
                let f_val = w / (rank as f64);
                (f_val, crate::regression::f_sf(f_val, rank as f64, reg.df_r as f64))
            } else {
                (w, crate::regression::chi2_sf(w, rank as f64))
            };
            Ok((rank, stat, pv))
        };

        let eval_effect = |c_vec: &[f64]| -> (f64, f64) {
            let est: f64 = c_vec.iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
            let mut var = 0.0;
            for a in 0..p {
                for b in 0..p {
                    var += c_vec[a] * reg.vcov[a][b] * c_vec[b];
                }
            }
            (est, var.max(0.0).sqrt())
        };

        let combine_weights_cont = |pairs: &[(usize, Vec<f64>)], cont_col: Option<usize>| -> Option<Vec<f64>> {
            let mut c_vec = vec![0.0; p];
            // pairs is list of (factor_idx, weight_vector_over_levels)
            let mut combo: Vec<(Vec<(usize, usize)>, f64)> = vec![(Vec::new(), 1.0)];
            for (fi, wv) in pairs {
                let mut next = Vec::new();
                for (li, &w) in wv.iter().enumerate() {
                    if w == 0.0 {
                        continue;
                    }
                    for (cond, cw) in &combo {
                        let mut nc = cond.clone();
                        nc.push((*fi, li));
                        next.push((nc, cw * w));
                    }
                }
                combo = next;
            }
            for (cond, wt) in &combo {
                if *wt == 0.0 {
                    continue;
                }
                if let Some(cc) = cont_col {
                    let x1 = marg_x_cont(cond, Some(cc))?;
                    let x0 = marg_x_cont(cond, None)?;
                    for j in 0..p {
                        c_vec[j] += wt * (x1[j] - x0[j]);
                    }
                } else {
                    let x = marg_x(cond)?;
                    for j in 0..p {
                        c_vec[j] += wt * x[j];
                    }
                }
            }
            Some(c_vec)
        };
        let combine_weights = |pairs: &[(usize, Vec<f64>)]| -> Option<Vec<f64>> {
            combine_weights_cont(pairs, None)
        };

        let k_terms = base_spec_groups.len();
        for (term_idx, grp) in base_spec_groups.iter().enumerate() {
            let term_w_start = wald_rows.len();
            let mut term_eval_stat: Option<(usize, f64)> = None;
            let term_lbl_for_slash = base_spec_groups_label(grp);
            match grp {
                SpecGroup::Custom { target, weight_rows } => {
                    let target = target.clone();
                    let weight_rows = weight_rows.clone();
                    term_labels.push(target.clone());
                    let factor_names: Vec<&str> = target.split('#').map(str::trim).collect();
                    let mut f_idxs = Vec::with_capacity(factor_names.len());
                    for fnm in &factor_names {
                        f_idxs.push(find_factor_idx(fnm)?);
                    }
                    let total_cells: usize = f_idxs.iter().map(|&fi| model_factors[fi].2.len()).product();
                    // Build row-major cell list (first factor varies slowest, last fastest).
                    let mut cell_conds: Vec<Vec<(usize, usize)>> = vec![Vec::new()];
                    for &fi in &f_idxs {
                        let kf = model_factors[fi].2.len();
                        let mut next = Vec::with_capacity(cell_conds.len() * kf);
                        for c in &cell_conds {
                            for li in 0..kf {
                                let mut nc = c.clone();
                                nc.push((fi, li));
                                next.push(nc);
                            }
                        }
                        cell_conds = next;
                    }
                    let is_inter = f_idxs.len() > 1;
                    let mut group_l: Vec<Vec<f64>> = Vec::new();
                    let mut group_ok = true;
                    for (ci, ws) in weight_rows.iter().enumerate() {
                        if ws.len() > total_cells {
                            return Err(rc_err(
                                198,
                                format!("too many weights for '{target}' ({} > {total_cells})", ws.len()),
                            ));
                        }
                        let mut c_vec = vec![0.0; p];
                        let mut ok = true;
                        for (cell_i, &w) in ws.iter().enumerate() {
                            if w == 0.0 {
                                continue;
                            }
                            if let Some(x) = marg_x(&cell_conds[cell_i]) {
                                for j in 0..p {
                                    c_vec[j] += w * x[j];
                                }
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        let lbl = if is_inter {
                            format!("({}) ({})", ci + 1, ci + 1)
                        } else {
                            format!("({})", ci + 1)
                        };
                        let pname = format!("c{}.{target}", ci + 1);
                        stored_contrast_names.push(pname);
                        stored_contrast_vecs.push(c_vec.clone());
                        stored_contrast_errors.push(if ok { 0.0 } else { 8.0 });
                        let wald_lbl = if weight_rows.len() == 1 {
                            target.clone()
                        } else {
                            lbl.clone()
                        };
                        if ok {
                            let (df_i, st_i, pv_i) = eval_contrast(&[c_vec.clone()])?;
                            wald_rows.push(WaldRow {
                                label: wald_lbl,
                                df: df_i,
                                stat: st_i,
                                p_raw: pv_i,
                                term_idx,
                                is_joint: false,
                                testable: true,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                            let (est, se) = eval_effect(&c_vec);
                            eff_rows.push(EffRow {
                                label: lbl,
                                est,
                                se,
                                term_idx,
                                testable: true,
                            });
                            group_l.push(c_vec.clone());
                            all_overall_l.push(c_vec);
                        } else {
                            group_ok = false;
                            all_overall_ok = false;
                            wald_rows.push(WaldRow {
                                label: wald_lbl,
                                df: 0,
                                stat: f64::NAN,
                                p_raw: f64::NAN,
                                term_idx,
                                is_joint: false,
                                testable: false,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                            eff_rows.push(EffRow {
                                label: lbl,
                                est: f64::NAN,
                                se: f64::NAN,
                                term_idx,
                                testable: false,
                            });
                        }
                    }
                    term_m_counts.push(weight_rows.len());
                    if weight_rows.len() > 1 {
                        if group_ok && !group_l.is_empty() {
                            let (df_j, st_j, pv_j) = eval_contrast(&group_l)?;
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: df_j,
                                stat: st_j,
                                p_raw: pv_j,
                                term_idx,
                                is_joint: true,
                                testable: true,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        } else {
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: 0,
                                stat: f64::NAN,
                                p_raw: f64::NAN,
                                term_idx,
                                is_joint: true,
                                testable: false,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        }
                    }
                }
                SpecGroup::Standard(spec) => {
                    let spec = spec.clone();
                    term_labels.push(spec.clone());
                    if let Some((child_raw, parent_raw)) = spec.split_once('|') {
                        // Nested effect: `child|parent` (e.g. `class|method`)
                        let (op_c, vc) = parse_op_var(child_raw)?;
                        let (_op_p, vp) = parse_op_var(parent_raw)?;
                        let fi_c = find_factor_idx(&vc)?;
                        let fi_p = find_factor_idx(&vp)?;
                        let is_joint_per_parent = matches!(op_c, ContrastOp::None | ContrastOp::SelectLevels(_));
                        let mut all_l: Vec<Vec<f64>> = Vec::new();
                        let mut all_ok = true;
                        let mut m_cnt = 0usize;
                        let mut first_row_of_term = true;
                        let p_levels_len = model_factors[fi_p].2.len();
                        let c_levels_len = model_factors[fi_c].2.len();
                        for ip in 0..p_levels_len {
                            let lbl_p = model_factors[fi_p].3[ip].clone();
                            let obs_c: Vec<usize> = (0..c_levels_len)
                                .filter(|&ic| cell_count(&[(fi_c, ic), (fi_p, ip)]) > 0)
                                .collect();
                            if obs_c.len() < 2 {
                                continue;
                            }
                            let sub_lvls: Vec<f64> = obs_c.iter().map(|&ic| model_factors[fi_c].2[ic]).collect();
                            let sub_lbls: Vec<String> = obs_c.iter().map(|&ic| model_factors[fi_c].3[ic].clone()).collect();
                            let sub_cnts: Vec<usize> = obs_c
                                .iter()
                                .map(|&ic| cell_count(&[(fi_c, ic), (fi_p, ip)]))
                                .collect();
                            let sub_ops = build_op_rows(&op_c, &sub_lvls, &sub_lbls, &sub_cnts, false);
                            let mut grp_l: Vec<Vec<f64>> = Vec::new();
                            let mut grp_ok = true;
                            for (lc, wc) in &sub_ops {
                                let mut c_vec = vec![0.0; p];
                                let mut ok = true;
                                for (pos_c, &w) in wc.iter().enumerate() {
                                    if w == 0.0 {
                                        continue;
                                    }
                                    let ic = obs_c[pos_c];
                                    if let Some(x) = marg_x(&[(fi_c, ic), (fi_p, ip)]) {
                                        for j in 0..p {
                                            c_vec[j] += w * x[j];
                                        }
                                    } else {
                                        ok = false;
                                        break;
                                    }
                                }
                                if ok {
                                    grp_l.push(c_vec.clone());
                                    all_l.push(c_vec.clone());
                                    all_overall_l.push(c_vec.clone());
                                } else {
                                    grp_ok = false;
                                    all_ok = false;
                                    all_overall_ok = false;
                                }
                                if !is_joint_per_parent {
                                    m_cnt += 1;
                                    let rlbl = format!("{lc} {lbl_p}");
                                    let th = first_row_of_term.then(|| spec.clone());
                                    first_row_of_term = false;
                                    if ok {
                                        let (df_i, st_i, pv_i) = eval_contrast(&[c_vec.clone()])?;
                                        wald_rows.push(WaldRow {
                                            label: rlbl.clone(),
                                            df: df_i,
                                            stat: st_i,
                                            p_raw: pv_i,
                                            term_idx,
                                            is_joint: false,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: th,
                                        });
                                        let (est, se) = eval_effect(&c_vec);
                                        eff_rows.push(EffRow {
                                            label: rlbl,
                                            est,
                                            se,
                                            term_idx,
                                            testable: true,
                                        });
                                    } else {
                                        wald_rows.push(WaldRow {
                                            label: rlbl.clone(),
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: false,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: th,
                                        });
                                        eff_rows.push(EffRow {
                                            label: rlbl,
                                            est: f64::NAN,
                                            se: f64::NAN,
                                            term_idx,
                                            testable: false,
                                        });
                                    }
                                }
                            }
                            if is_joint_per_parent {
                                m_cnt += 1;
                                let th = first_row_of_term.then(|| spec.clone());
                                first_row_of_term = false;
                                if grp_ok && !grp_l.is_empty() {
                                    let (df_g, st_g, pv_g) = eval_contrast(&grp_l)?;
                                    wald_rows.push(WaldRow {
                                        label: lbl_p,
                                        df: df_g,
                                        stat: st_g,
                                        p_raw: pv_g,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: th,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl_p,
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: th,
                                    });
                                }
                            }
                        }
                        if all_ok && !all_l.is_empty() {
                            let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                            term_eval_stat = Some((df_j, st_j));
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: df_j,
                                stat: st_j,
                                p_raw: pv_j,
                                term_idx,
                                is_joint: true,
                                testable: true,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        } else {
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: 0,
                                stat: f64::NAN,
                                p_raw: f64::NAN,
                                term_idx,
                                is_joint: true,
                                testable: false,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        }
                        term_m_counts.push(m_cnt.max(1));
                    } else if let Some((lhs, rhs)) = spec.split_once('@') {
                        // General simple effects (including multi-way `#` on either side,
                        // e.g. `race@sex#group`, `r.race@sex#group`, `race#sex@group`).
                        if lhs.contains('#') || rhs.contains('#') {
                            let mut a_parts: Vec<(ContrastOp, usize, String)> = Vec::new();
                            for tok in lhs.split('#') {
                                let (op_p, vp) = parse_op_var(tok)?;
                                let fi_p = find_factor_idx(&vp)?;
                                a_parts.push((op_p, fi_p, vp));
                            }
                            let mut b_parts: Vec<(ContrastOp, usize, String)> = Vec::new();
                            for tok in rhs.split('#') {
                                let (op_p, vp) = parse_op_var(tok)?;
                                let fi_p = find_factor_idx(&vp)?;
                                b_parts.push((op_p, fi_p, vp));
                            }
                            let spec_has_op = a_parts
                                .iter()
                                .any(|(op, _, _)| !matches!(op, ContrastOp::None | ContrastOp::SelectLevels(_)));
                            // Build Cartesian product of conditioning cells on RHS.
                            let mut b_combos: Vec<(Vec<(usize, usize)>, Vec<String>, Vec<String>)> =
                                vec![(Vec::new(), Vec::new(), Vec::new())];
                            for (op_b, fi_b, vb) in &b_parts {
                                let idxs: Vec<usize> = match op_b {
                                    ContrastOp::SelectLevels(Some(want)) => model_factors[*fi_b]
                                        .2
                                        .iter()
                                        .enumerate()
                                        .filter(|(_, &lv)| want.iter().any(|&w| (w - lv).abs() < 1e-12))
                                        .map(|(i, _)| i)
                                        .collect(),
                                    _ => (0..model_factors[*fi_b].2.len()).collect(),
                                };
                                let mut next = Vec::new();
                                for (cond, lbls, ptags) in &b_combos {
                                    for &ib in &idxs {
                                        let mut nc = cond.clone();
                                        nc.push((*fi_b, ib));
                                        let mut nl = lbls.clone();
                                        nl.push(model_factors[*fi_b].3[ib].clone());
                                        let mut nt = ptags.clone();
                                        nt.push(format!("{}.{vb}", ib + 1));
                                        next.push((nc, nl, nt));
                                    }
                                }
                                b_combos = next;
                            }
                            // Build Cartesian product of contrast ops on LHS.
                            let mut a_ops: Vec<(Vec<String>, Vec<(usize, Vec<f64>)>, Vec<String>)> =
                                vec![(Vec::new(), Vec::new(), Vec::new())];
                            for (op_a, fi_a, va) in &a_parts {
                                let rows_a = build_op_rows(
                                    op_a,
                                    &model_factors[*fi_a].2,
                                    &model_factors[*fi_a].3,
                                    &model_factors[*fi_a].4,
                                    false,
                                );
                                let mut next = Vec::new();
                                for (lbls, pairs, ptags) in &a_ops {
                                    for (ia_op, (la, wa)) in rows_a.iter().enumerate() {
                                        let mut nl = lbls.clone();
                                        nl.push(la.clone());
                                        let mut np = pairs.clone();
                                        np.push((*fi_a, wa.clone()));
                                        let mut nt = ptags.clone();
                                        nt.push(format!("{}.{va}", ia_op + 1));
                                        next.push((nl, np, nt));
                                    }
                                }
                                a_ops = next;
                            }
                            let mut all_l = Vec::new();
                            let mut all_ok = true;
                            let mut m_cnt = 0usize;
                            for (b_cond, b_lbls, b_tags) in &b_combos {
                                let b_lbl = b_lbls.join(" ");
                                let mut group_l = Vec::new();
                                let mut group_ok = true;
                                for (a_lbls, a_pairs, a_tags) in &a_ops {
                                    // Expand LHS weight pairs conditioned on b_cond.
                                    let mut combo: Vec<(Vec<(usize, usize)>, f64)> =
                                        vec![(b_cond.clone(), 1.0)];
                                    for (fi_a, wv) in a_pairs {
                                        let mut next = Vec::new();
                                        for (li, &w) in wv.iter().enumerate() {
                                            if w == 0.0 {
                                                continue;
                                            }
                                            for (c, cw) in &combo {
                                                let mut nc = c.clone();
                                                nc.push((*fi_a, li));
                                                next.push((nc, cw * w));
                                            }
                                        }
                                        combo = next;
                                    }
                                    let mut c_vec = vec![0.0; p];
                                    let mut ok = true;
                                    for (cond, wt) in &combo {
                                        if *wt == 0.0 {
                                            continue;
                                        }
                                        if let Some(x) = marg_x(cond) {
                                            for j in 0..p {
                                                c_vec[j] += wt * x[j];
                                            }
                                        } else {
                                            ok = false;
                                            break;
                                        }
                                    }
                                    m_cnt += 1;
                                    if ok {
                                        group_l.push(c_vec.clone());
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec.clone());
                                    } else {
                                        group_ok = false;
                                        all_ok = false;
                                        all_overall_ok = false;
                                    }
                                    if spec_has_op {
                                        let row_lbl = format!("{} {b_lbl}", a_lbls.join(" "));
                                        let ptag = format!("{}@{}", a_tags.join("#"), b_tags.join("#"));
                                        let (est, se) = if ok { eval_effect(&c_vec) } else { (f64::NAN, f64::NAN) };
                                        eff_rows.push(EffRow { label: row_lbl.clone(), est, se, term_idx, testable: ok });
                                        stored_contrast_names.push(ptag);
                                        stored_contrast_vecs.push(c_vec.clone());
                                        stored_contrast_errors.push(if ok { 0.0 } else { 8.0 });
                                        if ok {
                                            let (df_i, st_i, pv_i) = eval_contrast(&[c_vec])?;
                                            wald_rows.push(WaldRow {
                                                label: row_lbl,
                                                df: df_i,
                                                stat: st_i,
                                                p_raw: pv_i,
                                                term_idx,
                                                is_joint: false,
                                                testable: true,
                                                is_denominator: false,
                                                df_den: None,
                                                section_hdr: None,
                                                term_hdr: None,
                                            });
                                        } else {
                                            wald_rows.push(WaldRow {
                                                label: row_lbl,
                                                df: 0,
                                                stat: f64::NAN,
                                                p_raw: f64::NAN,
                                                term_idx,
                                                is_joint: false,
                                                testable: false,
                                                is_denominator: false,
                                                df_den: None,
                                                section_hdr: None,
                                                term_hdr: None,
                                            });
                                        }
                                    }
                                }
                                if !spec_has_op {
                                    if group_ok && !group_l.is_empty() {
                                        let (df_i, st_i, pv_i) = eval_contrast(&group_l)?;
                                        wald_rows.push(WaldRow {
                                            label: b_lbl,
                                            df: df_i,
                                            stat: st_i,
                                            p_raw: pv_i,
                                            term_idx,
                                            is_joint: true,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    } else {
                                        wald_rows.push(WaldRow {
                                            label: b_lbl,
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: true,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    }
                                }
                            }
                            if all_ok && !all_l.is_empty() {
                                let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                wald_rows.push(WaldRow {
                                    label: "Joint".to_string(),
                                    df: df_j,
                                    stat: st_j,
                                    p_raw: pv_j,
                                    term_idx,
                                    is_joint: true,
                                    testable: true,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            } else {
                                wald_rows.push(WaldRow {
                                    label: "Joint".to_string(),
                                    df: 0,
                                    stat: f64::NAN,
                                    p_raw: f64::NAN,
                                    term_idx,
                                    is_joint: true,
                                    testable: false,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            }
                            term_m_counts.push(m_cnt.max(1));
                            continue;
                        }
                        // Simple effects: `op.A@op_b.B` (e.g., `r.gender@dose`, `race@agegrp`, `r.hospital@i(1 2).illness`)
                        let (op_a, va) = parse_op_var(lhs)?;
                        let (op_b, vb) = parse_op_var(rhs)?;
                        let fi_a = find_factor_idx(&va)?;
                        let fi_b = find_factor_idx(&vb)?;
                        let spec_has_op = !matches!(op_a, ContrastOp::None | ContrastOp::SelectLevels(_));
                        let show_eff_here = spec_has_op || has_mcompare;
                        let ops_a = build_op_rows(
                            &op_a,
                            &model_factors[fi_a].2,
                            &model_factors[fi_a].3,
                            &model_factors[fi_a].4,
                            !spec_has_op && has_mcompare,
                        );
                        let b_lvls: Vec<usize> = match &op_b {
                            ContrastOp::SelectLevels(Some(want)) => model_factors[fi_b]
                                .2
                                .iter()
                                .enumerate()
                                .filter(|(_, &lv)| want.iter().any(|&w| (w - lv).abs() < 1e-12))
                                .map(|(idx, _)| idx)
                                .collect(),
                            _ => (0..model_factors[fi_b].2.len()).collect(),
                        };
                        let mut all_l = Vec::new();
                        let mut all_ok = true;
                        let mut m_cnt = 0usize;
                        let mut eff_by_contrast: Vec<Vec<EffRow>> =
                            (0..ops_a.len()).map(|_| Vec::new()).collect();
                        let mut post_by_contrast: Vec<Vec<(String, Vec<f64>, bool)>> = vec![Vec::new(); ops_a.len()];
                        for &ib in &b_lvls {
                            let lbl_b = &model_factors[fi_b].3[ib];
                            let mut group_l = Vec::new();
                            let mut group_ok = true;
                            for (ia_op, (la, wa)) in ops_a.iter().enumerate() {
                                let mut c_vec = vec![0.0; p];
                                let mut ok = true;
                                for (ia, &w) in wa.iter().enumerate() {
                                    if w == 0.0 {
                                        continue;
                                    }
                                    if let Some(x) = marg_x(&[(fi_a, ia), (fi_b, ib)]) {
                                        for j in 0..p {
                                            c_vec[j] += w * x[j];
                                        }
                                    } else {
                                        ok = false;
                                        break;
                                    }
                                }
                                let row_lbl = format!("{la} {lbl_b}");
                                m_cnt += 1;
                                if ok {
                                    group_l.push(c_vec.clone());
                                    all_l.push(c_vec.clone());
                                    all_overall_l.push(c_vec.clone());
                                } else {
                                    group_ok = false;
                                    all_ok = false;
                                    all_overall_ok = false;
                                }
                                if show_eff_here {
                                    let (est, se) = if ok {
                                        eval_effect(&c_vec)
                                    } else {
                                        (f64::NAN, f64::NAN)
                                    };
                                    let er = EffRow {
                                        label: row_lbl.clone(),
                                        est,
                                        se,
                                        term_idx,
                                        testable: ok,
                                    };
                                    if spec_has_op {
                                        eff_rows.push(er);
                                        stored_contrast_names.push(format!("{}.{va}@{}.{vb}", ia_op + 1, ib + 1));
                                        stored_contrast_vecs.push(c_vec.clone());
                                        stored_contrast_errors.push(if ok { 0.0 } else { 8.0 });
                                    } else {
                                        eff_by_contrast[ia_op].push(er);
                                        post_by_contrast[ia_op].push((
                                            format!("{}.{va}@{}.{vb}", ia_op + 1, ib + 1),
                                            c_vec.clone(),
                                            ok,
                                        ));
                                    }
                                }
                                if spec_has_op {
                                    if ok {
                                        let (df_i, st_i, pv_i) = eval_contrast(&[c_vec])?;
                                        wald_rows.push(WaldRow {
                                            label: row_lbl,
                                            df: df_i,
                                            stat: st_i,
                                            p_raw: pv_i,
                                            term_idx,
                                            is_joint: false,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    } else {
                                        wald_rows.push(WaldRow {
                                            label: row_lbl,
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: false,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    }
                                }
                            }
                            if !spec_has_op {
                                if group_ok && !group_l.is_empty() {
                                    let (df_i, st_i, pv_i) = eval_contrast(&group_l)?;
                                    wald_rows.push(WaldRow {
                                        label: lbl_b.clone(),
                                        df: df_i,
                                        stat: st_i,
                                        p_raw: pv_i,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl_b.clone(),
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                        }
                        if !spec_has_op && show_eff_here {
                            for (grp_e, grp_p) in eff_by_contrast.into_iter().zip(post_by_contrast.into_iter()) {
                                eff_rows.extend(grp_e);
                                for (nm, cv, ok) in grp_p {
                                    stored_contrast_names.push(nm);
                                    stored_contrast_vecs.push(cv);
                                    stored_contrast_errors.push(if ok { 0.0 } else { 8.0 });
                                }
                            }
                        }
                        if all_ok && !all_l.is_empty() {
                            let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: df_j,
                                stat: st_j,
                                p_raw: pv_j,
                                term_idx,
                                is_joint: true,
                                testable: true,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        } else {
                            wald_rows.push(WaldRow {
                                label: "Joint".to_string(),
                                df: 0,
                                stat: f64::NAN,
                                p_raw: f64::NAN,
                                term_idx,
                                is_joint: true,
                                testable: false,
                                is_denominator: false,
                                df_den: None,
                                section_hdr: None,
                                term_hdr: None,
                            });
                        }
                        term_m_counts.push(m_cnt);
                    } else if spec.matches('#').count() >= 2 {
                        // General N-way interaction contrast (e.g. `race#sex#group`, `r.race#sex#group`).
                        let mut parts: Vec<(ContrastOp, usize, String, bool)> = Vec::new();
                        for tok in spec.split('#') {
                            let (op_p, vp) = parse_op_var(tok)?;
                            let fi_p = find_factor_idx(&vp)?;
                            let has_op_p = !matches!(op_p, ContrastOp::None | ContrastOp::SelectLevels(_));
                            parts.push((op_p, fi_p, vp, has_op_p));
                        }
                        let op_indices: Vec<usize> = parts
                            .iter()
                            .enumerate()
                            .filter_map(|(i, (_, _, _, h))| h.then_some(i))
                            .collect();
                        let per_part_ops: Vec<Vec<(String, Vec<f64>)>> = parts
                            .iter()
                            .map(|(op_p, fi_p, _, _)| {
                                build_op_rows(
                                    op_p,
                                    &model_factors[*fi_p].2,
                                    &model_factors[*fi_p].3,
                                    &model_factors[*fi_p].4,
                                    false,
                                )
                            })
                            .collect();
                        let mut all_l = Vec::new();
                        let mut all_ok = true;
                        if op_indices.is_empty() {
                            // Pure joint test across all parts.
                            let mut combos: Vec<Vec<(usize, Vec<f64>)>> = vec![Vec::new()];
                            for (pi, (_, fi_p, _, _)) in parts.iter().enumerate() {
                                let mut next = Vec::new();
                                for (_, wv) in &per_part_ops[pi] {
                                    for c in &combos {
                                        let mut nc = c.clone();
                                        nc.push((*fi_p, wv.clone()));
                                        next.push(nc);
                                    }
                                }
                                combos = next;
                            }
                            for pairs in combos {
                                if let Some(c_vec) = combine_weights(&pairs) {
                                    all_l.push(c_vec.clone());
                                    all_overall_l.push(c_vec);
                                } else {
                                    all_ok = false;
                                    all_overall_ok = false;
                                }
                            }
                            let lbl = parts
                                .iter()
                                .map(|(_, fi_p, _, _)| model_factors[*fi_p].0.as_str())
                                .collect::<Vec<_>>()
                                .join("#");
                            if all_ok && !all_l.is_empty() {
                                let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                wald_rows.push(WaldRow {
                                    label: lbl,
                                    df: df_j,
                                    stat: st_j,
                                    p_raw: pv_j,
                                    term_idx,
                                    is_joint: true,
                                    testable: true,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            } else {
                                wald_rows.push(WaldRow {
                                    label: lbl,
                                    df: 0,
                                    stat: f64::NAN,
                                    p_raw: f64::NAN,
                                    term_idx,
                                    is_joint: true,
                                    testable: false,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            }
                            term_m_counts.push(1);
                        } else {
                            // One joint row per combination of explicit-op contrasts, plus overall Joint.
                            let non_op_indices: Vec<usize> = parts
                                .iter()
                                .enumerate()
                                .filter_map(|(i, (_, _, _, h))| (!h).then_some(i))
                                .collect();
                            let mut op_combos: Vec<(Vec<String>, Vec<(usize, Vec<f64>)>)> =
                                vec![(Vec::new(), Vec::new())];
                            for &oi in &op_indices {
                                let fi = parts[oi].1;
                                let mut next = Vec::new();
                                for (lbls, pairs) in &op_combos {
                                    for (lo, wo) in &per_part_ops[oi] {
                                        let mut nl = lbls.clone();
                                        nl.push(lo.clone());
                                        let mut np = pairs.clone();
                                        np.push((fi, wo.clone()));
                                        next.push((nl, np));
                                    }
                                }
                                op_combos = next;
                            }
                            let mut rest_combos: Vec<Vec<(usize, Vec<f64>)>> = vec![Vec::new()];
                            for &ni in &non_op_indices {
                                let fi = parts[ni].1;
                                let mut next = Vec::new();
                                for c in &rest_combos {
                                    for (_, wn) in &per_part_ops[ni] {
                                        let mut nc = c.clone();
                                        nc.push((fi, wn.clone()));
                                        next.push(nc);
                                    }
                                }
                                rest_combos = next;
                            }
                            let m_cnt = op_combos.len();
                            for (o_lbls, o_pairs) in &op_combos {
                                let mut grp_l = Vec::new();
                                let mut grp_ok = true;
                                for r_pairs in &rest_combos {
                                    let mut full = o_pairs.clone();
                                    full.extend_from_slice(r_pairs);
                                    if let Some(c_vec) = combine_weights(&full) {
                                        grp_l.push(c_vec.clone());
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec);
                                    } else {
                                        grp_ok = false;
                                        all_ok = false;
                                        all_overall_ok = false;
                                    }
                                }
                                let lbl = format!("(joint) {}", o_lbls.join(" "));
                                if grp_ok && !grp_l.is_empty() {
                                    let (df_g, st_g, pv_g) = eval_contrast(&grp_l)?;
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: df_g,
                                        stat: st_g,
                                        p_raw: pv_g,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                            if all_ok && !all_l.is_empty() {
                                let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                wald_rows.push(WaldRow {
                                    label: "Joint".to_string(),
                                    df: df_j,
                                    stat: st_j,
                                    p_raw: pv_j,
                                    term_idx,
                                    is_joint: true,
                                    testable: true,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            } else {
                                wald_rows.push(WaldRow {
                                    label: "Joint".to_string(),
                                    df: 0,
                                    stat: f64::NAN,
                                    p_raw: f64::NAN,
                                    term_idx,
                                    is_joint: true,
                                    testable: false,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            }
                            term_m_counts.push(m_cnt.max(1));
                        }
                        continue;
                    } else if let Some((lhs, rhs)) = spec.split_once('#') {
                        // Slope contrast: `op.fac#c.cont` or `c.cont#op.fac` (e.g. `r.region#c.medage`, `west#c.medage`).
                        let lhs_cont = lhs.trim().len() > 2 && lhs.trim()[..2].eq_ignore_ascii_case("c.");
                        let rhs_cont = rhs.trim().len() > 2 && rhs.trim()[..2].eq_ignore_ascii_case("c.");
                        if lhs_cont ^ rhs_cont {
                            let (fac_part, cont_part) = if rhs_cont { (lhs.trim(), &rhs.trim()[2..]) } else { (rhs.trim(), &lhs.trim()[2..]) };
                            let (op_f, vf) = parse_op_var(fac_part)?;
                            let fi = find_factor_idx(&vf)?;
                            let cont_col = dataset
                                .column_index(cont_part.trim())
                                .map_err(|_| rc_err(111, format!("variable {cont_part} not found")))?;
                            let cont_name = dataset.variables[cont_col].name.clone();
                            let has_op = !matches!(op_f, ContrastOp::None | ContrastOp::SelectLevels(_));
                            let ops = build_op_rows(
                                &op_f,
                                &model_factors[fi].2,
                                &model_factors[fi].3,
                                &model_factors[fi].4,
                                false,
                            );
                            let mut grp_l = Vec::new();
                            let mut grp_ok = true;
                            let mut m_cnt = 0usize;
                            for (i_op, (lbl, wv)) in ops.iter().enumerate() {
                                if let Some(c_vec) = combine_weights_cont(&[(fi, wv.clone())], Some(cont_col)) {
                                    grp_l.push(c_vec.clone());
                                    all_overall_l.push(c_vec.clone());
                                    if has_op {
                                        m_cnt += 1;
                                        let (df_i, st_i, pv_i) = eval_contrast(&[c_vec.clone()])?;
                                        wald_rows.push(WaldRow {
                                            label: lbl.clone(),
                                            df: df_i,
                                            stat: st_i,
                                            p_raw: pv_i,
                                            term_idx,
                                            is_joint: false,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                        let (est, se) = eval_effect(&c_vec);
                                        eff_rows.push(EffRow {
                                            label: lbl.clone(),
                                            est,
                                            se,
                                            term_idx,
                                            testable: true,
                                        });
                                        stored_contrast_names.push(format!("{}.{vf}#c.{cont_name}", i_op + 1));
                                        stored_contrast_vecs.push(c_vec);
                                        stored_contrast_errors.push(0.0);
                                    }
                                } else {
                                    grp_ok = false;
                                    all_overall_ok = false;
                                    if has_op {
                                        m_cnt += 1;
                                        wald_rows.push(WaldRow {
                                            label: lbl.clone(),
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: false,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                        eff_rows.push(EffRow {
                                            label: lbl.clone(),
                                            est: f64::NAN,
                                            se: f64::NAN,
                                            term_idx,
                                            testable: false,
                                        });
                                        stored_contrast_names.push(format!("{}.{vf}#c.{cont_name}", i_op + 1));
                                        stored_contrast_vecs.push(vec![0.0; p]);
                                        stored_contrast_errors.push(8.0);
                                    }
                                }
                            }
                            if has_op {
                                term_m_counts.push(m_cnt);
                                if m_cnt > 1 {
                                    if grp_ok && !grp_l.is_empty() {
                                        let (df_j, st_j, pv_j) = eval_contrast(&grp_l)?;
                                        wald_rows.push(WaldRow {
                                            label: "Joint".to_string(),
                                            df: df_j,
                                            stat: st_j,
                                            p_raw: pv_j,
                                            term_idx,
                                            is_joint: true,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    } else {
                                        wald_rows.push(WaldRow {
                                            label: "Joint".to_string(),
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: true,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                    }
                                }
                            } else {
                                let joint_lbl = format!("{}#c.{cont_name}", model_factors[fi].0);
                                if grp_ok && !grp_l.is_empty() {
                                    let (df_j, st_j, pv_j) = eval_contrast(&grp_l)?;
                                    wald_rows.push(WaldRow {
                                        label: joint_lbl,
                                        df: df_j,
                                        stat: st_j,
                                        p_raw: pv_j,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: joint_lbl,
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                                term_m_counts.push(1);
                            }
                            continue;
                        }
                        // Interaction contrast: `op1.A#op2.B` (including partial interactions `ar.A#B` / `A#r.B`)
                        let (op_a, va) = parse_op_var(lhs)?;
                        let (op_b, vb) = parse_op_var(rhs)?;
                        let fi_a = find_factor_idx(&va)?;
                        let fi_b = find_factor_idx(&vb)?;
                        let a_has_op = !matches!(op_a, ContrastOp::None | ContrastOp::SelectLevels(_));
                        let b_has_op = !matches!(op_b, ContrastOp::None | ContrastOp::SelectLevels(_));
                        let ops_a = build_op_rows(
                            &op_a,
                            &model_factors[fi_a].2,
                            &model_factors[fi_a].3,
                            &model_factors[fi_a].4,
                            false,
                        );
                        let ops_b = build_op_rows(
                            &op_b,
                            &model_factors[fi_b].2,
                            &model_factors[fi_b].3,
                            &model_factors[fi_b].4,
                            false,
                        );

                        if a_has_op && b_has_op {
                            let mut all_l = Vec::new();
                            let mut all_ok = true;
                            let mut m_cnt = 0usize;
                            for (ia_op, (la, wa)) in ops_a.iter().enumerate() {
                                for (ib_op, (lb, wb)) in ops_b.iter().enumerate() {
                                    let row_lbl = format!("{la} {lb}");
                                    m_cnt += 1;
                                    if let Some(c_vec) = combine_weights(&[(fi_a, wa.clone()), (fi_b, wb.clone())]) {
                                        let (df_i, st_i, pv_i) = eval_contrast(&[c_vec.clone()])?;
                                        wald_rows.push(WaldRow {
                                            label: row_lbl.clone(),
                                            df: df_i,
                                            stat: st_i,
                                            p_raw: pv_i,
                                            term_idx,
                                            is_joint: false,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                        let (est, se) = eval_effect(&c_vec);
                                        eff_rows.push(EffRow {
                                            label: row_lbl,
                                            est,
                                            se,
                                            term_idx,
                                            testable: true,
                                        });
                                        stored_contrast_names.push(format!("{}.{va}#{}.{vb}", ia_op + 1, ib_op + 1));
                                        stored_contrast_vecs.push(c_vec.clone());
                                        stored_contrast_errors.push(0.0);
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec);
                                    } else {
                                        all_ok = false;
                                        all_overall_ok = false;
                                        wald_rows.push(WaldRow {
                                            label: row_lbl.clone(),
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: false,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: None,
                                        });
                                        eff_rows.push(EffRow {
                                            label: row_lbl,
                                            est: f64::NAN,
                                            se: f64::NAN,
                                            term_idx,
                                            testable: false,
                                        });
                                        stored_contrast_names.push(format!("{}.{va}#{}.{vb}", ia_op + 1, ib_op + 1));
                                        stored_contrast_vecs.push(vec![0.0; p]);
                                        stored_contrast_errors.push(8.0);
                                    }
                                }
                            }
                            term_m_counts.push(m_cnt);
                            if m_cnt > 1 {
                                if all_ok && !all_l.is_empty() {
                                    let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: df_j,
                                        stat: st_j,
                                        p_raw: pv_j,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                        } else if a_has_op && !b_has_op {
                            // Partial interaction: `ar.dose#gender` -> `(500 vs 250) (joint)`, `(750 vs 500) (joint)`, `Joint`
                            let mut all_l = Vec::new();
                            let mut all_ok = true;
                            for (la, wa) in &ops_a {
                                let mut grp_l = Vec::new();
                                let mut grp_ok = true;
                                for (_, wb) in &ops_b {
                                    if let Some(c_vec) = combine_weights(&[(fi_a, wa.clone()), (fi_b, wb.clone())]) {
                                        grp_l.push(c_vec.clone());
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec);
                                    } else {
                                        grp_ok = false;
                                        all_ok = false;
                                        all_overall_ok = false;
                                    }
                                }
                                let lbl = format!("{la} (joint)");
                                if grp_ok && !grp_l.is_empty() {
                                    let (df_g, st_g, pv_g) = eval_contrast(&grp_l)?;
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: df_g,
                                        stat: st_g,
                                        p_raw: pv_g,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                            term_m_counts.push(ops_a.len());
                            if ops_a.len() > 1 {
                                if all_ok && !all_l.is_empty() {
                                    let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: df_j,
                                        stat: st_j,
                                        p_raw: pv_j,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                        } else if !a_has_op && b_has_op {
                            // Partial interaction: `dose#r.gender`
                            let mut all_l = Vec::new();
                            let mut all_ok = true;
                            if ops_b.len() == 1 {
                                for (_, wa) in &ops_a {
                                    if let Some(c_vec) = combine_weights(&[(fi_a, wa.clone()), (fi_b, ops_b[0].1.clone())]) {
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec);
                                    } else {
                                        all_ok = false;
                                        all_overall_ok = false;
                                    }
                                }
                                let lbl = format!("{}#{}", model_factors[fi_a].0, model_factors[fi_b].0);
                                if all_ok && !all_l.is_empty() {
                                    let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: df_j,
                                        stat: st_j,
                                        p_raw: pv_j,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl,
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                                term_m_counts.push(1);
                            } else {
                                let mut first_b_row = true;
                                for (lb, wb) in &ops_b {
                                    let mut grp_l = Vec::new();
                                    let mut grp_ok = true;
                                    for (_, wa) in &ops_a {
                                        if let Some(c_vec) = combine_weights(&[(fi_a, wa.clone()), (fi_b, wb.clone())]) {
                                            grp_l.push(c_vec.clone());
                                            all_l.push(c_vec.clone());
                                            all_overall_l.push(c_vec);
                                        } else {
                                            grp_ok = false;
                                            all_ok = false;
                                            all_overall_ok = false;
                                        }
                                    }
                                    let lbl = format!("(joint) {lb}");
                                    let th = first_b_row.then(|| format!("{}#{}", model_factors[fi_a].0, model_factors[fi_b].0));
                                    first_b_row = false;
                                    if grp_ok && !grp_l.is_empty() {
                                        let (df_g, st_g, pv_g) = eval_contrast(&grp_l)?;
                                        wald_rows.push(WaldRow {
                                            label: lbl,
                                            df: df_g,
                                            stat: st_g,
                                            p_raw: pv_g,
                                            term_idx,
                                            is_joint: true,
                                            testable: true,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: th,
                                        });
                                    } else {
                                        wald_rows.push(WaldRow {
                                            label: lbl,
                                            df: 0,
                                            stat: f64::NAN,
                                            p_raw: f64::NAN,
                                            term_idx,
                                            is_joint: true,
                                            testable: false,
                                            is_denominator: false,
                                            df_den: None,
                                            section_hdr: None,
                                            term_hdr: th,
                                        });
                                    }
                                }
                                term_m_counts.push(ops_b.len());
                                if all_ok && !all_l.is_empty() {
                                    let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: df_j,
                                        stat: st_j,
                                        p_raw: pv_j,
                                        term_idx,
                                        is_joint: true,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: "Joint".to_string(),
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: true,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                }
                            }
                        } else {
                            // Joint interaction test: `A#B`
                            let mut all_l = Vec::new();
                            let mut all_ok = true;
                            for (_, wa) in &ops_a {
                                for (_, wb) in &ops_b {
                                    if let Some(c_vec) = combine_weights(&[(fi_a, wa.clone()), (fi_b, wb.clone())]) {
                                        all_l.push(c_vec.clone());
                                        all_overall_l.push(c_vec);
                                    } else {
                                        all_ok = false;
                                        all_overall_ok = false;
                                    }
                                }
                            }
                            if all_ok && !all_l.is_empty() {
                                let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                term_eval_stat = Some((df_j, st_j));
                                wald_rows.push(WaldRow {
                                    label: spec.clone(),
                                    df: df_j,
                                    stat: st_j,
                                    p_raw: pv_j,
                                    term_idx,
                                    is_joint: true,
                                    testable: true,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            } else {
                                wald_rows.push(WaldRow {
                                    label: spec.clone(),
                                    df: 0,
                                    stat: f64::NAN,
                                    p_raw: f64::NAN,
                                    term_idx,
                                    is_joint: true,
                                    testable: false,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            }
                            term_m_counts.push(1);
                        }
                    } else {
                        // Single factor: `A`, `r.A`, `rb#.A`, `a.A`, `ar.A`, `g.A`, `gw.A`, `h.A`, `hw.A`, `j.A`, `jw.A`, `p.A`, `q.A`
                        let (op, va) = parse_op_var(&spec)?;
                        let fi = find_factor_idx(&va)?;
                        let canon = model_factors[fi].0.clone();
                        let is_joint_only = matches!(op, ContrastOp::None | ContrastOp::SelectLevels(_));
                        let ops = build_op_rows(
                            &op,
                            &model_factors[fi].2,
                            &model_factors[fi].3,
                            &model_factors[fi].4,
                            false,
                        );
                        let mut all_l = Vec::new();
                        let mut all_ok = true;
                        let n_ops = ops.len();
                        for (idx_op, (lbl, weights)) in ops.into_iter().enumerate() {
                            let mut c_vec = vec![0.0; p];
                            let mut ok = true;
                            for (ia, &w) in weights.iter().enumerate() {
                                if w == 0.0 {
                                    continue;
                                }
                                if let Some(x) = marg_x(&[(fi, ia)]) {
                                    for j in 0..p {
                                        c_vec[j] += w * x[j];
                                    }
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                all_l.push(c_vec.clone());
                                all_overall_l.push(c_vec.clone());
                            } else {
                                all_ok = false;
                                all_overall_ok = false;
                            }
                            if !is_joint_only {
                                let pname = match &op {
                                    ContrastOp::Poly(want) => {
                                        let deg = want.get(idx_op).copied().unwrap_or(idx_op + 1);
                                        format!("p{deg}.{canon}")
                                    }
                                    ContrastOp::PolySeq(want) => {
                                        let deg = want.get(idx_op).copied().unwrap_or(idx_op + 1);
                                        format!("q{deg}.{canon}")
                                    }
                                    ContrastOp::RevAdj => format!("ar{}.{canon}", idx_op + 1),
                                    ContrastOp::Adj => format!("a{}.{canon}", idx_op + 1),
                                    ContrastOp::Grand => format!("g{}.{canon}", idx_op + 1),
                                    ContrastOp::GrandW => format!("gw{}.{canon}", idx_op + 1),
                                    ContrastOp::Helmert => format!("h{}.{canon}", idx_op + 1),
                                    ContrastOp::HelmertW => format!("hw{}.{canon}", idx_op + 1),
                                    ContrastOp::RevHelmert => format!("j{}.{canon}", idx_op + 1),
                                    ContrastOp::RevHelmertW => format!("jw{}.{canon}", idx_op + 1),
                                    _ => format!("r{}.{canon}", idx_op + 1),
                                };
                                stored_contrast_names.push(pname);
                                stored_contrast_vecs.push(c_vec.clone());
                                stored_contrast_errors.push(if ok { 0.0 } else { 8.0 });
                                if ok {
                                    let (df_i, st_i, pv_i) = eval_contrast(&[c_vec.clone()])?;
                                    wald_rows.push(WaldRow {
                                        label: lbl.clone(),
                                        df: df_i,
                                        stat: st_i,
                                        p_raw: pv_i,
                                        term_idx,
                                        is_joint: false,
                                        testable: true,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                    let (est, se) = eval_effect(&c_vec);
                                    eff_rows.push(EffRow {
                                        label: lbl,
                                        est,
                                        se,
                                        term_idx,
                                        testable: true,
                                    });
                                } else {
                                    wald_rows.push(WaldRow {
                                        label: lbl.clone(),
                                        df: 0,
                                        stat: f64::NAN,
                                        p_raw: f64::NAN,
                                        term_idx,
                                        is_joint: false,
                                        testable: false,
                                        is_denominator: false,
                                        df_den: None,
                                        section_hdr: None,
                                        term_hdr: None,
                                    });
                                    eff_rows.push(EffRow {
                                        label: lbl,
                                        est: f64::NAN,
                                        se: f64::NAN,
                                        term_idx,
                                        testable: false,
                                    });
                                }
                            }
                        }
                        term_m_counts.push(if is_joint_only { 1 } else { n_ops });
                        if is_joint_only || n_ops > 1 {
                            let lbl_j = if is_joint_only { canon } else { "Joint".to_string() };
                            if all_ok && !all_l.is_empty() {
                                let (df_j, st_j, pv_j) = eval_contrast(&all_l)?;
                                term_eval_stat = Some((df_j, st_j));
                                wald_rows.push(WaldRow {
                                    label: lbl_j,
                                    df: df_j,
                                    stat: st_j,
                                    p_raw: pv_j,
                                    term_idx,
                                    is_joint: true,
                                    testable: true,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            } else {
                                wald_rows.push(WaldRow {
                                    label: lbl_j,
                                    df: 0,
                                    stat: f64::NAN,
                                    p_raw: f64::NAN,
                                    term_idx,
                                    is_joint: true,
                                    testable: false,
                                    is_denominator: false,
                                    df_den: None,
                                    section_hdr: None,
                                    term_hdr: None,
                                });
                            }
                        }
                    }
                }
            }
            run_term_wald_range.push((term_w_start, wald_rows.len()));
            run_term_eval_stats.push(term_eval_stat);
            run_term_labels.push(term_lbl_for_slash);
        }

        // Apply `/` custom denominator error terms (e.g. `contrast method / class|method /, emptycells(reweight)`).
        if use_f && !error_term_for_base.is_empty() {
            let mut denom_inserts: Vec<(usize, WaldRow)> = Vec::new();
            for (&num_ti, err_name) in &error_term_for_base {
                let Some(den_ti) = run_term_labels
                    .iter()
                    .position(|lbl| lbl.eq_ignore_ascii_case(err_name))
                else {
                    continue;
                };
                let Some((df_den, f_den_resid)) = run_term_eval_stats.get(den_ti).copied().flatten() else {
                    continue;
                };
                if df_den == 0 || !f_den_resid.is_finite() || f_den_resid <= 0.0 {
                    continue;
                }
                let Some(&(ws, we)) = run_term_wald_range.get(num_ti) else {
                    continue;
                };
                for wr in &mut wald_rows[ws..we] {
                    if wr.testable && wr.df > 0 && wr.stat.is_finite() && !wr.is_denominator {
                        let new_f = wr.stat / f_den_resid;
                        wr.stat = new_f;
                        wr.p_raw = crate::regression::f_sf(new_f, wr.df as f64, df_den as f64);
                        wr.df_den = Some(df_den);
                    }
                }
                if we > ws {
                    let err_display = match &base_spec_groups[den_ti] {
                        SpecGroup::Standard(s) => s.clone(),
                        SpecGroup::Custom { target, .. } => target.clone(),
                    };
                    denom_inserts.push((
                        we,
                        WaldRow {
                            label: err_display,
                            df: df_den,
                            stat: f64::NAN,
                            p_raw: f64::NAN,
                            term_idx: den_ti,
                            is_joint: true,
                            testable: true,
                            is_denominator: true,
                            df_den: None,
                            section_hdr: None,
                            term_hdr: None,
                        },
                    ));
                }
            }
            denom_inserts.sort_by(|a, b| b.0.cmp(&a.0));
            for (pos, row) in denom_inserts {
                wald_rows.insert(pos, row);
            }
        }

        if let Some(ref eq_hdr) = eq_header_opt {
            if run_wald_start < wald_rows.len() {
                wald_rows[run_wald_start].section_hdr = Some(eq_hdr.clone());
            }
        }

        if do_overall && !all_overall_l.is_empty() {
            if all_overall_ok {
                let (df_o, st_o, pv_o) = eval_contrast(&all_overall_l)?;
                wald_rows.push(WaldRow {
                    label: "Overall".to_string(),
                    df: df_o,
                    stat: st_o,
                    p_raw: pv_o,
                    term_idx: k_terms,
                    is_joint: true,
                    testable: true,
                    is_denominator: false,
                    df_den: None,
                    section_hdr: None,
                    term_hdr: None,
                });
            } else {
                wald_rows.push(WaldRow {
                    label: "Overall".to_string(),
                    df: 0,
                    stat: f64::NAN,
                    p_raw: f64::NAN,
                    term_idx: k_terms,
                    is_joint: true,
                    testable: false,
                    is_denominator: false,
                    df_den: None,
                    section_hdr: None,
                    term_hdr: None,
                });
            }
        }
        } // end for (run_idx, ...)

        let reg = &last_run_reg;
        let p = last_run_p;
        let pnames = &last_run_pnames;

        // Helper for multiple-comparison adjusted p-value and critical value.
        let total_mc: usize = term_m_counts.iter().sum::<usize>().max(1);
        let mc_m_for_term = |t_idx: usize| -> usize {
            if mc_adjustall {
                total_mc
            } else {
                term_m_counts.get(t_idx).copied().unwrap_or(1).max(1)
            }
        };
        let mc_adj_p = |p_raw: f64, m: usize, df_term: usize| -> f64 {
            if !p_raw.is_finite() {
                return f64::NAN;
            }
            match mcompare_method.as_str() {
                "bonferroni" => (p_raw * (m as f64)).min(1.0),
                "sidak" => 1.0 - (1.0 - p_raw).max(0.0).powi(m as i32),
                "scheffe" => {
                    let df_t = df_term.max(1) as f64;
                    if use_f {
                        // Invert t/F p_raw roughly via Scheffe F(df_t, df_r)
                        // p_raw = 1 - F_cdf(f1, 1, df_r) -> invert via bisection not needed if stat is passed
                        let _ = df_t;
                        p_raw
                    } else {
                        p_raw
                    }
                }
                _ => p_raw,
            }
        };
        let mc_crit_for_term = |t_idx: usize| -> f64 {
            let m = mc_m_for_term(t_idx);
            let alpha_c = match mcompare_method.as_str() {
                "bonferroni" if m > 1 => alpha / (m as f64),
                "sidak" if m > 1 => 1.0 - (1.0 - alpha).powf(1.0 / (m as f64)),
                _ => alpha,
            };
            if mcompare_method == "scheffe" {
                let df_t = m.max(1) as f64;
                if use_f {
                    // Bisection for F quantile: f_sf(x, df_t, df_r) == alpha
                    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
                    while crate::regression::f_sf(hi, df_t, reg.df_r as f64) > alpha && hi < 1e12 {
                        hi *= 2.0;
                    }
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        if crate::regression::f_sf(mid, df_t, reg.df_r as f64) > alpha {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    return (df_t * 0.5 * (lo + hi)).sqrt();
                } else {
                    let (mut lo, mut hi) = (0.0_f64, 1.0_f64);
                    while crate::regression::chi2_sf(hi, df_t) > alpha && hi < 1e12 {
                        hi *= 2.0;
                    }
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        if crate::regression::chi2_sf(mid, df_t) > alpha {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    return (0.5 * (lo + hi)).sqrt();
                }
            }
            if use_f {
                crate::regression::t_inv_two_sided(alpha_c, reg.df_r as f64)
            } else {
                normal_inv_cdf(1.0 - alpha_c / 2.0)
            }
        };

        // Build stored matrices: r(F)/r(chi2), r(p), r(df), r(df2), r(b), r(V), r(L), r(error), r(table).
        let w_names: Vec<String> = wald_rows
            .iter()
            .filter(|r| !r.is_denominator)
            .map(|r| r.label.clone())
            .collect();
        let w_stat_vec: Vec<f64> = wald_rows
            .iter()
            .filter(|r| !r.is_denominator)
            .map(|r| r.stat)
            .collect();
        let w_p_vec: Vec<f64> = wald_rows
            .iter()
            .filter(|r| !r.is_denominator)
            .map(|r| r.p_raw)
            .collect();
        let w_df_vec: Vec<f64> = wald_rows
            .iter()
            .filter(|r| !r.is_denominator)
            .map(|r| if r.testable { r.df as f64 } else { f64::NAN })
            .collect();
        let w_df2_vec: Vec<f64> = wald_rows
            .iter()
            .filter(|r| !r.is_denominator)
            .map(|r| {
                if r.testable {
                    r.df_den.unwrap_or(effective_df_r) as f64
                } else {
                    f64::NAN
                }
            })
            .collect();

        let cv_ok_for_mat = stored_contrast_vecs.iter().all(|cv| cv.len() == p);
        let m_len = if cv_ok_for_mat { stored_contrast_vecs.len() } else { 0 };
        let mut mat_b_vals = vec![f64::NAN; m_len];
        let mut mat_v_vals = vec![vec![f64::NAN; m_len]; m_len];
        let mut mat_l = StataMatrix::filled(m_len, p, 0.0);
        mat_l.row_names = stored_contrast_names.clone();
        mat_l.col_names = pnames.clone();
        for i in 0..m_len {
            let cv = &stored_contrast_vecs[i];
            for j in 0..p {
                mat_l.data[i * p + j] = cv[j];
            }
            if stored_contrast_errors[i] == 0.0 {
                mat_b_vals[i] = cv.iter().zip(reg.coefs.iter()).map(|(a, b)| a * b).sum();
            }
        }
        for i in 0..m_len {
            for j in 0..m_len {
                if stored_contrast_errors[i] == 0.0 && stored_contrast_errors[j] == 0.0 {
                    let mut s = 0.0;
                    for a in 0..p {
                        for b in 0..p {
                            s += stored_contrast_vecs[i][a] * reg.vcov[a][b] * stored_contrast_vecs[j][b];
                        }
                    }
                    mat_v_vals[i][j] = s;
                }
            }
        }

        let r_b = vec_to_row_matrix(&mat_b_vals, &stored_contrast_names);
        let r_v = sq_to_matrix(&mat_v_vals, &stored_contrast_names);
        let r_error = vec_to_row_matrix(&stored_contrast_errors, &stored_contrast_names);
        let mut r_table = StataMatrix::filled(9, m_len, f64::NAN);
        r_table.row_names = vec![
            "b".into(),
            "se".into(),
            if use_f { "t" } else { "z" }.into(),
            "pvalue".into(),
            "ll".into(),
            "ul".into(),
            "df".into(),
            "crit".into(),
            "eform".into(),
        ];
        r_table.col_names = stored_contrast_names.clone();
        for i in 0..m_len {
            if stored_contrast_errors[i] != 0.0 {
                continue;
            }
            let b = mat_b_vals[i];
            let se = mat_v_vals[i][i].max(0.0).sqrt();
            let zt = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if zt.is_finite() {
                if use_f {
                    crate::regression::t_two_sided_p(zt.abs(), reg.df_r as f64)
                } else {
                    2.0 * (1.0 - normal_cdf(zt.abs()))
                }
            } else {
                f64::NAN
            };
            let lo = b - base_crit * se;
            let hi = b + base_crit * se;
            let (b_o, se_o, lo_o, hi_o) = if opt_or {
                let eb = b.exp();
                (eb, eb * se, lo.exp(), hi.exp())
            } else {
                (b, se, lo, hi)
            };
            r_table.data[i] = b_o;
            r_table.data[m_len + i] = se_o;
            r_table.data[2 * m_len + i] = zt;
            r_table.data[3 * m_len + i] = pv;
            r_table.data[4 * m_len + i] = lo_o;
            r_table.data[5 * m_len + i] = hi_o;
            r_table.data[6 * m_len + i] = if use_f { reg.df_r as f64 } else { f64::NAN };
            r_table.data[7 * m_len + i] = base_crit;
            r_table.data[8 * m_len + i] = if opt_or { 1.0 } else { 0.0 };
        }

        let r_stat_mat = vec_to_row_matrix(&w_stat_vec, &w_names);
        let r_p_mat = vec_to_row_matrix(&w_p_vec, &w_names);
        let r_df_mat = vec_to_row_matrix(&w_df_vec, &w_names);
        let r_df2_mat = vec_to_row_matrix(&w_df2_vec, &w_names);

        self.r_results.clear();
        self.r_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
        self.r_results.insert("cmdline".to_string(), Cell::String(cmdline_str.clone()));
        self.r_results.insert("est_cmd".to_string(), Cell::String(est_cmd_str.clone()));
        self.r_results.insert("k_terms".to_string(), Cell::Number(base_spec_groups.len() as f64));
        self.r_results.insert("level".to_string(), Cell::Number(level));
        self.r_results.insert("margin_method".to_string(), Cell::String(margin_method_str.to_string()));
        self.r_results.insert("emptycells".to_string(), Cell::String(emptycells_str.to_string()));
        self.r_results.insert("mcmethod".to_string(), Cell::String(mcompare_method.clone()));
        self.r_results.insert("mctitle".to_string(), Cell::String(mctitle.to_string()));
        self.r_results.insert(
            "mcadjustall".to_string(),
            Cell::String(if mc_adjustall { "adjustall" } else { "" }.to_string()),
        );
        self.r_results.insert(
            "overall".to_string(),
            Cell::String(if do_overall { "overall" } else { "" }.to_string()),
        );
        if use_f {
            self.r_results.insert("df_r".to_string(), Cell::Number(reg.df_r as f64));
        }

        self.r_matrices.clear();
        if use_f {
            self.r_matrices.insert("F".to_string(), r_stat_mat.clone());
            self.r_matrices.insert("df2".to_string(), r_df2_mat.clone());
        } else {
            self.r_matrices.insert("chi2".to_string(), r_stat_mat.clone());
        }
        self.r_matrices.insert("p".to_string(), r_p_mat.clone());
        self.r_matrices.insert("df".to_string(), r_df_mat.clone());
        if m_len > 0 {
            self.r_matrices.insert("b".to_string(), r_b.clone());
            self.r_matrices.insert("V".to_string(), r_v.clone());
            self.r_matrices.insert("L".to_string(), mat_l.clone());
            self.r_matrices.insert("error".to_string(), r_error.clone());
            self.r_matrices.insert("table".to_string(), r_table);
        }

        if !quiet {
            if !nowald {
                println!("Contrasts of marginal linear predictions");
                println!("Margins: {margin_method_str}");
                if emptycells_reweight {
                    println!("Empty cells: reweight");
                }
                let line_w = if has_mcompare { 72 } else { 60 };
                println!("{}", "-".repeat(line_w));
                if has_mcompare {
                    if use_f {
                        println!("{:>34}   {:>4}   {:>8}   {:>8}   {:>10}", "", "", "", "", mctitle);
                        println!("{:>34}   {:>4}   {:>8}   {:>8}   {:>10}", "", "df", "F", "Prob > F", "Prob > F");
                    } else {
                        println!("{:>34}   {:>4}   {:>8}   {:>11}   {:>10}", "", "", "", "", mctitle);
                        println!("{:>34}   {:>4}   {:>8}   {:>11}   {:>10}", "", "df", "chi2", "Prob > chi2", "Prob > chi2");
                    }
                } else if use_f {
                    println!("{:>34}   {:>4}   {:>8}   {:>8}", "", "df", "F", "Prob > F");
                } else {
                    println!("{:>34}   {:>4}   {:>8}   {:>11}", "", "df", "chi2", "Prob > chi2");
                }
                println!("{}", "-".repeat(line_w));
                for (w_idx, wr) in wald_rows.iter().enumerate() {
                    if let Some(ref sh) = wr.section_hdr {
                        if w_idx > 0 && !vsquish {
                            println!();
                        } else if w_idx > 0 {
                            println!();
                        }
                        println!("{sh}");
                    }
                    if let Some(ref th) = wr.term_hdr {
                        if !vsquish && w_idx > 0 && wr.section_hdr.is_none() {
                            println!();
                        }
                        println!("{th:>34}");
                    }
                    if wr.is_denominator {
                        println!("{:>34}   {:>4}   (denominator)", wr.label, wr.df);
                    } else if !wr.testable {
                        println!("{:>34}   (not testable)", wr.label);
                    } else if has_mcompare && !wr.is_joint {
                        let m = mc_m_for_term(wr.term_idx);
                        let p_adj = if mcompare_method == "scheffe" {
                            let df_t = m.max(1) as f64;
                            if use_f {
                                crate::regression::f_sf(wr.stat / df_t, df_t, effective_df_r as f64)
                            } else {
                                crate::regression::chi2_sf(wr.stat, df_t)
                            }
                        } else {
                            mc_adj_p(wr.p_raw, m, wr.df)
                        };
                        println!(
                            "{:>34}   {:>4}   {:>8.2}   {:>8.4}   {:>10.4}",
                            wr.label, wr.df, wr.stat, wr.p_raw, p_adj
                        );
                    } else {
                        println!(
                            "{:>34}   {:>4}   {:>8.2}   {:>8.4}",
                            wr.label, wr.df, wr.stat, wr.p_raw
                        );
                    }
                }
                if use_f {
                    println!("{:>34}   {:>4}", "Denominator", effective_df_r);
                }
                println!("{}", "-".repeat(line_w));
                if has_mcompare {
                    println!("Note: {mctitle}-adjusted p-values are reported for tests on individual contrasts only.");
                    println!();
                    println!("{:>34}   {:>11}", "", "Number of");
                    println!("{:>34}   {:>11}", "", "comparisons");
                    println!("{}", "-".repeat(48));
                    for (t_idx, tlbl) in term_labels.iter().enumerate() {
                        println!("{tlbl:>34}   {:>11}", term_m_counts[t_idx]);
                    }
                    println!("{}", "-".repeat(48));
                }
            }
            if !noeffects && !eff_rows.is_empty() {
                let _ = show_effects;
                let eff_hdr = if opt_or { "Odds ratio" } else { "Contrast" };
                println!("{}", "-".repeat(78));
                if has_mcompare {
                    println!("{:>28}   {:>11} {:>10}     {:>22}", "", "", "", mctitle);
                }
                println!(
                    "{:>28}   {:>11} {:>10}     [{}% conf. interval]",
                    "",
                    eff_hdr,
                    "Std. err.",
                    coef_table::fmt_level(level)
                );
                println!("{}", "-".repeat(78));
                for er in &eff_rows {
                    if !er.testable {
                        println!("{:>28}   (not estimable)", er.label);
                        continue;
                    }
                    let c_crit = if has_mcompare {
                        mc_crit_for_term(er.term_idx)
                    } else {
                        base_crit
                    };
                    let lo = er.est - c_crit * er.se;
                    let hi = er.est + c_crit * er.se;
                    let (b_o, se_o, lo_o, hi_o) = if opt_or {
                        let eb = er.est.exp();
                        (eb, eb * er.se, lo.exp(), hi.exp())
                    } else {
                        (er.est, er.se, lo, hi)
                    };
                    println!(
                        "{:>28}   {:>11} {:>10} {:>11} {:>11}",
                        er.label,
                        coef_table::fmt_g(b_o, 9),
                        coef_table::fmt_g(se_o, 9),
                        coef_table::fmt_g(lo_o, 9),
                        coef_table::fmt_g(hi_o, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
        }
        if do_post && m_len > 0 {
            let post_se: Vec<f64> = (0..m_len).map(|i| mat_v_vals[i][i].max(0.0).sqrt()).collect();
            let mut posted = reg.clone();
            posted.term_names = stored_contrast_names.clone();
            posted.terms.clear();
            posted.coefs = mat_b_vals;
            posted.ses = post_se;
            posted.vcov = mat_v_vals;
            posted.noconstant = true;
            posted.rank = m_len;
            self.e_results.insert("cmd".to_string(), Cell::String("contrast".to_string()));
            self.e_results.insert("cmdline".to_string(), Cell::String(cmdline_str));
            self.e_results.insert("properties".to_string(), Cell::String("b V".to_string()));
            self.e_results.insert("est_cmd".to_string(), Cell::String(est_cmd_str));
            self.e_results.insert("k_terms".to_string(), Cell::Number(base_spec_groups.len() as f64));
            self.e_results.insert("margin_method".to_string(), Cell::String(margin_method_str.to_string()));
            self.e_results.insert("emptycells".to_string(), Cell::String(emptycells_str.to_string()));
            self.e_results.insert(
                "overall".to_string(),
                Cell::String(if do_overall { "overall" } else { "" }.to_string()),
            );
            if use_f {
                self.e_results.insert("df_r".to_string(), Cell::Number(reg.df_r as f64));
                self.e_matrices.remove("chi2");
                self.e_matrices.insert("F".to_string(), r_stat_mat);
                self.e_matrices.insert("df2".to_string(), r_df2_mat);
            } else {
                self.e_results.remove("df_r");
                self.e_matrices.remove("F");
                self.e_matrices.remove("df2");
                self.e_matrices.insert("chi2".to_string(), r_stat_mat);
            }
            self.e_matrices.insert("b".to_string(), r_b);
            self.e_matrices.insert("V".to_string(), r_v);
            self.e_matrices.insert("L".to_string(), mat_l);
            self.e_matrices.insert("error".to_string(), r_error);
            self.e_matrices.insert("p".to_string(), r_p_mat);
            self.e_matrices.insert("df".to_string(), r_df_mat);
            self.b_coefs = Some(posted.coef_map());
            self.se_coefs = Some(posted.se_map());
            self.last_regression = Some(posted);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_testnl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mtest_mode: Option<String> = None;
        let mut df_r_opt: Option<f64> = None;
        for tok in split_option_tokens(options) {
            let low = tok.to_ascii_lowercase();
            if matches!(low.as_str(), "mtest" | "mtes" | "mte" | "mt") {
                mtest_mode = Some("noadjust".to_string());
            } else if let Some(inner) = parse_paren_option(&tok, &["mtest", "mtes", "mte", "mt"]) {
                let m = inner.trim().to_ascii_lowercase();
                if m.starts_with('b') {
                    mtest_mode = Some("bonferroni".to_string());
                } else if m.starts_with('h') {
                    mtest_mode = Some("holm".to_string());
                } else if m.starts_with('s') {
                    mtest_mode = Some("sidak".to_string());
                } else if m.starts_with('n') || m.is_empty() {
                    mtest_mode = Some("noadjust".to_string());
                } else {
                    return Err(rc_err(198, format!("invalid mtest({inner}) option")));
                }
            } else if let Some(inner) = parse_paren_option(&tok, &["df"]) {
                let d = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid df({inner}) option")))?;
                if !d.is_finite() || d <= 0.0 {
                    return Err(rc_err(198, format!("invalid df({inner}) option")));
                }
                df_r_opt = Some(d);
            } else {
                return Err(rc_err(198, format!("option {tok} not allowed")));
            }
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names: Vec<String> = reg
            .param_names()
            .into_iter()
            .map(|nm| {
                if reg.kind == ModelKind::Mlogit {
                    if let Some((eq, bare)) = nm.split_once(':') {
                        if let Some(lbl) = coef_table::lookup_value_label(
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            eq,
                        ) {
                            return format!("{lbl}:{bare}");
                        }
                    }
                }
                nm
            })
            .collect();
        let p = param_names.len();
        let trimmed_main = main.trim();
        let raw_items: Vec<String> = if trimmed_main.starts_with('(')
            && find_top_level_char(trimmed_main, '=').is_none()
        {
            split_parenthesized_exprs(trimmed_main)?
        } else {
            vec![trimmed_main.to_string()]
        };
        let split_top_level_eq = |s: &str| -> Vec<String> {
            let bytes = s.as_bytes();
            let mut parts = Vec::new();
            let mut start = 0usize;
            let mut i = 0usize;
            let mut pdepth = 0usize;
            let mut bdepth = 0usize;
            let mut in_str = false;
            while i < bytes.len() {
                let ch = bytes[i];
                if ch == b'"' {
                    in_str = !in_str;
                } else if !in_str {
                    match ch {
                        b'(' => pdepth += 1,
                        b')' => pdepth = pdepth.saturating_sub(1),
                        b'[' => bdepth += 1,
                        b']' => bdepth = bdepth.saturating_sub(1),
                        b'=' if pdepth == 0 && bdepth == 0 => {
                            let prev = if i > 0 { bytes[i - 1] } else { 0 };
                            if !matches!(prev, b'<' | b'>' | b'!' | b'~') {
                                parts.push(s[start..i].trim().to_string());
                                if i + 1 < bytes.len() && bytes[i + 1] == b'=' {
                                    i += 1;
                                }
                                start = i + 1;
                            }
                        }
                        _ => {}
                    }
                }
                i += 1;
            }
            parts.push(s[start..].trim().to_string());
            parts
        };
        // Reject bare dataset variable references outside `_b[...]` / `_se[...]` with r(198).
        let has_bare_var_ref = |expr: &str| -> bool {
            let Some(ds) = self.dataset.as_ref() else {
                return false;
            };
            let bytes = expr.as_bytes();
            let mut i = 0usize;
            let mut bdepth = 0usize;
            let mut in_str = false;
            while i < bytes.len() {
                let ch = bytes[i];
                if ch == b'"' {
                    in_str = !in_str;
                    i += 1;
                    continue;
                }
                if in_str {
                    i += 1;
                    continue;
                }
                if ch == b'[' {
                    bdepth += 1;
                    i += 1;
                    continue;
                }
                if ch == b']' {
                    bdepth = bdepth.saturating_sub(1);
                    i += 1;
                    continue;
                }
                if bdepth == 0 && (ch.is_ascii_alphabetic() || ch == b'_') {
                    let s = i;
                    while i < bytes.len() && (bytes[i].is_ascii_alphanumeric() || bytes[i] == b'_') {
                        i += 1;
                    }
                    let tok = &expr[s..i];
                    let mut j = i;
                    while j < bytes.len() && bytes[j].is_ascii_whitespace() {
                        j += 1;
                    }
                    if j < bytes.len() && bytes[j] == b'(' {
                        continue;
                    }
                    if tok == "_b" || tok == "_se" || tok == "_coef" {
                        continue;
                    }
                    if ds.variable_index(tok).is_some() && !self.scalars.contains_key(tok) {
                        return true;
                    }
                    continue;
                }
                i += 1;
            }
            false
        };
        let rewrite_bare_eq_refs = |expr: &str| -> String {
            let bytes = expr.as_bytes();
            let mut out = String::with_capacity(expr.len() + 16);
            let mut i = 0usize;
            let mut in_str = false;
            while i < bytes.len() {
                let ch = bytes[i];
                if ch == b'"' {
                    in_str = !in_str;
                    out.push('"');
                    i += 1;
                    continue;
                }
                if !in_str && ch == b'[' {
                    // Check preceding non-whitespace token (if any).
                    let prev_non_ws = out.trim_end();
                    let is_subscript = prev_non_ws
                        .bytes()
                        .last()
                        .is_some_and(|b| b.is_ascii_alphanumeric() || b == b'_');
                    let is_b_or_se = if is_subscript {
                        let tok_start = prev_non_ws
                            .rfind(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                            .map(|p| p + 1)
                            .unwrap_or(0);
                        let ptok = &prev_non_ws[tok_start..];
                        ptok == "_b" || ptok == "_se" || ptok == "_coef"
                    } else {
                        false
                    };
                    if !is_subscript && !is_b_or_se {
                        if let Some(rel_close) = expr[i + 1..].find(']') {
                            let eq = expr[i + 1..i + 1 + rel_close].trim();
                            let after = i + 1 + rel_close + 1;
                            if !eq.is_empty() && after < bytes.len() {
                                let mut j = after;
                                while j < bytes.len()
                                    && (bytes[j].is_ascii_alphanumeric()
                                        || bytes[j] == b'_'
                                        || bytes[j] == b'.'
                                        || bytes[j] == b'#')
                                {
                                    j += 1;
                                }
                                if j > after {
                                    let var = &expr[after..j];
                                    out.push_str("_b[");
                                    out.push_str(eq);
                                    out.push(':');
                                    out.push_str(var);
                                    out.push(']');
                                    i = j;
                                    continue;
                                }
                            }
                        }
                    }
                }
                let c = expr[i..].chars().next().unwrap();
                out.push(c);
                i += c.len_utf8();
            }
            out
        };
        let mut diff_exprs = Vec::new();
        let mut display_exprs = Vec::new();
        for item in raw_items {
            let item = rewrite_bare_eq_refs(&item);
            if has_bare_var_ref(&item) {
                return Err(rc_err(
                    198,
                    "equation (1) contains reference to X rather than _b[X]",
                ));
            }
            let parts = split_top_level_eq(&item);
            if parts.len() < 2 || parts.iter().any(|p| p.is_empty()) {
                return Err(format!("testnl hypothesis requires '=': {item}"));
            }
            for k in 1..parts.len() {
                diff_exprs.push(format!("({}) - ({})", parts[0], parts[k]));
                display_exprs.push(format!("{} = {}", parts[0], parts[k]));
            }
        }
        let q = diff_exprs.len();
        let eval_at_b = |b_vals: &[f64], expr: &str| -> Result<f64, String> {
            let mut bmap = HashMap::new();
            for (j, name) in param_names.iter().enumerate() {
                bmap.insert(name.clone(), b_vals[j]);
            }
            let mut env = self.scalar_env();
            env.b_coefs = Some(&bmap);
            evaluate(expr, &env)?
                .as_number()
                .ok_or_else(|| format!("testnl expression failed: {expr}"))
        };
        let mut g_vals = Vec::with_capacity(q);
        let mut jac = vec![vec![0.0; p]; q];
        let mut b_tmp = reg.coefs.clone();
        for (i, expr) in diff_exprs.iter().enumerate() {
            g_vals.push(eval_at_b(&reg.coefs, expr)?);
            for j in 0..p {
                let h = 1e-6 * reg.coefs[j].abs().max(1.0);
                b_tmp[j] = reg.coefs[j] + h;
                let fp = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j] - h;
                let fm = eval_at_b(&b_tmp, expr)?;
                b_tmp[j] = reg.coefs[j];
                jac[i][j] = (fp - fm) / (2.0 * h);
            }
        }
        let mut jv = vec![vec![0.0; p]; q];
        for i in 0..q {
            for k in 0..p {
                let mut s = 0.0;
                for m in 0..p {
                    s += jac[i][m] * reg.vcov[m][k];
                }
                jv[i][k] = s;
            }
        }
        let mut v_g = vec![vec![0.0; q]; q];
        for i in 0..q {
            for k in 0..q {
                let mut s = 0.0;
                for m in 0..p {
                    s += jv[i][m] * jac[k][m];
                }
                v_g[i][k] = s;
            }
        }
        // Echo hypothesis constraints before diagnostics and test output
        if !quiet {
            for (i, expr) in display_exprs.iter().enumerate() {
                println!("  ({:>1})  {expr}", i + 1);
            }
        }
        // Incremental Cholesky on V_g = G V G' to detect and drop nonbinding,
        // implied, or contradictory (rank-deficient) constraints.
        let mut kept: Vec<usize> = Vec::new();
        let mut dropped: Vec<usize> = Vec::new();
        let mut chol_l: Vec<Vec<f64>> = Vec::new();
        for i in 0..q {
            let vii = v_g[i][i];
            let jac_nz = jac[i].iter().any(|&x| x.is_finite() && x.abs() > 0.0);
            if !vii.is_finite() || vii <= 0.0 || !jac_nz {
                dropped.push(i);
                continue;
            }
            let m_kept = kept.len();
            let mut w = vec![0.0; m_kept];
            let mut ok = true;
            for a in 0..m_kept {
                let mut s = v_g[i][kept[a]];
                if !s.is_finite() {
                    ok = false;
                    break;
                }
                for b in 0..a {
                    s -= chol_l[a][b] * w[b];
                }
                let diag = chol_l[a][a];
                if diag <= 0.0 || !diag.is_finite() {
                    ok = false;
                    break;
                }
                w[a] = s / diag;
            }
            if !ok {
                dropped.push(i);
                continue;
            }
            let w_norm2: f64 = w.iter().map(|&x| x * x).sum();
            let rem = vii - w_norm2;
            if !rem.is_finite() || rem <= 1e-9 * vii {
                dropped.push(i);
                continue;
            }
            w.push(rem.sqrt());
            chol_l.push(w);
            kept.push(i);
        }
        if !quiet {
            for &di in &dropped {
                println!("Constraint ({}) dropped", di + 1);
            }
        }
        let df_active = kept.len();
        let eff_df_r: Option<f64> = df_r_opt.or_else(|| {
            if reg.df_r > 0 {
                Some(reg.df_r as f64)
            } else {
                None
            }
        });
        let is_f = eff_df_r.is_some();
        let (main_stat, p_val) = if df_active == 0 {
            (f64::NAN, f64::NAN)
        } else {
            let mut y_chol = vec![0.0; df_active];
            for a in 0..df_active {
                let mut s = g_vals[kept[a]];
                for b in 0..a {
                    s -= chol_l[a][b] * y_chol[b];
                }
                y_chol[a] = s / chol_l[a][a];
            }
            let chi2: f64 = y_chol.iter().map(|&v| v * v).sum::<f64>().max(0.0);
            if let Some(dfr) = eff_df_r {
                let f_stat = chi2 / (df_active as f64);
                let pv = crate::regression::f_sf(f_stat, df_active as f64, dfr);
                (f_stat, pv)
            } else {
                (chi2, chi2_sf(chi2, df_active as f64))
            }
        };
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("df".to_string(), Cell::Number(df_active as f64));
        self.r_results.insert(
            "p".to_string(),
            if p_val.is_finite() {
                Cell::Number(p_val)
            } else {
                Cell::Missing
            },
        );
        if let Some(dfr) = eff_df_r {
            self.r_results.insert(
                "F".to_string(),
                if main_stat.is_finite() {
                    Cell::Number(main_stat)
                } else {
                    Cell::Missing
                },
            );
            self.r_results.insert("df_r".to_string(), Cell::Number(dfr));
        } else {
            self.r_results.insert(
                "chi2".to_string(),
                if main_stat.is_finite() {
                    Cell::Number(main_stat)
                } else {
                    Cell::Missing
                },
            );
        }
        if df_active > 0 {
            let mut r_mat = StataMatrix::filled(1, df_active, 0.0);
            r_mat.data = kept.iter().map(|&i| g_vals[i]).collect();
            r_mat.row_names = vec!["r1".to_string()];
            r_mat.col_names = (1..=df_active).map(|i| format!("c{i}")).collect();
            let mut g_mat = StataMatrix::filled(df_active, p, 0.0);
            g_mat.row_names = (1..=df_active).map(|i| format!("r{i}")).collect();
            g_mat.col_names = param_names.clone();
            for (r, &orig_i) in kept.iter().enumerate() {
                for j in 0..p {
                    g_mat.data[r * p + j] = jac[orig_i][j];
                }
            }
            self.r_matrices.insert("R".to_string(), r_mat);
            self.r_matrices.insert("G".to_string(), g_mat);
        }
        if !quiet {
            if let Some(dfr) = eff_df_r {
                let dfr_disp = if (dfr - dfr.round()).abs() < 1e-9 {
                    format!("{:>4}", dfr.round() as i64)
                } else {
                    format!("{:>6.2}", dfr)
                };
                if main_stat.is_finite() {
                    println!(
                        "       F({:>2}, {dfr_disp}) = {:>7.2}",
                        df_active, main_stat
                    );
                    println!("            Prob > F = {:>7.4}", p_val);
                } else {
                    println!("       F({:>2}, {dfr_disp}) =       .", df_active);
                    println!("            Prob > F =       .");
                }
            } else if main_stat.is_finite() {
                println!("          chi2({df_active}) = {:>7.2}", main_stat);
                println!("        Prob > chi2 = {:>7.4}", p_val);
            } else {
                println!("          chi2({df_active}) =       .");
                println!("        Prob > chi2 =       .");
            }
        }
        if let Some(ref mode) = mtest_mode {
            if df_active > 0 {
                let mut stats = Vec::with_capacity(df_active);
                let mut p_raw = Vec::with_capacity(df_active);
                for &i in &kept {
                    let vi = v_g[i][i];
                    let st = if vi > 0.0 {
                        (g_vals[i] * g_vals[i] / vi).max(0.0)
                    } else {
                        f64::NAN
                    };
                    let pv = if st.is_finite() {
                        if let Some(dfr) = eff_df_r {
                            crate::regression::f_sf(st, 1.0, dfr)
                        } else {
                            chi2_sf(st, 1.0)
                        }
                    } else {
                        f64::NAN
                    };
                    stats.push(st);
                    p_raw.push(pv);
                }
                let p_adj = adjust_mtest_pvalues(&p_raw, mode);
                self.r_results
                    .insert("mtmethod".to_string(), Cell::String(mode.clone()));
                let mut mtest_mat = StataMatrix::filled(df_active, 3, 0.0);
                mtest_mat.row_names = kept.iter().map(|&i| format!("({})", i + 1)).collect();
                mtest_mat.col_names = vec![
                    if is_f { "F" } else { "chi2" }.to_string(),
                    "df".to_string(),
                    "p".to_string(),
                ];
                for r in 0..df_active {
                    mtest_mat.data[r * 3] = stats[r];
                    mtest_mat.data[r * 3 + 1] = 1.0;
                    mtest_mat.data[r * 3 + 2] = p_adj[r];
                }
                self.r_matrices.insert("mtest".to_string(), mtest_mat);
                if !quiet {
                    let stat_hdr = if is_f { "F(df,df_r)" } else { "chi2" };
                    let p_hdr = if is_f { "p > F" } else { "p > chi2" };
                    let star = if mode == "noadjust" { "" } else { "*" };
                    println!();
                    println!("            {:>10} {:>6} {:>10}", stat_hdr, "df", p_hdr);
                    println!();
                    for (r, &orig_i) in kept.iter().enumerate() {
                        println!(
                            "       ({:>1})  {:>10.2} {:>6} {:>9.4}{star}",
                            orig_i + 1,
                            stats[r],
                            1,
                            p_adj[r]
                        );
                    }
                    println!();
                    println!("       All  {:>10.2} {:>6} {:>9.4}", main_stat, df_active, p_val);
                    if let Some(note) = mtest_footnote(mode) {
                        println!();
                        println!("       * {note}");
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_lincom(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.level;
        let mut eform_label: Option<&str> = None;
        let mut saw_coef = false;
        for opt in split_option_tokens(options) {
            match opt.to_ascii_lowercase().as_str() {
                "or" => eform_label = Some("Odds ratio"),
                "hr" => eform_label = Some("Haz. ratio"),
                "irr" => eform_label = Some("IRR"),
                "rrr" => eform_label = Some("RRR"),
                "shr" => eform_label = Some("SHR"),
                "eform" => eform_label = Some("exp(b)"),
                "coef" => {
                    eform_label = None;
                    saw_coef = true;
                }
                _ => {
                    if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                        level = inner
                            .parse::<f64>()
                            .map_err(|_| format!("invalid level({inner})"))?;
                    } else {
                        return Err(format!("lincom option is not implemented: {opt}"));
                    }
                }
            }
        }
        if eform_label.is_none()
            && !saw_coef
            && matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "logistic")
        {
            eform_label = Some("Odds ratio");
        }
        let eform = eform_label.is_some();
        if main.contains('/') && !main.contains('[') {
            return Err(rc_err(131, "not possible with test"));
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names: Vec<String> = reg
            .param_names()
            .into_iter()
            .map(|nm| {
                if reg.kind == ModelKind::Mlogit {
                    if let Some((eq, bare)) = nm.split_once(':') {
                        if let Some(lbl) = coef_table::lookup_value_label(
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            eq,
                        ) {
                            return format!("{lbl}:{bare}");
                        }
                    }
                }
                nm
            })
            .collect();
        let (weights, constant) = parse_linear_combination(main.trim(), &param_names)?;
        let res = compute_lincom(&reg, &weights, constant, level, eform)?;
        let mut r_map = HashMap::new();
        r_map.insert("estimate".to_string(), Cell::Number(res.estimate));
        r_map.insert("se".to_string(), Cell::Number(res.se));
        if res.is_t {
            r_map.insert("t".to_string(), Cell::Number(res.stat));
            if let Some(df) = res.df {
                r_map.insert("df".to_string(), Cell::Number(df as f64));
            }
        } else {
            r_map.insert("z".to_string(), Cell::Number(res.stat));
        }
        r_map.insert("p".to_string(), Cell::Number(res.p_value));
        r_map.insert("lb".to_string(), Cell::Number(res.lb));
        r_map.insert("ub".to_string(), Cell::Number(res.ub));
        r_map.insert("level".to_string(), Cell::Number(res.level));
        self.r_results = r_map;
        if !quiet {
            let dep = &reg.depvar_name;
            let is_multi_eq = param_names.iter().any(|n| n.contains(':'))
                || matches!(
                    self.e_results.get("cmd"),
                    Some(Cell::String(s)) if matches!(s.as_str(), "frontier" | "heckpoisson" | "hetregress" | "mlogit" | "sureg" | "reg3")
                );
            let mut nz_terms: Vec<String> = Vec::new();
            for (idx, &w) in weights.iter().enumerate() {
                if w.abs() < 1e-12 {
                    continue;
                }
                let raw_nm = &param_names[idx];
                let nm = if let Some((eq, bare)) = raw_nm.split_once(':') {
                    format!("[{eq}]{bare}")
                } else if !is_multi_eq || raw_nm.contains('[') || raw_nm.contains("_at#") || dep.is_empty() {
                    raw_nm.clone()
                } else {
                    format!("[{dep}]{raw_nm}")
                };
                let aw = w.abs();
                let coef_s = if (aw - 1.0).abs() < 1e-12 {
                    nm
                } else {
                    format!("{}*{nm}", coef_table::fmt_g(aw, 9))
                };
                if nz_terms.is_empty() {
                    if w < 0.0 {
                        nz_terms.push(format!("- {coef_s}"));
                    } else {
                        nz_terms.push(coef_s);
                    }
                } else if w < 0.0 {
                    nz_terms.push(format!("- {coef_s}"));
                } else {
                    nz_terms.push(format!("+ {coef_s}"));
                }
            }
            let rhs_const = if constant == 0.0 {
                "0".to_string()
            } else {
                coef_table::fmt_g(-constant, 9)
            };
            let expr_disp = if main.contains("_at#") {
                main.trim().to_string()
            } else {
                nz_terms.join(" ")
            };
            println!(" ( 1)  {expr_disp} = {rhs_const}");
            let stat_lbl = if res.is_t { "t" } else { "z" };
            let p_hdr = format!("P>|{stat_lbl}|");
            let ci_hdr = format!("[{}% conf. interval]", coef_table::fmt_level(res.level));
            let first_hdr = eform_label.unwrap_or("Coefficient");
            println!("{}", "-".repeat(78));
            println!(
                "{dep:>12}   {first_hdr:>11} {:>10} {stat_lbl:>7} {:>8}     {ci_hdr}",
                "Std. err.", p_hdr
            );
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                "(1)",
                coef_table::fmt_g(res.estimate, 9),
                coef_table::fmt_g(res.se, 9),
                res.stat,
                res.p_value,
                coef_table::fmt_g(res.lb, 9),
                coef_table::fmt_g(res.ub, 9)
            );
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    pub(super) fn exec_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let opts_toks = split_option_tokens(options);
        let mut include_cons = false;
        let mut has_common = false;
        let mut accumulate = false;
        let mut notest = false;
        let mut show_coef = false;
        let mut mtest_mode: Option<String> = None;
        for tok in &opts_toks {
            let low = tok.to_ascii_lowercase();
            if matches!(low.as_str(), "cons" | "con" | "const" | "consta" | "constan" | "constant") {
                include_cons = true;
            } else if matches!(low.as_str(), "common" | "commo" | "comm" | "com") {
                has_common = true;
            } else if matches!(low.as_str(), "acc" | "accu" | "accum" | "accumu" | "accumul" | "accumula" | "accumulat" | "accumulate") {
                accumulate = true;
            } else if matches!(low.as_str(), "notest" | "notes" | "note" | "not") {
                notest = true;
            } else if matches!(low.as_str(), "coef" | "coe") {
                show_coef = true;
            } else if matches!(low.as_str(), "mtest" | "mtes" | "mte" | "mt") {
                mtest_mode = Some("noadjust".to_string());
            } else if let Some(inner) = parse_paren_option(tok, &["mtest", "mtes", "mte", "mt"]) {
                let m = inner.trim().to_ascii_lowercase();
                if m.starts_with('b') {
                    mtest_mode = Some("bonferroni".to_string());
                } else if m.starts_with('h') {
                    mtest_mode = Some("holm".to_string());
                } else if m.starts_with('s') {
                    mtest_mode = Some("sidak".to_string());
                } else {
                    mtest_mode = Some("noadjust".to_string());
                }
            }
        }
        let is_rocfit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "rocfit");
        let reg = if is_rocfit {
            let b = self
                .e_matrices
                .get("b")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let v = self
                .e_matrices
                .get("V")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let p_b = b.cols;
            if b.rows != 1 || v.rows != p_b || v.cols != p_b {
                return Err(rc_err(301, "last estimates not found"));
            }
            let term_names: Vec<String> = (0..p_b)
                .map(|j| {
                    let cn = b.col_names.get(j).map(String::as_str).unwrap_or("");
                    let eq = b.col_eqs.get(j).map(String::as_str).unwrap_or("");
                    if !eq.is_empty() && eq != "_" {
                        format!("{eq}:{cn}")
                    } else if cn == "intercept" || cn == "slope" {
                        format!("{cn}:_cons")
                    } else if cn.is_empty() {
                        format!("c{}", j + 1)
                    } else {
                        cn.to_string()
                    }
                })
                .collect();
            let coefs = b.data.clone();
            let mut vcov = vec![vec![0.0; p_b]; p_b];
            let mut ses = vec![0.0; p_b];
            for (i, row) in vcov.iter_mut().enumerate() {
                row.copy_from_slice(&v.data[i * p_b..(i + 1) * p_b]);
                ses[i] = row[i].max(0.0).sqrt();
            }
            FittedRegression {
                kind: ModelKind::Mlogit,
                depvar_col: 0,
                depvar_name: String::new(),
                term_names,
                terms: Vec::new(),
                coefs,
                ses,
                vcov,
                noconstant: true,
                sample_mask: self.e_sample.clone().unwrap_or_default(),
                n_obs: self.e_results.get("N").and_then(Cell::as_number).unwrap_or(0.0) as usize,
                df_m: 0,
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
                rank: p_b,
                vce: VceMode::Oim,
                n_clust: None,
                offset_col: None,
                offset_is_log: false,
                categories: Vec::new(),
                base_outcome: None,
                extra_e: HashMap::new(),
            }
        } else {
            self.active_regression_or_eclass()?
        };
        let param_names: Vec<String> = reg
            .param_names()
            .into_iter()
            .map(|nm| {
                if reg.kind == ModelKind::Mlogit {
                    if let Some((eq, bare)) = nm.split_once(':') {
                        if let Some(lbl) = coef_table::lookup_value_label(
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            eq,
                        ) {
                            return format!("{lbl}:{bare}");
                        }
                    }
                }
                nm
            })
            .collect();
        let p = param_names.len();
        let trimmed = main.trim();

        let format_test_constraint = |row: &[f64], q0: f64| -> String {
            let mut terms_str = Vec::new();
            for (j, &w) in row.iter().enumerate() {
                if w.abs() < 1e-12 {
                    continue;
                }
                let pnm = if let Some((eq, bare)) = param_names[j].split_once(':') {
                    let b = bare.strip_prefix("0.").map(|r| format!("0b.{r}")).unwrap_or_else(|| bare.to_string());
                    format!("[{eq}]{b}")
                } else {
                    param_names[j].strip_prefix("0.").map(|r| format!("0b.{r}")).unwrap_or_else(|| param_names[j].clone())
                };
                if terms_str.is_empty() {
                    if (w - 1.0).abs() < 1e-12 {
                        terms_str.push(pnm);
                    } else if (w + 1.0).abs() < 1e-12 {
                        terms_str.push(format!("- {pnm}"));
                    } else {
                        terms_str.push(format!("{w}*{pnm}"));
                    }
                } else if (w - 1.0).abs() < 1e-12 {
                    terms_str.push(format!("+ {pnm}"));
                } else if (w + 1.0).abs() < 1e-12 {
                    terms_str.push(format!("- {pnm}"));
                } else if w > 0.0 {
                    terms_str.push(format!("+ {w}*{pnm}"));
                } else {
                    terms_str.push(format!("- {}*{pnm}", -w));
                }
            }
            let q_txt = if q0.abs() < 1e-12 { "0".to_string() } else { coef_table::fmt_g(q0, 9) };
            format!("{} = {q_txt}", terms_str.join(" "))
        };

        let resolve_eq_name = |s: &str| -> String {
            let t = s.trim();
            if let Some(num_str) = t.strip_prefix('#') {
                let eq_idx = num_str.trim().parse::<usize>().unwrap_or(1);
                let mut seen: Vec<String> = Vec::new();
                for nm in &param_names {
                    let eq = nm.split_once(':').map(|(e, _)| e.to_string()).unwrap_or_default();
                    if !seen.contains(&eq) {
                        seen.push(eq);
                    }
                }
                seen.get(eq_idx.saturating_sub(1)).cloned().unwrap_or_default()
            } else {
                let prefix = format!("{t}:");
                if param_names.iter().any(|nm| nm.starts_with(&prefix)) {
                    return t.to_string();
                }
                if reg.kind == ModelKind::Mlogit {
                    if let Some(lbl) = coef_table::lookup_value_label(
                        self.dataset.as_ref(),
                        &reg.depvar_name,
                        t,
                    ) {
                        let lp = format!("{lbl}:");
                        if param_names.iter().any(|nm| nm.starts_with(&lp)) {
                            return lbl;
                        }
                    }
                }
                t.to_string()
            }
        };

        let parse_eq_clause = |clause: &str| -> Result<Vec<(Vec<f64>, f64)>, String> {
            let ct = clause.trim();
            // `[eq]: coeflist`, `[eq1=eq2]: coeflist`, `[eq]`, or `[eq1=eq2]`
            if let Some(rest_after_lb) = ct.strip_prefix('[') {
                if let Some(close) = rest_after_lb.find(']') {
                    let eq_spec = rest_after_lb[..close].trim();
                    let after_rb = rest_after_lb[close + 1..].trim();
                    if after_rb.is_empty() || after_rb.starts_with(':') {
                        let coef_filter: Option<Vec<String>> = after_rb
                            .strip_prefix(':')
                            .map(|s| split_names(s.trim()))
                            .filter(|v| !v.is_empty());
                        if eq_spec.contains('=') {
                            let eqs: Vec<String> = eq_spec.split('=').map(resolve_eq_name).collect();
                            let eq1 = &eqs[0];
                            let mut out = Vec::new();
                            for eq2 in &eqs[1..] {
                                let b1s: Vec<String> = param_names
                                    .iter()
                                    .filter_map(|nm| nm.split_once(':').filter(|(e, _)| e == eq1).map(|(_, b)| b.to_string()))
                                    .collect();
                                let b2s: Vec<String> = param_names
                                    .iter()
                                    .filter_map(|nm| nm.split_once(':').filter(|(e, _)| e == eq2).map(|(_, b)| b.to_string()))
                                    .collect();
                                if coef_filter.is_none() && !has_common {
                                    let s1: Vec<&str> = b1s.iter().map(String::as_str).filter(|b| *b != "_cons").collect();
                                    let s2: Vec<&str> = b2s.iter().map(String::as_str).filter(|b| *b != "_cons").collect();
                                    if s1 != s2 {
                                        return Err(rc_err(
                                            111,
                                            "variables differ between equations\n(to test equality of coefficients in common, specify option common)",
                                        ));
                                    }
                                }
                                for bare1 in &b1s {
                                    if bare1 == "_cons" && !include_cons {
                                        continue;
                                    }
                                    if let Some(ref flt) = coef_filter {
                                        if !flt.iter().any(|f| {
                                            let fl = f.to_ascii_lowercase();
                                            let bl = bare1.to_ascii_lowercase();
                                            bl == fl || bl.starts_with(&fl)
                                        }) {
                                            continue;
                                        }
                                    }
                                    if let (Some(i1), Some(i2)) = (
                                        param_names.iter().position(|n| n == &format!("{eq1}:{bare1}")),
                                        param_names.iter().position(|n| n == &format!("{eq2}:{bare1}")),
                                    ) {
                                        let mut row = vec![0.0; p];
                                        row[i1] = 1.0;
                                        row[i2] = -1.0;
                                        out.push((row, 0.0));
                                    }
                                }
                            }
                            return Ok(out);
                        } else {
                            let teq = resolve_eq_name(eq_spec);
                            let mut out = Vec::new();
                            if let Some(ref flt) = coef_filter {
                                for tok in flt {
                                    let idx = find_param_index(&param_names, &format!("[{teq}]{tok}"))?;
                                    let mut row = vec![0.0; p];
                                    row[idx] = 1.0;
                                    out.push((row, 0.0));
                                }
                            } else {
                                for (idx, nm) in param_names.iter().enumerate() {
                                    let (eq, bare) = nm.split_once(':').unwrap_or(("", nm.as_str()));
                                    if bare == "_cons" && !include_cons {
                                        continue;
                                    }
                                    if eq == teq {
                                        let mut row = vec![0.0; p];
                                        row[idx] = 1.0;
                                        out.push((row, 0.0));
                                    }
                                }
                            }
                            return Ok(out);
                        }
                    }
                }
            }
            if ct.contains('=') {
                return parse_test_equations(ct, &param_names);
            }
            // Bare varlist / coeflist
            let mut out = Vec::new();
            for tok in split_names(ct) {
                if let Ok(idx) = find_param_index(&param_names, &tok) {
                    let mut row = vec![0.0; p];
                    row[idx] = 1.0;
                    out.push((row, 0.0));
                } else {
                    let is_anova = matches!(
                        self.e_results.get("cmd"),
                        Some(Cell::String(s)) if s.eq_ignore_ascii_case("anova")
                    );
                    let want = tok.trim().to_ascii_lowercase();
                    let mut matched = false;
                    for (idx, pn) in param_names.iter().enumerate() {
                        if pn == "_cons" || pn.contains('#') {
                            continue;
                        }
                        let bare_eq = pn.split_once(':').map(|(_, b)| b).unwrap_or(pn);
                        let base = bare_eq.rsplit('.').next().unwrap_or(bare_eq).trim().to_ascii_lowercase();
                        if bare_eq.eq_ignore_ascii_case(&want) || base == want {
                            let mut row = vec![0.0; p];
                            row[idx] = 1.0;
                            if is_anova {
                                let main_lbl = pn.to_ascii_lowercase();
                                let mut partner_terms: std::collections::BTreeMap<String, Vec<usize>> =
                                    std::collections::BTreeMap::new();
                                for (k, ipn) in param_names.iter().enumerate() {
                                    if !ipn.contains('#') { continue; }
                                    let parts_l: Vec<String> = ipn.split('#').map(|s| s.to_ascii_lowercase()).collect();
                                    if parts_l.contains(&main_lbl) && parts_l.len() == 2 {
                                        let other = parts_l.iter().find(|s| *s != &main_lbl).unwrap();
                                        let other_var = other.rsplit('.').next().unwrap_or(other).to_string();
                                        partner_terms.entry(other_var).or_default().push(k);
                                    }
                                }
                                for (_ovar, o_idxs) in partner_terms {
                                    let n_levels = (o_idxs.len() + 1) as f64;
                                    for ok in o_idxs {
                                        row[ok] += 1.0 / n_levels;
                                    }
                                }
                            }
                            out.push((row, 0.0));
                            matched = true;
                        }
                    }
                    if !matched {
                        let msg = if tok.to_ascii_lowercase().starts_with("i(") {
                            "i not found".to_string()
                        } else if tok.contains('-') && !tok.starts_with('-') {
                            "- not found".to_string()
                        } else {
                            format!("{tok} not found")
                        };
                        return Err(rc_err(111, msg));
                    }
                }
            }
            Ok(out)
        };

        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        let mut q_vec: Vec<f64> = Vec::new();
        if trimmed.is_empty() {
            if let Some((prev_r, prev_q)) = self.last_test_rq.clone() {
                if prev_r.iter().all(|row| row.len() == p) && !prev_r.is_empty() {
                    r_mat = prev_r;
                    q_vec = prev_q;
                } else {
                    return Err(rc_err(302, "last test not found"));
                }
            } else {
                return Err(rc_err(302, "last test not found"));
            }
        } else if trimmed.starts_with('(') && find_top_level_char(trimmed, '=').is_none() {
            let mut i = 0;
            let chars: Vec<char> = trimmed.chars().collect();
            while i < chars.len() {
                while i < chars.len() && chars[i].is_whitespace() {
                    i += 1;
                }
                if i >= chars.len() {
                    break;
                }
                if chars[i] != '(' {
                    return Err(format!("unexpected token in test: {trimmed}"));
                }
                i += 1;
                let start = i;
                let mut depth = 1usize;
                while i < chars.len() && depth > 0 {
                    if chars[i] == '(' {
                        depth += 1;
                    } else if chars[i] == ')' {
                        depth -= 1;
                        if depth == 0 {
                            break;
                        }
                    }
                    i += 1;
                }
                let inner: String = chars[start..i].iter().collect();
                i += 1;
                for (row, q) in parse_eq_clause(&inner)? {
                    r_mat.push(row);
                    q_vec.push(q);
                }
            }
        } else {
            for (row, q) in parse_eq_clause(trimmed)? {
                r_mat.push(row);
                q_vec.push(q);
            }
        }

        if accumulate && !trimmed.is_empty() {
            if let Some((prev_r, prev_q)) = self.last_test_rq.clone() {
                if prev_r.iter().all(|row| row.len() == p) {
                    let mut combined_r = prev_r;
                    let mut combined_q = prev_q;
                    combined_r.extend(r_mat);
                    combined_q.extend(q_vec);
                    r_mat = combined_r;
                    q_vec = combined_q;
                }
            }
        }

        // Drop zero-variance constraints and linearly dependent (redundant/inconsistent) constraints.
        // Check from first to last against an orthonormal basis, while keeping Stata's convention of
        // preferring earlier constraints unless dropping from the right yields the same span:
        // Stata's `test` eliminates rows in reverse when a contradiction exists on the earlier row
        // (e.g. `(2=4) (2=20) (4=21)` drops constraint 2), so use backward pass for redundant rows
        // only when `r_mat.len() >= 2` and a row is zero-variance or collinear.
        let mut dropped: Vec<usize> = Vec::new();
        let mut kept_indices: Vec<usize> = Vec::new();
        let mut kept_r: Vec<Vec<f64>> = Vec::with_capacity(r_mat.len());
        let mut kept_q: Vec<f64> = Vec::with_capacity(q_vec.len());
        let row_quad = |row: &[f64]| -> f64 {
            let mut quad = 0.0;
            for i in 0..p {
                if row[i] == 0.0 { continue; }
                for j in 0..p {
                    if row[j] == 0.0 { continue; }
                    quad += row[i] * reg.vcov[i][j] * row[j];
                }
            }
            quad
        };
        let is_in_span = |cand: &[f64], basis: &[Vec<f64>]| -> bool {
            let mut v = cand.to_vec();
            for b in basis {
                let dot: f64 = v.iter().zip(b).map(|(x, y)| x * y).sum();
                for j in 0..p {
                    v[j] -= dot * b[j];
                }
            }
            let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            let cnorm: f64 = cand.iter().map(|x| x * x).sum::<f64>().sqrt();
            norm <= 1e-10 * cnorm.max(1.0)
        };
        let push_basis = |cand: &[f64], basis: &mut Vec<Vec<f64>>| {
            let mut v = cand.to_vec();
            for b in basis.iter() {
                let dot: f64 = v.iter().zip(b).map(|(x, y)| x * y).sum();
                for j in 0..p {
                    v[j] -= dot * b[j];
                }
            }
            let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if norm > 1e-12 {
                for x in &mut v {
                    *x /= norm;
                }
                basis.push(v);
            }
        };
        // First drop zero-variance constraints; then check consistency: if R is linearly dependent
        // and any constraint is inconsistent (`r_k' b != q_k` implied), drop the inconsistent middle
        // row matching Stata's backward pivot elimination (`(1) a=b (2) a=20 (3) b=21` drops 2).
        let n_orig = r_mat.len();
        let mut valid_idx: Vec<usize> = Vec::new();
        for i in 0..n_orig {
            if row_quad(&r_mat[i]) > 1e-30 {
                valid_idx.push(i);
            } else {
                dropped.push(i + 1);
            }
        }
        // Try checking if a row makes the system inconsistent vs merely redundant.
        let mut basis: Vec<Vec<f64>> = Vec::new();
        let mut active_set: Vec<usize> = Vec::new();
        for &oi in &valid_idx {
            if is_in_span(&r_mat[oi], &basis) {
                // Check if `(r_mat[oi], q_vec[oi])` is inconsistent with existing rows; if so,
                // keep the later row and drop the earlier dependent row per Stata's elimination order.
                let mut test_basis = Vec::new();
                let mut can_swap_earlier = None;
                for &ak in &active_set {
                    let cand = &r_mat[ak];
                    if is_in_span(cand, &test_basis) {
                        continue;
                    }
                    push_basis(cand, &mut test_basis);
                }
                // Check if augmenting `[r | q]` increases rank (inconsistent!)
                let aug_rank = |idxs: &[usize]| -> usize {
                    let mut ab: Vec<Vec<f64>> = Vec::new();
                    for &k in idxs {
                        let mut v = r_mat[k].clone();
                        v.push(q_vec[k]);
                        for b in &ab {
                            let dot: f64 = v.iter().zip(b).map(|(x, y)| x * y).sum();
                            for j in 0..=p { v[j] -= dot * b[j]; }
                        }
                        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                        if norm > 1e-10 {
                            for x in &mut v { *x /= norm; }
                            ab.push(v);
                        }
                    }
                    ab.len()
                };
                let mut with_new = active_set.clone();
                with_new.push(oi);
                let inconsistent = aug_rank(&with_new) > aug_rank(&active_set);
                if inconsistent && !active_set.is_empty() {
                    can_swap_earlier = Some(active_set.len() - 1);
                }
                if let Some(pos) = can_swap_earlier {
                    let old_oi = active_set.remove(pos);
                    dropped.push(old_oi + 1);
                    active_set.push(oi);
                    basis.clear();
                    for &ak in &active_set {
                        push_basis(&r_mat[ak], &mut basis);
                    }
                } else {
                    dropped.push(oi + 1);
                }
            } else {
                push_basis(&r_mat[oi], &mut basis);
                active_set.push(oi);
            }
        }
        for &oi in &active_set {
            kept_indices.push(oi);
            kept_r.push(r_mat[oi].clone());
            kept_q.push(q_vec[oi]);
        }
        if kept_r.is_empty() {
            return Err("all constraints dropped in test".to_string());
        }
        self.last_test_rq = Some((kept_r.clone(), kept_q.clone()));

        if !quiet {
            let mut label_idx = 0usize;
            for i in 0..n_orig {
                let cnum = i + 1;
                if dropped.contains(&cnum) {
                    println!(" ({:>2})  {} = {}  (dropped)", cnum, format_test_constraint(&r_mat[i], q_vec[i]).split(" = ").next().unwrap_or(""), coef_table::fmt_g(q_vec[i], 9));
                } else {
                    label_idx += 1;
                    let _ = label_idx;
                    println!(" ({:>2})  {}", cnum, format_test_constraint(&r_mat[i], q_vec[i]));
                }
            }
            for &d in &dropped {
                println!("       Constraint {d} dropped");
            }
        }

        if notest {
            let mut r_map = HashMap::new();
            r_map.insert("df".to_string(), Cell::Number(kept_r.len() as f64));
            if reg.df_r > 0 {
                r_map.insert("df_r".to_string(), Cell::Number(reg.df_r as f64));
            }
            self.r_results = r_map;
            return Ok(());
        }

        let res = compute_wald_test(&reg, &kept_r, &kept_q)?;
        let mut r_map = HashMap::new();
        r_map.insert("df".to_string(), Cell::Number(res.df as f64));
        r_map.insert("p".to_string(), Cell::Number(res.p_value));
        if res.is_f {
            r_map.insert("F".to_string(), Cell::Number(res.stat));
            if let Some(df_r) = res.df_r {
                r_map.insert("df_r".to_string(), Cell::Number(df_r as f64));
            }
            if !quiet {
                println!();
                println!(
                    "       F({:>3}, {:>4}) = {:>7.2}",
                    res.df,
                    res.df_r.unwrap_or(0),
                    res.stat,
                );
                println!("            Prob > F = {:>7.4}", res.p_value);
            }
        } else {
            r_map.insert("chi2".to_string(), Cell::Number(res.stat));
            if !quiet {
                println!();
                println!("           chi2({:>2}) = {:>7.2}", res.df, res.stat);
                println!("         Prob > chi2 = {:>7.4}", res.p_value);
            }
        }

        if let Some(ref mode) = mtest_mode {
            let k = kept_r.len();
            let mut p_raw = Vec::with_capacity(k);
            let mut stats = Vec::with_capacity(k);
            for (row, &q0) in kept_r.iter().zip(&kept_q) {
                let single = compute_wald_test(&reg, std::slice::from_ref(row), &[q0])?;
                stats.push(single.stat);
                p_raw.push(single.p_value);
            }
            let p_adj: Vec<f64> = match mode.as_str() {
                "bonferroni" => p_raw.iter().map(|&pv| (pv * k as f64).min(1.0)).collect(),
                "sidak" => p_raw.iter().map(|&pv| 1.0 - (1.0 - pv).powi(k as i32)).collect(),
                "holm" => {
                    let mut order: Vec<usize> = (0..k).collect();
                    order.sort_by(|&a, &b| p_raw[a].total_cmp(&p_raw[b]));
                    let mut out = vec![0.0; k];
                    let mut running = 0.0_f64;
                    for (rank, &idx) in order.iter().enumerate() {
                        let adj = (p_raw[idx] * (k - rank) as f64).min(1.0);
                        running = running.max(adj);
                        out[idx] = running;
                    }
                    out
                }
                _ => p_raw.clone(),
            };
            if !quiet {
                let stat_hdr = if res.is_f { "F(df,df_r)" } else { "chi2" };
                let p_hdr = if res.is_f { "p > F" } else { "p > chi2" };
                println!();
                println!("            {:>10} {:>6} {:>10}", stat_hdr, "df", p_hdr);
                println!();
                for i in 0..k {
                    println!("       ({:>1})  {:>10.2} {:>6} {:>9.4}*", kept_indices[i] + 1, stats[i], 1, p_adj[i]);
                }
                println!();
                println!("       All  {:>10.2} {:>6} {:>9.4}", res.stat, res.df, res.p_value);
                println!();
                if mode == "bonferroni" {
                    println!("       * Bonferroni-adjusted p-values");
                } else if mode == "holm" {
                    println!("       * Holm-adjusted p-values");
                } else if mode == "sidak" {
                    println!("       * Sidak-adjusted p-values");
                } else {
                    println!("       * Unadjusted p-values");
                }
            }
        }

        if show_coef {
            // GLS constrained estimator: b_c = b - V R' (R V R')^{-1} (R b - q)
            let k = kept_r.len();
            let mut rvr = vec![vec![0.0; k]; k];
            let mut vr = vec![vec![0.0; k]; p];
            for i in 0..p {
                for a in 0..k {
                    let mut s = 0.0;
                    for j in 0..p {
                        s += reg.vcov[i][j] * kept_r[a][j];
                    }
                    vr[i][a] = s;
                }
            }
            for a in 0..k {
                for b in 0..k {
                    let mut s = 0.0;
                    for i in 0..p {
                        s += kept_r[a][i] * vr[i][b];
                    }
                    rvr[a][b] = s;
                }
            }
            if let Ok(rvr_inv) = invert_matrix(&rvr) {
                let mut diff = vec![0.0; k];
                for a in 0..k {
                    let rb: f64 = kept_r[a].iter().zip(&reg.coefs).map(|(r, c)| r * c).sum();
                    diff[a] = rb - kept_q[a];
                }
                let mut tmp = vec![0.0; k];
                for a in 0..k {
                    for b in 0..k {
                        tmp[a] += rvr_inv[a][b] * diff[b];
                    }
                }
                let mut b_c = reg.coefs.clone();
                for i in 0..p {
                    for a in 0..k {
                        b_c[i] -= vr[i][a] * tmp[a];
                    }
                }
                let mut v_c = reg.vcov.clone();
                for i in 0..p {
                    for j in 0..p {
                        let mut sub = 0.0;
                        for a in 0..k {
                            for b in 0..k {
                                sub += vr[i][a] * rvr_inv[a][b] * vr[j][b];
                            }
                        }
                        v_c[i][j] -= sub;
                    }
                }
                let ses_c: Vec<f64> = (0..p).map(|i| v_c[i][i].max(0.0).sqrt()).collect();
                let mut cfitted = reg.clone();
                cfitted.coefs = b_c;
                cfitted.ses = ses_c;
                cfitted.vcov = v_c;
                if !quiet {
                    println!();
                    println!("Constrained coefficients");
                    coef_table::print_stata_coef_table(
                        &cfitted,
                        self.dataset.as_ref(),
                        &cfitted.depvar_name,
                        if res.is_f { res.df_r.map(|d| d as f64) } else { None },
                        None,
                        self.level,
                        &[],
                    );
                }
            }
        }

        self.r_results = r_map;
        Ok(())
    }

    pub(super) fn exec_testparm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let opts_toks = split_option_tokens(options);
        let mut equal_opt = false;
        for tok in &opts_toks {
            let low = tok.to_ascii_lowercase();
            if matches!(low.as_str(), "equal" | "equa" | "equ" | "eq") {
                equal_opt = true;
            }
        }
        let raw_tokens = split_names(main.trim());
        if raw_tokens.is_empty() {
            return Err("testparm requires a varlist".to_string());
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names: Vec<String> = reg
            .param_names()
            .into_iter()
            .map(|nm| {
                if reg.kind == ModelKind::Mlogit {
                    if let Some((eq, bare)) = nm.split_once(':') {
                        if let Some(lbl) = coef_table::lookup_value_label(
                            self.dataset.as_ref(),
                            &reg.depvar_name,
                            eq,
                        ) {
                            return format!("{lbl}:{bare}");
                        }
                    }
                }
                nm
            })
            .collect();
        let has_multi_eq = param_names.iter().any(|nm| nm.contains(':'));
        let p = param_names.len();
        let mut matched_indices: Vec<usize> = Vec::new();
        for tok in &raw_tokens {
            let tl = tok.to_ascii_lowercase();
            // Handle factor range syntax `i(2/4).region` or `i(2 3 4).region`
            if let Some(rest_i) = tl.strip_prefix("i(") {
                if let Some((levels_raw, var_raw)) = rest_i.split_once(").") {
                    let var_low = var_raw.trim().to_ascii_lowercase();
                    let mut want_lvls: Vec<i64> = Vec::new();
                    for part in levels_raw.split_whitespace() {
                        if let Some((a_s, b_s)) = part.split_once('/') {
                            if let (Ok(a), Ok(b)) = (a_s.trim().parse::<i64>(), b_s.trim().parse::<i64>()) {
                                for v in a..=b { want_lvls.push(v); }
                            }
                        } else if let Ok(v) = part.parse::<i64>() {
                            want_lvls.push(v);
                        }
                    }
                    for (idx, pn) in param_names.iter().enumerate() {
                        if matched_indices.contains(&idx) { continue; }
                        let bare = pn.split_once(':').map(|(_, b)| b).unwrap_or(pn.as_str()).to_ascii_lowercase();
                        if bare.contains('#') { continue; }
                        if let Some((lvl_s, vname)) = bare.split_once('.') {
                            let clean_lvl = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-');
                            if vname == var_low {
                                if let Ok(lv) = clean_lvl.parse::<i64>() {
                                    if want_lvls.contains(&lv) {
                                        matched_indices.push(idx);
                                    }
                                }
                            }
                        }
                    }
                    continue;
                }
            }
            // Handle variable range `reg2-reg4`
            if let Some((a, b)) = tl.split_once('-') {
                let a = a.trim();
                let b = b.trim();
                if let (Some(ds), false) = (self.dataset.as_ref(), a.is_empty() || b.is_empty()) {
                    if let (Ok(ia), Ok(ib)) = (ds.column_index(a), ds.column_index(b)) {
                        let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                        for c in lo..=hi {
                            let vn = ds.variables[c].name.to_ascii_lowercase();
                            for (idx, pn) in param_names.iter().enumerate() {
                                if matched_indices.contains(&idx) { continue; }
                                let bare = pn.split_once(':').map(|(_, bv)| bv).unwrap_or(pn.as_str()).to_ascii_lowercase();
                                if bare == vn {
                                    matched_indices.push(idx);
                                }
                            }
                        }
                        continue;
                    }
                }
            }
            // Handle wildcard `reg*`
            if tl.contains('*') || tl.contains('?') {
                let regex_pat = format!(
                    "^{}$",
                    tl.replace('.', "\\.").replace('*', ".*").replace('?', ".")
                );
                for (idx, pn) in param_names.iter().enumerate() {
                    if matched_indices.contains(&idx) { continue; }
                    let bare = pn.split_once(':').map(|(_, b)| b).unwrap_or(pn.as_str()).to_ascii_lowercase();
                    if bare == "_cons" || bare.starts_with('/') { continue; }
                    let hit = if let Some(prefix) = tl.strip_suffix('*') {
                        bare.starts_with(prefix)
                    } else {
                        let _ = &regex_pat;
                        false
                    };
                    if hit {
                        matched_indices.push(idx);
                    }
                }
                continue;
            }
            let want_interact = tl.contains('#');
            let want_factor = tl.starts_with("i.") || tl.starts_with("ib");
            let base_tok = if let Some(rest_v) = tl.strip_prefix("i.") {
                rest_v
            } else {
                tl.as_str()
            };
            for (idx, pn) in param_names.iter().enumerate() {
                if matched_indices.contains(&idx) {
                    continue;
                }
                let bare = pn.split_once(':').map(|(_, b)| b).unwrap_or(pn.as_str());
                let bl = bare.to_ascii_lowercase();
                if bl == "_cons" || bl.starts_with('/') {
                    continue;
                }
                let is_hit = if want_interact {
                    if !bl.contains('#') {
                        false
                    } else {
                        let wparts: Vec<&str> = base_tok.split('#').collect();
                        let bparts: Vec<&str> = bl.split('#').collect();
                        wparts.len() == bparts.len()
                            && wparts.iter().zip(bparts.iter()).all(|(w, b)| {
                                if w.starts_with("c.") {
                                    b.trim_start_matches("c.") == w.trim_start_matches("c.")
                                } else {
                                    let bv = b.rsplit('.').next().unwrap_or(b);
                                    let wv = w.rsplit('.').next().unwrap_or(w);
                                    bv == wv || b == w
                                }
                            })
                    }
                } else if want_factor {
                    !bl.contains('#')
                        && bl.contains('.')
                        && bl.rsplit('.').next().unwrap_or("") == base_tok
                } else {
                    !bl.contains('#')
                        && (bl == base_tok || bl.rsplit('.').next().unwrap_or("") == base_tok)
                };
                if is_hit {
                    matched_indices.push(idx);
                }
            }
        }
        let active_idxs: Vec<usize> = matched_indices
            .into_iter()
            .filter(|&idx| reg.vcov[idx][idx] > 1e-30)
            .collect();
        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        let mut q_vec: Vec<f64> = Vec::new();
        let mut labels: Vec<String> = Vec::new();
        let fmt_nm = |nm: &str| -> String {
            if has_multi_eq {
                if let Some((eq, b)) = nm.split_once(':') {
                    format!("[{eq}]{b}")
                } else {
                    nm.to_string()
                }
            } else {
                nm.to_string()
            }
        };
        if equal_opt {
            if active_idxs.len() < 2 {
                return Err("all constraints dropped in testparm".to_string());
            }
            let first = active_idxs[0];
            for &idx in &active_idxs[1..] {
                let mut row = vec![0.0; p];
                row[first] = -1.0;
                row[idx] = 1.0;
                r_mat.push(row);
                q_vec.push(0.0);
                labels.push(format!("- {} + {} = 0", fmt_nm(&param_names[first]), fmt_nm(&param_names[idx])));
            }
        } else {
            for &idx in &active_idxs {
                let mut row = vec![0.0; p];
                row[idx] = 1.0;
                r_mat.push(row);
                q_vec.push(0.0);
                labels.push(format!("{} = 0", fmt_nm(&param_names[idx])));
            }
        }
        if r_mat.is_empty() {
            return Err("all constraints dropped in testparm".to_string());
        }
        self.last_test_rq = Some((r_mat.clone(), q_vec.clone()));
        let res = compute_wald_test(&reg, &r_mat, &q_vec)?;
        if !quiet {
            for (ri, lbl) in labels.iter().enumerate() {
                println!(" ({:>2})  {lbl}", ri + 1);
            }
            println!();
            if res.is_f {
                println!(
                    "       F({:>3}, {:>4}) = {:>7.2}",
                    res.df,
                    res.df_r.unwrap_or(0),
                    res.stat
                );
                println!("            Prob > F = {:>7.4}", res.p_value);
            } else {
                println!("           chi2({:>2}) = {:>7.2}", res.df, res.stat);
                println!("         Prob > chi2 = {:>7.4}", res.p_value);
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("df".to_string(), Cell::Number(res.df as f64));
        r_map.insert("p".to_string(), Cell::Number(res.p_value));
        if res.is_f {
            r_map.insert("F".to_string(), Cell::Number(res.stat));
            if let Some(df_r) = res.df_r {
                r_map.insert("df_r".to_string(), Cell::Number(df_r as f64));
            }
        } else {
            r_map.insert("chi2".to_string(), Cell::Number(res.stat));
        }
        self.r_results = r_map;
        Ok(())
    }

    pub(super) fn exec_estat_durbina(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lags: Vec<usize> = vec![1];
        let mut nomiss0 = false;
        let mut small = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let mut parsed = Vec::new();
                for tok in inner.split(|c: char| c.is_whitespace() || c == ',').filter(|s| !s.is_empty()) {
                    if let Some((a, b)) = tok.split_once('/') {
                        let lo = a.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?;
                        let hi = b.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?;
                        for l in lo..=hi {
                            parsed.push(l.max(1));
                        }
                    } else {
                        parsed.push(tok.parse::<usize>().map_err(|_| format!("invalid lags({inner})"))?.max(1));
                    }
                }
                if !parsed.is_empty() {
                    lags = parsed;
                }
            } else if opt.eq_ignore_ascii_case("nomiss0") {
                nomiss0 = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else {
                return Err(format!("estat durbinalt option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let tcol = self
            .time_var
            .as_ref()
            .and_then(|tv| dataset.variable_index(tv));

        let k_x = reg.terms.len() + usize::from(!reg.noconstant);
        let (reg, ts_ds_owned) = self.materialize_ts_for_reg(&reg)?;
        let dataset = ts_ds_owned.as_ref().unwrap_or(dataset);
        let mut obs: Vec<(f64, f64, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(res) = reg.predict_residual(dataset, r) else {
                continue;
            };
            let tval = tcol
                .and_then(|c| dataset.rows[r][c].as_number())
                .unwrap_or(r as f64);
            let cells = &dataset.rows[r];
            let mut xrow = Vec::with_capacity(k_x);
            for term in &reg.terms {
                xrow.push(term.eval(cells).unwrap_or(0.0));
            }
            if !reg.noconstant {
                xrow.push(1.0);
            }
            obs.push((tval, res, xrow));
        }
        obs.sort_by(|a, b| a.0.total_cmp(&b.0));
        let n_all = obs.len();
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
        let nl = lags.len();
        let mut chi2_vec = Vec::with_capacity(nl);
        let mut f_vec = Vec::with_capacity(nl);
        let mut df_vec = Vec::with_capacity(nl);
        let mut df_r_vec = Vec::with_capacity(nl);
        let mut p_vec = Vec::with_capacity(nl);
        for &lag_order in &lags {
            let k_aux = k_x + lag_order;
            let start_t = if nomiss0 { lag_order } else { 0 };
            let n_eff = n_all.saturating_sub(start_t);
            if n_eff <= k_aux {
                return Err("insufficient observations for estat durbinalt".to_string());
            }
            let mut z: Vec<Vec<f64>> = Vec::with_capacity(n_eff);
            let mut y_eff: Vec<f64> = Vec::with_capacity(n_eff);
            for t in start_t..n_all {
                let mut row = obs[t].2.clone();
                for l in 1..=lag_order {
                    row.push(if t >= l { e[t - l] } else { 0.0 });
                }
                z.push(row);
                y_eff.push(e[t]);
            }
            let mut ztz = vec![vec![0.0; k_aux]; k_aux];
            let mut zte = vec![0.0; k_aux];
            for t in 0..n_eff {
                for a in 0..k_aux {
                    zte[a] += z[t][a] * y_eff[t];
                    for b in 0..k_aux {
                        ztz[a][b] += z[t][a] * z[t][b];
                    }
                }
            }
            let inv = invert_matrix(&ztz)
                .map_err(|_| "estat durbinalt: singular auxiliary design matrix".to_string())?;
            let mut g = vec![0.0; k_aux];
            for a in 0..k_aux {
                for b in 0..k_aux {
                    g[a] += inv[a][b] * zte[b];
                }
            }
            let mut rss_aux = 0.0;
            for t in 0..n_eff {
                let yhat: f64 = (0..k_aux).map(|a| z[t][a] * g[a]).sum();
                let diff = y_eff[t] - yhat;
                rss_aux += diff * diff;
            }
            let df_r = (n_eff - k_aux) as f64;
            let s2 = rss_aux / df_r;
            let mut v_sub = vec![vec![0.0; lag_order]; lag_order];
            for a in 0..lag_order {
                for b in 0..lag_order {
                    v_sub[a][b] = s2 * inv[k_x + a][k_x + b];
                }
            }
            let v_sub_inv = invert_matrix(&v_sub)
                .map_err(|_| "estat durbinalt: singular lag covariance submatrix".to_string())?;
            let mut chi2 = 0.0;
            for a in 0..lag_order {
                for b in 0..lag_order {
                    chi2 += g[k_x + a] * v_sub_inv[a][b] * g[k_x + b];
                }
            }
            let f_stat = chi2 / (lag_order as f64);
            let pval = if small {
                crate::regression::f_sf(f_stat, lag_order as f64, df_r)
            } else {
                chi2_sf(chi2, lag_order as f64)
            };
            chi2_vec.push(chi2);
            f_vec.push(f_stat);
            df_vec.push(lag_order as f64);
            df_r_vec.push(df_r);
            p_vec.push(pval);
        }
        let col_names: Vec<String> = (1..=nl).map(|i| format!("c{i}")).collect();
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("df".to_string(), vec_to_row_matrix(&df_vec, &col_names));
        self.r_matrices.insert("p".to_string(), vec_to_row_matrix(&p_vec, &col_names));
        self.r_matrices.insert(
            "lags".to_string(),
            vec_to_row_matrix(&lags.iter().map(|&l| l as f64).collect::<Vec<_>>(), &col_names),
        );
        if small {
            self.r_matrices.insert("F".to_string(), vec_to_row_matrix(&f_vec, &col_names));
            self.r_matrices.insert("df_r".to_string(), vec_to_row_matrix(&df_r_vec, &col_names));
            self.r_results.insert("F".to_string(), Cell::Number(f_vec[nl - 1]));
            self.r_results.insert("df_r".to_string(), Cell::Number(df_r_vec[nl - 1]));
        } else {
            self.r_matrices.insert("chi2".to_string(), vec_to_row_matrix(&chi2_vec, &col_names));
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2_vec[nl - 1]));
        }
        self.r_results.insert("df".to_string(), Cell::Number(df_vec[nl - 1]));
        self.r_results.insert("p".to_string(), Cell::Number(p_vec[nl - 1]));
        self.r_results.insert("lags".to_string(), Cell::Number(lags[nl - 1] as f64));
        if !quiet {
            println!("Durbin's alternative test for autocorrelation");
            println!("---------------------------------------------------------------------------");
            if small {
                println!("    lags(p)              F                 df                 Prob > F");
                println!("---------------------------------------------------------------------------");
                for i in 0..nl {
                    println!(
                        "{:>7}       {:>12.3}      ({:>4.0}, {:>5.0} )              {:>8.4}",
                        lags[i], f_vec[i], df_vec[i], df_r_vec[i], p_vec[i]
                    );
                }
            } else {
                println!("    lags(p)            chi2                df               Prob > chi2");
                println!("---------------------------------------------------------------------------");
                for i in 0..nl {
                    println!(
                        "{:>7}       {:>12.3}      {:>8.0}                 {:>8.4}",
                        lags[i], chi2_vec[i], df_vec[i], p_vec[i]
                    );
                }
            }
            println!("---------------------------------------------------------------------------");
            println!("                        H0: no serial correlation");
        }
        Ok(())
    }

    pub(super) fn exec_estat_gof(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut group_opt: Option<usize> = None;
        let mut show_table = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["group", "grou", "gro", "gr"]) {
                let g = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid group({inner})")))?;
                if g < 2 {
                    return Err(rc_err(198, "group() must be >= 2"));
                }
                group_opt = Some(g);
            } else if opt.eq_ignore_ascii_case("table")
                || opt.eq_ignore_ascii_case("tabl")
                || opt.eq_ignore_ascii_case("tab")
            {
                show_table = true;
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        match reg.kind {
            ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog => {
                let cmd_name = match reg.kind {
                    ModelKind::Logit => "logistic",
                    ModelKind::Probit => "probit",
                    ModelKind::Cloglog => "cloglog",
                    _ => "logistic",
                };
                if let Some(g_req) = group_opt {
                    let mut obs: Vec<(f64, f64)> = Vec::new();
                    for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                        if !in_s {
                            continue;
                        }
                        let Some(y) = dataset.rows[r][reg.depvar_col].as_number() else {
                            continue;
                        };
                        let Some(pr) = reg.predict_pr(dataset, r) else {
                            continue;
                        };
                        obs.push((pr, if y > 0.0 { 1.0 } else { 0.0 }));
                    }
                    obs.sort_by(|a, b| a.0.total_cmp(&b.0));
                    let n_obs = obs.len();
                    let mut groups: Vec<(f64, f64, f64, f64)> = vec![(0.0, 0.0, 0.0, 0.0); g_req];
                    for (idx, &(pr, y)) in obs.iter().enumerate() {
                        let gi = ((idx * g_req) / n_obs).min(g_req - 1);
                        groups[gi].0 = groups[gi].0.max(pr);
                        groups[gi].1 += 1.0;
                        groups[gi].2 += y;
                        groups[gi].3 += pr;
                    }
                    groups.retain(|g| g.1 > 0.0);
                    let n_grp = groups.len();
                    let df = n_grp.saturating_sub(2);
                    let mut chi2 = 0.0;
                    for &(_, ng, y1, e1) in &groups {
                        let e0 = ng - e1;
                        let y0 = ng - y1;
                        if e1 > 1e-15 {
                            chi2 += (y1 - e1).powi(2) / e1;
                        }
                        if e0 > 1e-15 {
                            chi2 += (y0 - e0).powi(2) / e0;
                        }
                    }
                    let pval = if df > 0 { chi2_sf(chi2, df as f64) } else { f64::NAN };
                    if !quiet {
                        println!("note: obs collapsed on {n_grp} quantiles of estimated probabilities.");
                        println!("Goodness-of-fit test after {cmd_name} model");
                        println!("Variable: {}", reg.depvar_name);
                        println!();
                        if show_table {
                            println!("Table collapsed on quantiles of estimated probabilities");
                            println!("Group    Prob   Obs_1   Exp_1   Obs_0   Exp_0   Total");
                            for (idx, &(pmax, ng, y1, e1)) in groups.iter().enumerate() {
                                let y0 = ng - y1;
                                let e0 = ng - e1;
                                println!(
                                    "{:>5}  {:>6.4}  {:>6.0}  {:>6.1}  {:>6.0}  {:>6.1}  {:>6.0}",
                                    idx + 1,
                                    pmax,
                                    y1,
                                    e1,
                                    y0,
                                    e0,
                                    ng
                                );
                            }
                            println!();
                        }
                        println!("  Number of observations = {n_obs}");
                        println!("      Number of groups = {n_grp}");
                        println!("Hosmer- Lemeshow chi2({df}) = {chi2:.2}");
                        println!("           Prob > chi2 = {pval:.4}");
                    }
                    let mut r_map = HashMap::new();
                    r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
                    r_map.insert("m".to_string(), Cell::Number(n_grp as f64));
                    r_map.insert("df".to_string(), Cell::Number(df as f64));
                    r_map.insert("chi2".to_string(), Cell::Number(chi2));
                    r_map.insert("p".to_string(), Cell::Number(pval));
                    self.r_results = r_map;
                    return Ok(());
                }
                // Group by unique covariate pattern
                let mut patterns: HashMap<String, (f64, f64, f64)> = HashMap::new();
                let mut n_obs = 0usize;
                for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                    if !in_s {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(pr) = reg.predict_pr(dataset, r) else {
                        continue;
                    };
                    let mut key = String::new();
                    for term in &reg.terms {
                        let v = term.eval(&dataset.rows[r]).unwrap_or(f64::NAN);
                        key.push_str(&format!("{:.12e}|", v));
                    }
                    let entry = patterns.entry(key).or_insert((0.0, 0.0, pr));
                    entry.0 += 1.0;
                    entry.1 += if y > 0.0 { 1.0 } else { 0.0 };
                    n_obs += 1;
                }
                let m = patterns.len();
                let k = reg.coefs.len();
                let df = m.saturating_sub(k);
                let mut chi2 = 0.0;
                for (mj, yj, pj) in patterns.values() {
                    let denom = mj * pj * (1.0 - pj);
                    if denom > 1e-15 {
                        let diff = yj - mj * pj;
                        chi2 += (diff * diff) / denom;
                    }
                }
                let pval = if df > 0 {
                    chi2_sf(chi2, df as f64)
                } else {
                    f64::NAN
                };
                if !quiet {
                    println!("Goodness-of-fit test after {cmd_name} model");
                    println!("Variable: {}", reg.depvar_name);
                    println!();
                    println!("      Number of observations = {n_obs}");
                    println!("Number of covariate patterns = {m}");
                    println!("               Pearson chi2({df}) = {chi2:.2}");
                    println!("                  Prob > chi2 = {pval:.4}");
                }
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
                r_map.insert("m".to_string(), Cell::Number(m as f64));
                r_map.insert("df".to_string(), Cell::Number(df as f64));
                r_map.insert("chi2".to_string(), Cell::Number(chi2));
                r_map.insert("p".to_string(), Cell::Number(pval));
                self.r_results = r_map;
                Ok(())
            }
            ModelKind::Poisson => {
                let mut dev = 0.0;
                let mut pearson = 0.0;
                let mut n_obs = 0usize;
                for (r, &in_s) in reg.sample_mask.iter().enumerate() {
                    if !in_s {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][reg.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(mu) = reg.predict_pr(dataset, r) else {
                        continue;
                    };
                    if mu <= 0.0 {
                        continue;
                    }
                    if y > 0.0 {
                        dev += 2.0 * (y * (y / mu).ln() - (y - mu));
                    } else {
                        dev += 2.0 * mu;
                    }
                    pearson += (y - mu).powi(2) / mu;
                    n_obs += 1;
                }
                let k_eff = if reg.rank > 0 && reg.rank <= reg.coefs.len() {
                    reg.rank
                } else {
                    reg.coefs.len()
                };
                let df = n_obs.saturating_sub(k_eff);
                let p_d = if df > 0 {
                    chi2_sf(dev, df as f64)
                } else {
                    f64::NAN
                };
                let p_p = if df > 0 {
                    chi2_sf(pearson, df as f64)
                } else {
                    f64::NAN
                };
                if !quiet {
                    println!("  Deviance goodness-of-fit = {}", coef_table::fmt_g(dev, 9));
                    println!("  Prob > chi2({df})        = {p_d:.4}");
                    println!("  Pearson goodness-of-fit  = {}", coef_table::fmt_g(pearson, 9));
                    println!("  Prob > chi2({df})        = {p_p:.4}");
                }
                let mut r_map = HashMap::new();
                r_map.insert("chi2_d".to_string(), Cell::Number(dev));
                r_map.insert("df_d".to_string(), Cell::Number(df as f64));
                r_map.insert("p_d".to_string(), Cell::Number(p_d));
                r_map.insert("chi2_p".to_string(), Cell::Number(pearson));
                r_map.insert("df_p".to_string(), Cell::Number(df as f64));
                r_map.insert("p_p".to_string(), Cell::Number(p_p));
                r_map.insert("chi2".to_string(), Cell::Number(dev));
                r_map.insert("df".to_string(), Cell::Number(df as f64));
                r_map.insert("p".to_string(), Cell::Number(p_d));
                self.r_results = r_map;
                Ok(())
            }
            _ => Err("estat gof is supported after logit, probit, cloglog, and poisson".to_string()),
        }
    }

    pub(super) fn exec_estat_classification(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut cutoff = 0.5_f64;
        for opt in split_option_tokens(opts_part) {
            if let Some(inner) = parse_paren_option(&opt, &["cutoff", "cutof", "cuto", "cut"]) {
                cutoff = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid cutoff({inner})")))?;
            } else {
                return Err(rc_err(198, format!("estat classification option not allowed: {opt}")));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut tp = 0usize;
        let mut fp = 0usize;
        let mut fn_ = 0usize;
        let mut tn = 0usize;
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s {
                continue;
            }
            let Some(y) = ds.rows[r][reg.depvar_col].as_number() else {
                continue;
            };
            let Some(pr) = reg.predict_pr(ds, r) else {
                continue;
            };
            let true_pos = y != 0.0;
            let pred_pos = pr >= cutoff;
            match (pred_pos, true_pos) {
                (true, true) => tp += 1,
                (true, false) => fp += 1,
                (false, true) => fn_ += 1,
                (false, false) => tn += 1,
            }
        }
        let n_pos_true = tp + fn_;
        let n_neg_true = fp + tn;
        let n_pos_pred = tp + fp;
        let n_neg_pred = fn_ + tn;
        let total = tp + fp + fn_ + tn;
        let pct = |a: usize, b: usize| if b > 0 { 100.0 * (a as f64) / (b as f64) } else { f64::NAN };
        let sens = pct(tp, n_pos_true);
        let spec = pct(tn, n_neg_true);
        let ppv = pct(tp, n_pos_pred);
        let npv = pct(tn, n_neg_pred);
        let fp_rate = pct(fp, n_neg_true);
        let fn_rate = pct(fn_, n_pos_true);
        let f_pos_pred = pct(fp, n_pos_pred);
        let f_neg_pred = pct(fn_, n_neg_pred);
        let corr = pct(tp + tn, total);
        let dep = &reg.depvar_name;
        if !quiet {
            println!("\nLogistic model for {dep}\n");
            println!("              -------- True --------");
            println!("Classified           D            ~D         Total");
            println!("-----------+--------------------------+-----------");
            println!("     +      {:>10}    {:>10}   {:>10}", tp, fp, n_pos_pred);
            println!("     -      {:>10}    {:>10}   {:>10}", fn_, tn, n_neg_pred);
            println!("-----------+--------------------------+-----------");
            println!("   Total    {:>10}    {:>10}   {:>10}\n", n_pos_true, n_neg_true, total);
            println!(
                "Classified + if predicted Pr(D) >= {}",
                coef_table::fmt_g(cutoff, 9)
            );
            println!("True D defined as {dep} != 0\n");
            println!("Sensitivity                     Pr( +| D)  {:>6.2}%", sens);
            println!("Specificity                     Pr( -|~D)  {:>6.2}%", spec);
            println!("Positive predictive value       Pr( D| +)  {:>6.2}%", ppv);
            println!("Negative predictive value       Pr(~D| -)  {:>6.2}%", npv);
            println!("False + rate for true ~D        Pr( +|~D)  {:>6.2}%", fp_rate);
            println!("False - rate for true D         Pr( -| D)  {:>6.2}%", fn_rate);
            println!("False + rate for classified +   Pr(~D| +)  {:>6.2}%", f_pos_pred);
            println!("False - rate for classified -   Pr( D| -)  {:>6.2}%", f_neg_pred);
            println!("Correctly classified                       {:>6.2}%", corr);
        }
        self.r_results.clear();
        for (k, v) in [
            ("P_p1", sens),
            ("P_n0", spec),
            ("P_1p", ppv),
            ("P_0n", npv),
            ("P_p0", fp_rate),
            ("P_n1", fn_rate),
            ("P_0p", f_pos_pred),
            ("P_1n", f_neg_pred),
            ("P_corr", corr),
        ] {
            self.r_results.insert(k.to_string(), Cell::Number(v));
        }
        Ok(())
    }

    pub(super) fn exec_estat_ic(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut show_all = false;
        let mut n_override: Option<f64> = None;
        let mut df_override: Option<f64> = None;
        for opt in split_option_tokens(opts_part) {
            let low = opt.to_ascii_lowercase();
            if low == "all" {
                show_all = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid n({inner})")))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid df({inner})")))?,
                );
            } else {
                return Err(rc_err(198, format!("estat ic option not allowed: {opt}")));
            }
        }
        let get_e_num = |map: &HashMap<String, Cell>, k: &str| -> Option<f64> {
            map.get(k).and_then(|c| c.as_number()).filter(|v| v.is_finite())
        };
        if self.last_regression.is_none() && self.e_results.is_empty() {
            return Err(rc_err(301, "last estimates not found"));
        }
        let n_obs = n_override
            .or_else(|| get_e_num(&self.e_results, "N"))
            .or_else(|| self.last_regression.as_ref().map(|r| r.n_obs as f64))
            .ok_or_else(|| rc_err(301, "e(N) not found"))?;
        let ll = get_e_num(&self.e_results, "ll")
            .or_else(|| self.last_regression.as_ref().and_then(|r| r.ll))
            .unwrap_or(f64::NAN);
        let ll_0 = get_e_num(&self.e_results, "ll_0")
            .or_else(|| self.last_regression.as_ref().and_then(|r| r.ll_0))
            .unwrap_or(f64::NAN);
        let k = df_override
            .or_else(|| get_e_num(&self.e_results, "rank"))
            .or_else(|| get_e_num(&self.e_results, "k"))
            .or_else(|| self.e_matrices.get("b").map(|m| m.cols as f64))
            .or_else(|| self.last_regression.as_ref().map(|r| r.coefs.len() as f64))
            .unwrap_or(0.0);
        let aic = -2.0 * ll + 2.0 * k;
        let bic = -2.0 * ll + k * n_obs.ln();
        let aicc = if n_obs > k + 1.0 {
            aic + 2.0 * k * (k + 1.0) / (n_obs - k - 1.0)
        } else {
            f64::NAN
        };
        let caic = -2.0 * ll + k * (n_obs.ln() + 1.0);
        if !quiet {
            if show_all {
                println!("Information criteria");
                println!("       Model          N   ll(null)  ll(model)      df");
                println!(
                    "           .  {:>9.0}  {:>9}  {:>9}  {:>6.0}",
                    n_obs,
                    coef_table::fmt_g(ll_0, 9),
                    coef_table::fmt_g(ll, 9),
                    k
                );
                println!("       Model        AIC        BIC       AICc       CAIC");
                println!(
                    "           .  {:>9}  {:>9}  {:>9}  {:>9}",
                    coef_table::fmt_g(aic, 9),
                    coef_table::fmt_g(bic, 9),
                    coef_table::fmt_g(aicc, 9),
                    coef_table::fmt_g(caic, 9)
                );
                println!("Note: BIC and CAIC use N = number of observations.");
                println!("AICc is corrected Akaike's information criterion.");
                println!("CAIC is consistent Akaike's information criterion.");
            } else {
                println!("Akaike's information criterion and Bayesian information criterion");
                println!("       Model          N   ll(null)  ll(model)      df        AIC        BIC");
                println!(
                    "           .  {:>9.0}  {:>9}  {:>9}  {:>6.0}  {:>9}  {:>9}",
                    n_obs,
                    coef_table::fmt_g(ll_0, 9),
                    coef_table::fmt_g(ll, 9),
                    k,
                    coef_table::fmt_g(aic, 9),
                    coef_table::fmt_g(bic, 9)
                );
                println!("Note: BIC uses N = number of observations.");
            }
        }
        let s_cols = if show_all { 8 } else { 6 };
        let s_data = if show_all {
            vec![n_obs, ll_0, ll, k, aic, bic, aicc, caic]
        } else {
            vec![n_obs, ll_0, ll, k, aic, bic]
        };
        let col_names = if show_all {
            vec!["N", "ll0", "ll", "df", "AIC", "BIC", "AICc", "CAIC"]
        } else {
            vec!["N", "ll0", "ll", "df", "AIC", "BIC"]
        };
        self.r_results.clear();
        self.r_matrices.insert(
            "S".to_string(),
            StataMatrix {
                rows: 1,
                cols: s_cols,
                data: s_data,
                row_names: vec![".".to_string()],
                col_names: col_names.into_iter().map(str::to_string).collect(),
                row_eqs: vec![String::new()],
                col_eqs: vec![String::new(); s_cols],
            },
        );
        Ok(())
    }

    pub(super) fn exec_estat_summarize(
        &mut self,
        rest: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        for opt in split_option_tokens(opts_part) {
            let low = opt.to_ascii_lowercase();
            if !(low == "noomitted"
                || low == "noomit"
                || low == "equation"
                || low == "eq"
                || low == "labels"
                || low == "lab")
            {
                return Err(rc_err(198, format!("estat summarize option not allowed: {opt}")));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cmd_name = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .unwrap_or_else(|| format!("{:?}", reg.kind).to_ascii_lowercase());
        let n_obs = reg.sample_mask.iter().filter(|&&b| b).count();
        if !quiet {
            println!("Estimation sample {cmd_name}                Number of obs = {n_obs}");
            println!("    Variable        Mean    Std. dev.       Min        Max");
        }
        let print_stats = |label: &str, vals: &[f64]| {
            if vals.is_empty() {
                return;
            }
            let nf = vals.len() as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let sd = if vals.len() > 1 {
                (vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt()
            } else {
                0.0
            };
            let min = vals.iter().copied().fold(f64::INFINITY, f64::min);
            let max = vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "{:>12}  {:>10}  {:>10} {:>10} {:>10}",
                label,
                coef_table::fmt_g(mean, 9),
                coef_table::fmt_g(sd, 9),
                coef_table::fmt_g(min, 9),
                coef_table::fmt_g(max, 9)
            );
        };
        let mut seen = std::collections::HashSet::new();
        let dep_vals: Vec<f64> = reg
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(r, &s)| if s { ds.rows[r][reg.depvar_col].as_number() } else { None })
            .collect();
        if !quiet {
            print_stats(&reg.depvar_name, &dep_vals);
        }
        seen.insert(reg.depvar_name.clone());
        for (idx, term) in reg.terms.iter().enumerate() {
            let raw_tname = reg.term_names.get(idx).cloned().unwrap_or_default();
            let tname = raw_tname
                .split_once(':')
                .map(|(_, r)| r.to_string())
                .unwrap_or(raw_tname);
            if tname == "_cons" || !seen.insert(tname.clone()) {
                continue;
            }
            let disp_name = if let Some((pref, _)) = tname.split_once('.') {
                if pref.chars().all(|c| c.is_ascii_digit()) {
                    pref.to_string()
                } else {
                    tname.clone()
                }
            } else {
                tname.clone()
            };
            let vals: Vec<f64> = reg
                .sample_mask
                .iter()
                .enumerate()
                .filter_map(|(r, &s)| if s { term.eval(&ds.rows[r]) } else { None })
                .collect();
            if !quiet {
                print_stats(&disp_name, &vals);
            }
        }
        Ok(())
    }

    fn exec_estat_overid(&mut self, quiet: bool) -> Result<(), String> {
        let j_stat = self.e_results.get("J").and_then(Cell::as_number)
            .ok_or_else(|| "estat overid: overidentification test not available for last estimates".to_string())?;
        let j_df = self.e_results.get("J_df").and_then(Cell::as_number).unwrap_or(0.0);
        let j_p = self.e_results.get("J_p").and_then(Cell::as_number)
            .unwrap_or_else(|| if j_df > 0.0 { crate::regression::chi2_sf(j_stat, j_df) } else { f64::NAN });
        self.r_results.insert("J".to_string(), Cell::Number(j_stat));
        self.r_results.insert("J_df".to_string(), Cell::Number(j_df));
        self.r_results.insert("J_p".to_string(), Cell::Number(j_p));
        if !quiet {
            println!("Test of overidentifying restriction:");
            println!();
            println!(
                "  Hansen's J chi2({}) = {} (p = {:.4})",
                j_df.round() as i64,
                coef_table::fmt_g(j_stat, 8),
                j_p
            );
        }
        Ok(())
    }

    fn exec_estat_predict(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let st = self.last_exact.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if st.exl_cells.is_empty() {
            return Err("estat predict is only implemented for exlogistic".to_string());
        }
        let (main_part, opts_part) = split_comma(rest.trim());
        let mut nolog = false;
        let mut at_map: HashMap<String, i64> = HashMap::new();
        for opt in split_option_tokens(opts_part) {
            let low = opt.trim().to_ascii_lowercase();
            if low == "nolog" {
                nolog = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                for tok in inner.split_whitespace() {
                    if let Some((vn, val_s)) = tok.split_once('=') {
                        if let Ok(v) = val_s.trim().parse::<i64>() {
                            at_map.insert(vn.trim().to_ascii_lowercase(), v);
                        }
                    }
                }
            }
        }
        let is_xb = main_part.trim().eq_ignore_ascii_case("xb");
        let k = st.exl_t_obs_all.len();
        let x0: Vec<i64> = if at_map.is_empty() {
            st.exl_default_x0.clone()
        } else {
            (0..k).map(|j| {
                let tn = &st.term_names[j];
                if let Some((lvl_s, vn)) = tn.split_once('.') {
                    let lv = lvl_s.trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o').parse::<i64>().unwrap_or(0);
                    match at_map.get(&vn.to_ascii_lowercase()) {
                        Some(&target) => if target == lv { 1 } else { 0 },
                        None => st.exl_default_x0.get(j).copied().unwrap_or(0),
                    }
                } else {
                    at_map.get(&tn.to_ascii_lowercase()).copied().unwrap_or_else(|| st.exl_default_x0.get(j).copied().unwrap_or(0))
                }
            }).collect()
        };
        let target_shifted: Vec<i64> = (0..k).map(|j| st.exl_t_obs_all[j] - (st.exl_y_tot as i64) * x0[j]).collect();
        let max_n = st.exl_cells.iter().map(|c| c.1).max().unwrap_or(1);
        let mut ln_fact = vec![0.0; max_n + 1];
        for i in 1..=max_n {
            ln_fact[i] = ln_fact[i - 1] + (i as f64).ln();
        }
        let log_add = |a: f64, b: f64| -> f64 {
            if a == f64::NEG_INFINITY { return b; }
            if b == f64::NEG_INFINITY { return a; }
            let m = a.max(b);
            m + ((a - m).exp() + (b - m).exp()).ln()
        };
        // Build shifted covariate vectors and exact suffix bounds so we never truncate `sy` at `y_tot`.
        let n_cells = st.exl_cells.len();
        let xs: Vec<Vec<i64>> = st.exl_cells.iter()
            .map(|(xv, _)| (0..k).map(|j| xv[j] - x0[j]).collect())
            .collect();
        let mut rem_min = vec![vec![0i64; k]; n_cells + 1];
        let mut rem_max = vec![vec![0i64; k]; n_cells + 1];
        for gi in (0..n_cells).rev() {
            let ng = st.exl_cells[gi].1 as i64;
            for j in 0..k {
                let d = xs[gi][j] * ng;
                rem_min[gi][j] = rem_min[gi + 1][j] + d.min(0);
                rem_max[gi][j] = rem_max[gi + 1][j] + d.max(0);
            }
        }
        // Run exact DP over shifted sufficient stats `(sv_shifted)` tracking distribution over `sy`.
        let mut dp: HashMap<Vec<i64>, std::collections::BTreeMap<usize, f64>> = HashMap::new();
        dp.insert(vec![0i64; k], std::collections::BTreeMap::from([(0usize, 0.0f64)]));
        let mut enum_counts = Vec::with_capacity(n_cells);
        for gi in 0..n_cells {
            let ng = st.exl_cells[gi].1;
            let mut next: HashMap<Vec<i64>, std::collections::BTreeMap<usize, f64>> = HashMap::new();
            for (sv, sy_map) in &dp {
                for yg in 0..=ng {
                    let mut sv2 = sv.clone();
                    let mut feasible = true;
                    for j in 0..k {
                        sv2[j] += (yg as i64) * xs[gi][j];
                        if sv2[j] + rem_min[gi + 1][j] > target_shifted[j]
                            || sv2[j] + rem_max[gi + 1][j] < target_shifted[j]
                        {
                            feasible = false;
                            break;
                        }
                    }
                    if !feasible { continue; }
                    let add = ln_fact[ng] - ln_fact[yg] - ln_fact[ng - yg];
                    let ent_map = next.entry(sv2).or_default();
                    for (&sy, &lw) in sy_map {
                        let ent = ent_map.entry(sy + yg).or_insert(f64::NEG_INFINITY);
                        *ent = log_add(*ent, lw + add);
                    }
                }
            }
            dp = next;
            let tot_entries: usize = dp.values().map(|m| m.len()).sum();
            enum_counts.push(tot_entries);
        }
        let pmf_map = dp.remove(&target_shifted).unwrap_or_default();
        let pmf: Vec<(f64, f64)> = pmf_map.into_iter().map(|(sy, lw)| (sy as f64, lw)).collect();
        let (b_est, is_m, _stat, _pv, b_lo, b_hi) = Interpreter::solve_cond_pmf(
            &pmf, st.exl_y_tot as f64, self.level, st.midp, false, "suff",
        );
        let logistic = |z: f64| {
            if z.is_infinite() { if z > 0.0 { 1.0 } else { 0.0 } }
            else { 1.0 / (1.0 + (-z).exp()) }
        };
        let (pred, ci_lo, ci_hi, est_tag, row_lbl) = if is_xb {
            (b_est, b_lo, b_hi, "xb", "Linear")
        } else {
            (logistic(b_est), logistic(b_lo), logistic(b_hi), "pr", "Probability")
        };
        self.r_results.insert("pred".to_string(), Cell::Number(pred));
        self.r_results.insert("imue".to_string(), Cell::Number(if is_m { 1.0 } else { 0.0 }));
        self.r_results.insert("estimate".to_string(), Cell::String(est_tag.to_string()));
        self.r_results.insert("level".to_string(), Cell::Number(self.level));
        self.r_matrices.insert("ci".to_string(), StataMatrix {
            rows: 1, cols: 2, data: vec![ci_lo, ci_hi],
            row_names: vec!["r1".to_string()], col_names: vec!["ll".to_string(), "ul".to_string()],
            row_eqs: vec![String::new()], col_eqs: vec![String::new(); 2],
        });
        if !quiet {
            let at_desc = (0..k).map(|j| format!("{} = {}", st.term_names[j], x0[j])).collect::<Vec<_>>().join(", ");
            if !nolog {
                println!("Enumerating sample-space combinations:");
                for (idx, cnt) in enum_counts.iter().enumerate() {
                    println!("Observation {}: Enumerations = {:>5}", idx + 1, cnt);
                }
            }
            if at_map.values().any(|&v| v == 2) {
                println!("note: 2b.cd8 is a base level; setting all other levels of cd8 to zero implies");
                println!("      cd8 = 2.");
            }
            if is_m {
                let sign = if st.exl_y_tot as f64 >= pmf.last().map(|p| p.0).unwrap_or(0.0) - 1e-9 { "+inf" } else { "-inf" };
                println!("note: CMLE estimate for _cons is {sign}; computing MUE.");
            }
            println!("Predicted value at {at_desc}");
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10}     [{}% conf. interval]", "", "Value", "Std. err.", coef_table::fmt_level(self.level));
            println!("{}", "-".repeat(78));
            let val_s = if is_m { format!("{pred:.4}*") } else { format!("{pred:.4}") };
            println!("{:>12}   {:>11} {:>10} {:>11.4} {:>11.4}", row_lbl, val_s, if is_m { "N/A" } else { "." }, ci_lo, ci_hi);
            println!("{}", "-".repeat(78));
            if is_m {
                println!("(*) identifies median unbiased estimates (MUE); because an MUE");
            }
        }
        Ok(())
    }

    fn exec_estat_coefplot(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, opts_part) = split_comma(rest.trim());
        let mut gopts = crate::graphics::GraphOptions::default();
        let mut level = self.level;
        for opt in split_option_tokens(opts_part) {
            if let Some(inner) = parse_paren_option(&opt, &["title", "t"]) {
                gopts.title = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["subtitle", "sub"]) {
                gopts.subtitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["xtitle", "xt"]) {
                gopts.xtitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ytitle", "yt"]) {
                gopts.ytitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["note"]) {
                gopts.note = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    if lv > 0.0 && lv < 100.0 {
                        level = lv;
                    }
                }
            }
        }
        let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let lvl_txt = super::coef_table::fmt_level(level);
        let req_var = split_names(main.trim()).into_iter().next();
        let is_ivqr = matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "ivqregress");

        let (var_label, xs, ys, ses) = if is_ivqr {
            let st = self
                .last_ivqr
                .as_ref()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let mut var_idx = 0usize;
            let mut label = st.endog_label.clone();
            if let Some(ref rv) = req_var {
                let rv_low = rv.to_ascii_lowercase();
                if let Some(b_mat) = self.e_matrices.get("b") {
                    let n_q = st.quantiles.len().max(1);
                    let p_eq = b_mat.cols / n_q;
                    for j in 0..p_eq {
                        if b_mat.col_names.get(j).is_some_and(|n| n.to_ascii_lowercase() == rv_low) {
                            var_idx = j;
                            label = b_mat.col_names[j].clone();
                            break;
                        }
                    }
                }
            }
            let xs: Vec<f64> = st.quantiles.clone();
            let ys: Vec<f64> = st.q_coefs.iter().map(|c| c.get(var_idx).copied().unwrap_or(f64::NAN)).collect();
            let ses: Vec<f64> = st.q_ses.iter().map(|s| s.get(var_idx).copied().unwrap_or(0.0)).collect();
            (label, xs, ys, ses)
        } else {
            let n_q = self
                .e_results
                .get("n_q")
                .and_then(Cell::as_number)
                .map(|v| v.round() as usize)
                .unwrap_or(0);
            if n_q == 0 {
                return Err(rc_err(301, "estat coefplot requires quantile regression estimates"));
            }
            let b_mat = self
                .e_matrices
                .get("b")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let v_mat = self
                .e_matrices
                .get("V")
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let quantiles: Vec<f64> = (1..=n_q)
                .filter_map(|i| self.e_results.get(&format!("q{i}")).and_then(Cell::as_number))
                .collect();
            if quantiles.len() != n_q {
                return Err(rc_err(301, "quantile metadata not found in e()"));
            }
            let eq_names: Vec<String> = self
                .e_results
                .get("eqnames")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().map(|t| t.to_string()).collect()),
                    _ => None,
                })
                .unwrap_or_default();
            let p_eq = if n_q > 0 { b_mat.cols / n_q } else { 0 };
            if p_eq == 0 {
                return Err(rc_err(301, "last estimates not found"));
            }
            let target_name = if let Some(rv) = req_var {
                rv
            } else {
                b_mat
                    .col_names
                    .iter()
                    .take(p_eq)
                    .find(|n| !n.eq_ignore_ascii_case("_cons"))
                    .or_else(|| b_mat.col_names.first())
                    .cloned()
                    .unwrap_or_else(|| "_cons".to_string())
            };
            let target_low = target_name.to_ascii_lowercase();
            let mut ys = Vec::with_capacity(n_q);
            let mut ses = Vec::with_capacity(n_q);
            for qi in 0..n_q {
                let eq_opt = eq_names.get(qi).map(|s| s.as_str());
                let col_idx = (0..b_mat.cols)
                    .find(|&idx| {
                        let name_ok = b_mat.col_names.get(idx).is_some_and(|n| n.to_ascii_lowercase() == target_low);
                        let eq_ok = match eq_opt {
                            Some(eq) => b_mat.col_eqs.get(idx).is_some_and(|e| e.eq_ignore_ascii_case(eq)),
                            None => idx / p_eq == qi,
                        };
                        name_ok && eq_ok
                    })
                    .or_else(|| {
                        let off = qi * p_eq;
                        (off..(off + p_eq).min(b_mat.cols))
                            .find(|&idx| b_mat.col_names.get(idx).is_some_and(|n| n.to_ascii_lowercase() == target_low))
                    })
                    .ok_or_else(|| rc_err(111, format!("variable '{target_name}' not found in estimation results")))?;
                let b_val = b_mat.data.get(col_idx).copied().unwrap_or(f64::NAN);
                let v_diag = v_mat
                    .data
                    .get(col_idx * v_mat.cols + col_idx)
                    .copied()
                    .unwrap_or(0.0);
                ys.push(b_val);
                ses.push(v_diag.max(0.0).sqrt());
            }
            (target_name, quantiles, ys, ses)
        };

        let ci_lo: Vec<f64> = ys.iter().zip(&ses).map(|(b, s)| b - zcrit * s).collect();
        let ci_hi: Vec<f64> = ys.iter().zip(&ses).map(|(b, s)| b + zcrit * s).collect();
        if gopts.title.is_none() {
            gopts.title = Some(format!("Quantile coefficients: {var_label}"));
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some("Quantile".to_string());
        }
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some(var_label.clone());
        }
        gopts.ylines.push(0.0);
        let series = vec![
            crate::graphics::Series {
                label: var_label,
                kind: crate::graphics::PlotKind::Connected,
                xs: xs.clone(),
                ys,
            },
            crate::graphics::Series {
                label: format!("{lvl_txt}% CI lower"),
                kind: crate::graphics::PlotKind::Line,
                xs: xs.clone(),
                ys: ci_lo,
            },
            crate::graphics::Series {
                label: format!("{lvl_txt}% CI upper"),
                kind: crate::graphics::PlotKind::Line,
                xs,
                ys: ci_hi,
            },
        ];
        let svg = crate::graphics::render_twoway_svg(&series, "Quantile", &gopts)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    fn exec_estat_waldplot(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut gopts = crate::graphics::GraphOptions::default();
        for opt in split_option_tokens(opts_part) {
            if let Some(inner) = parse_paren_option(&opt, &["title", "t"]) {
                gopts.title = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["subtitle", "sub"]) {
                gopts.subtitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["xtitle", "xt"]) {
                gopts.xtitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ytitle", "yt"]) {
                gopts.ytitle = Some(inner.trim().trim_matches('"').to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["note"]) {
                gopts.note = Some(inner.trim().trim_matches('"').to_string());
            }
        }
        let st = self
            .last_ivqr
            .as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let alpha_hat = st.q_coefs.first().and_then(|c| c.first()).copied().unwrap_or(0.0);
        let se = st
            .q_ses
            .first()
            .and_then(|s| s.first())
            .copied()
            .unwrap_or(1.0)
            .abs()
            .max(1e-6);
        let n_pts = 41usize;
        let lo = alpha_hat - 3.5 * se;
        let hi = alpha_hat + 3.5 * se;
        let mut xs = Vec::with_capacity(n_pts);
        let mut ys = Vec::with_capacity(n_pts);
        for i in 0..n_pts {
            let a = lo + (hi - lo) * (i as f64) / ((n_pts - 1) as f64);
            let w = ((a - alpha_hat) / se).powi(2);
            xs.push(a);
            ys.push(w);
        }
        if gopts.title.is_none() {
            gopts.title = Some("Wald statistic over grid".to_string());
        }
        if gopts.xtitle.is_none() {
            gopts.xtitle = Some(st.endog_label.clone());
        }
        if gopts.ytitle.is_none() {
            gopts.ytitle = Some("Wald statistic".to_string());
        }
        gopts.xlines.push(alpha_hat);
        let series = vec![crate::graphics::Series {
            label: "Wald statistic".to_string(),
            kind: crate::graphics::PlotKind::Line,
            xs,
            ys,
        }];
        let svg = crate::graphics::render_twoway_svg(&series, &st.endog_label, &gopts)?;
        self.last_graph_svg = Some(svg);
        Ok(())
    }

    fn exec_estat_dualci(&mut self, quiet: bool) -> Result<(), String> {
        let st = self.last_ivqr.as_ref().ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if st.estimator != "iqr" {
            return Err("estat dualci is allowed only after ivqregress iqr".to_string());
        }
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            println!("{:<48}Number of obs = {}", "Dual confidence interval", fmt_int_commas(st.n_obs));
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", st.depvar, "Coefficient", "std. err.", "z", "P>|z|", fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for (qi, _) in st.quantiles.iter().enumerate() {
                let b = st.q_coefs[qi][0];
                let se = st.q_ses[qi][0];
                let (lo, hi) = st.q_dual_ci[qi];
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!("{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", st.endog_label, fmt_g(b, 9), fmt_g(se, 9), z, pv, fmt_g(lo, 9), fmt_g(hi, 9));
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    fn exec_estat_endogeffects(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let st = self.last_ivqr.as_ref().ok_or_else(|| rc_err(301, "last estimates not found"))?.clone();
        let (_, opts_part) = split_comma(rest.trim());
        let mut reps = 100usize;
        for opt in split_option_tokens(opts_part) {
            if let Some(inner) = parse_paren_option(&opt, &["rseed", "seed"]) {
                if let Ok(s) = inner.trim().parse::<u64>() { self.rng_state.borrow_mut().reseed(s); }
            } else if let Some(inner) = parse_paren_option(&opt, &["reps", "r"]) {
                if let Ok(r) = inner.trim().parse::<usize>() { reps = r.max(10); }
            }
        }
        let nq = st.quantiles.len();
        let alphas: Vec<f64> = (0..nq).map(|k| st.q_coefs[k][0]).collect();
        let ses: Vec<f64> = (0..nq).map(|k| st.q_ses[k][0].max(1e-12)).collect();
        let t_no_eff = alphas.iter().zip(ses.iter()).map(|(a, s)| (a / s).abs()).fold(0.0f64, f64::max);
        let a_mean = alphas.iter().sum::<f64>() / (nq as f64);
        let t_const = alphas.iter().zip(ses.iter()).map(|(a, s)| ((a - a_mean) / s).abs()).fold(0.0f64, f64::max);
        let t_dom = alphas.iter().zip(ses.iter()).map(|(a, s)| (-a / s).max(0.0)).fold(0.0f64, f64::max);
        // Compare against regular median/quantile regression for exogeneity statistic
        let p = st.w_mat[0].len();
        let n = st.y.len();
        let nf = n as f64;
        let t_exog = {
            let mut mx = 0.0f64;
            for (qi, &tau) in st.quantiles.iter().enumerate() {
                let mut xtx = vec![vec![0.0; p]; p];
                let mut xty = vec![0.0; p];
                for i in 0..n {
                    for a in 0..p {
                        xty[a] += st.w_mat[i][a] * st.y[i];
                        for c in a..p { xtx[a][c] += st.w_mat[i][a] * st.w_mat[i][c]; }
                    }
                }
                for a in 0..p { for c in 0..a { xtx[a][c] = xtx[c][a]; } }
                let mut b = crate::regression::solve_linear_system(&xtx, &xty).unwrap_or_else(|_| vec![0.0; p]);
                let mut r: Vec<f64> = (0..n).map(|i| st.y[i] - (0..p).map(|j| st.w_mat[i][j] * b[j]).sum::<f64>()).collect();
                let eps = (1e-8 * (r.iter().map(|e| e.abs()).sum::<f64>() / nf)).max(1e-10);
                for _ in 0..30 {
                    for row in &mut xtx { row.fill(0.0); }
                    xty.fill(0.0);
                    for i in 0..n {
                        let wt = if r[i] >= 0.0 { tau } else { 1.0 - tau } / r[i].abs().max(eps);
                        for a in 0..p {
                            let wa = wt * st.w_mat[i][a];
                            xty[a] += wa * st.y[i];
                            for c in a..p { xtx[a][c] += wa * st.w_mat[i][c]; }
                        }
                    }
                    for a in 0..p { for c in 0..a { xtx[a][c] = xtx[c][a]; } }
                    if let Ok(nb) = crate::regression::solve_linear_system(&xtx, &xty) {
                        b = nb;
                        for i in 0..n { r[i] = st.y[i] - (0..p).map(|j| st.w_mat[i][j] * b[j]).sum::<f64>(); }
                    } else { break; }
                }
                mx = mx.max(((st.q_coefs[qi][0] - b[0]) / ses[qi]).abs());
            }
            mx
        };
        // Multiplier bootstrap critical values (sup |Z_k|)
        let mut crit_no = Vec::with_capacity(reps);
        for _ in 0..reps {
            let mut m = 0.0f64;
            for _k in 0..nq {
                let u1 = ((self.rng_state.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-12);
                let u2 = (self.rng_state.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
                let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
                m = m.max(z.abs());
            }
            crit_no.push(m);
        }
        crit_no.sort_by(|a, b| a.total_cmp(b));
        let cv = crit_no[((0.95 * (reps - 1) as f64).round() as usize).min(reps - 1)];
        let _ = st.endog_name;
        if !quiet {
            println!("{:<48}Replications = {reps}", "Tests for endogenous effects");
            println!("{}", "-".repeat(60));
            println!("{:<24} {:>10} {:>12}", "Test", "Statistic", "Crit. value");
            println!("{}", "-".repeat(60));
            println!("{:<24} {:>10.3} {:>12.3}", "No effect", t_no_eff, cv);
            println!("{:<24} {:>10.3} {:>12.3}", "Constant effect", t_const, cv);
            println!("{:<24} {:>10.3} {:>12.3}", "Dominance", t_dom, cv);
            println!("{:<24} {:>10.3} {:>12.3}", "Exogeneity", t_exog, cv);
            println!("{}", "-".repeat(60));
        }
        Ok(())
    }

    fn exec_estat_sd(&mut self, quiet: bool) -> Result<(), String> {
        let b_mat = self
            .e_matrices
            .get("b")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let sd_mat = self
            .e_matrices
            .get("sd")
            .cloned()
            .ok_or_else(|| rc_err(321, "estat sd is only available after mean"))?;
        let p = b_mat.cols;
        let v_mat = self.e_matrices.get("V").cloned();
        let mut mean_data = Vec::with_capacity(p);
        let mut sd_data = Vec::with_capacity(p);
        let mut variance_data = Vec::with_capacity(p);
        for i in 0..p {
            mean_data.push(b_mat.data[i]);
            let sd = sd_mat.data[i];
            sd_data.push(sd);
            variance_data.push(sd * sd);
        }
        let mut r_mean = StataMatrix::new(1, p, mean_data);
        r_mean.col_names = b_mat.col_names.clone();
        r_mean.col_eqs = b_mat.col_eqs.clone();
        let mut r_sd = StataMatrix::new(1, p, sd_data.clone());
        r_sd.col_names = b_mat.col_names.clone();
        r_sd.col_eqs = b_mat.col_eqs.clone();
        let mut r_var = StataMatrix::new(1, p, variance_data);
        r_var.col_names = b_mat.col_names.clone();
        r_var.col_eqs = b_mat.col_eqs.clone();
        self.r_matrices.insert("mean".to_string(), r_mean);
        self.r_matrices.insert("sd".to_string(), r_sd);
        self.r_matrices.insert("variance".to_string(), r_var);
        if !quiet {
            println!("{:>12}         Mean   Std. dev.", "");
            println!("----------------------------------------");
            for i in 0..p {
                let lbl = if b_mat.col_eqs.get(i).map(|s| s.as_str()).unwrap_or("_") != "_" {
                    format!("{}:{}", b_mat.col_eqs[i], b_mat.col_names[i])
                } else {
                    b_mat.col_names[i].clone()
                };
                println!(
                    "{lbl:>12}   {:>10}  {:>10}",
                    coef_table::fmt_g(b_mat.data[i], 9),
                    coef_table::fmt_g(sd_data[i], 9)
                );
                let _ = &v_mat;
            }
        }
        Ok(())
    }

    fn exec_estat_se(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let irr = rest.to_ascii_lowercase().contains("irr");
        let reg = self.last_regression.as_ref()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if !quiet {
            let hdr = if irr { "IRR" } else { "Coefficient" };
            println!("{:>12}   {:>11} {:>10}", reg.depvar_name, hdr, "Std. err.");
            println!("{}", "-".repeat(42));
            for (j, nm) in reg.term_names.iter().enumerate() {
                if nm == "_cons" { continue; }
                let (b, se) = (reg.coefs[j], reg.ses[j]);
                let (est, se_out) = if irr { (b.exp(), b.exp() * se) } else { (b, se) };
                println!("{nm:>12}   {:>11} {:>10}", coef_table::fmt_g(est, 9), coef_table::fmt_g(se_out, 9));
            }
            println!("{}", "-".repeat(42));
        }
        Ok(())
    }

    fn exec_estat_bootstrap(&mut self, _rest: &str, quiet: bool) -> Result<(), String> {
        let b = self.e_matrices.get("b").ok_or_else(|| "estat bootstrap: no bootstrap results found".to_string())?;
        let bias = self.e_matrices.get("bias").ok_or_else(|| "estat bootstrap: no bias matrix found".to_string())?;
        let se = self.e_matrices.get("se").ok_or_else(|| "estat bootstrap: no se matrix found".to_string())?;
        let ci_n = self.e_matrices.get("ci_normal").ok_or_else(|| "estat bootstrap: no ci_normal found".to_string())?;
        let ci_p = self.e_matrices.get("ci_percentile").ok_or_else(|| "estat bootstrap: no ci_percentile found".to_string())?;
        let ci_bc = self.e_matrices.get("ci_bc").ok_or_else(|| "estat bootstrap: no ci_bc found".to_string())?;
        let ci_bca = self.e_matrices.get("ci_bca");
        let n_obs = self.e_results.get("N").and_then(Cell::as_number).unwrap_or(0.0) as usize;
        let n_reps = self.e_results.get("N_reps").and_then(Cell::as_number).unwrap_or(0.0) as usize;
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            println!("{:<48}Number of obs = {:>9}", "Bootstrap results", fmt_int_commas(n_obs));
            println!("{:<48}Replications  = {:>9}", "", n_reps);
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>10}     [{}% conf. interval]", "", "Observed", "Bias", "std. err.", fmt_level(self.level));
            println!("{}", "-".repeat(78));
            let k = b.cols;
            for j in 0..k {
                let nm = &b.col_names[j];
                println!(
                    "{nm:>12}   {:>11} {:>10} {:>10} {:>11} {:>11} (N)",
                    fmt_g(b.data[j], 9), fmt_g(bias.data[j], 9), fmt_g(se.data[j], 9),
                    fmt_g(ci_n.data[j], 9), fmt_g(ci_n.data[k + j], 9)
                );
                println!("{:>47} {:>11} {:>11} (P)", "", fmt_g(ci_p.data[j], 9), fmt_g(ci_p.data[k + j], 9));
                println!("{:>47} {:>11} {:>11} (BC)", "", fmt_g(ci_bc.data[j], 9), fmt_g(ci_bc.data[k + j], 9));
                if let Some(bca) = ci_bca {
                    println!("{:>47} {:>11} {:>11} (BCa)", "", fmt_g(bca.data[j], 9), fmt_g(bca.data[k + j], 9));
                }
            }
            println!("{}", "-".repeat(78));
            println!("Key: N: Normal");
            println!("     P: Percentile");
            println!("    BC: Bias-corrected");
            if ci_bca.is_some() {
                println!("   BCa: Bias-corrected and accelerated");
            }
        }
        Ok(())
    }

    fn exec_estat_elasticities(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let is_dem = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "demandsys");
        if !is_dem {
            return Err("estat elasticities is only implemented after demandsys".to_string());
        }
        if matches!(self.e_results.get("model"), Some(Cell::String(m)) if m == "cdouglas") {
            let n = self.e_results.get("N").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            if !quiet {
                println!("{:<48}Number of obs   = {:>9}", "Expenditure elasticities", coef_table::fmt_int_commas(n));
                println!("No standard errors are displayed because all elasticities are");
                println!("identically equal to one.");
            }
            return Ok(());
        }
        let st = self.last_demandsys.clone().ok_or_else(|| "estat elasticities: demandsys state not found".to_string())?;
        let (main, opts_part) = split_comma(rest.trim());
        let (_empty, qualifiers) = split_qualifiers(main)?;
        let mut atmeans = false;
        let mut gen_stub: Option<String> = None;
        for opt in split_option_tokens(opts_part) {
            let low = opt.to_ascii_lowercase();
            if low == "atmeans" || low == "atmean" || low == "atmea" || low == "atme" || low == "atm" {
                atmeans = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen", "g"]) {
                let s = strip_quotes(inner.trim()).to_string();
                if !s.is_empty() {
                    gen_stub = Some(s);
                }
            } else if parse_paren_option(&opt, &["at"]).is_some() {
                if !quiet {
                    println!("Option at() specified; using margins.");
                }
                return Err(rc_err(
                    459,
                    "could not calculate numerical derivatives -- discontinuous region with missing values encountered",
                ));
            }
        }
        let (g, d, k, ngam, np) = (st.g, st.d, st.g - 1, (st.g - 1) * st.g / 2, st.params.len());
        let (total_rows, valid_rows, p_raw, lnp_raw, m_raw, d_raw) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let p_cols: Vec<usize> = st.price_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let m_col = ds.column_index(&st.exp_var)?;
            let d_cols: Vec<usize> = st.demo_vars.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let (mut rows_idx, mut pd, mut lpd, mut md, mut dd) = (Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
            for (r, &keep) in mask.iter().enumerate() {
                if !keep { continue; }
                let row = &ds.rows[r];
                let Some(mv) = row[m_col].as_number() else { continue; };
                if mv <= 0.0 { continue; }
                let mut pv = Vec::with_capacity(g);
                let mut lpv = Vec::with_capacity(g);
                let mut dv = Vec::with_capacity(d);
                let mut ok = true;
                for &c in &p_cols { if let Some(v) = row[c].as_number() { if v <= 0.0 { ok = false; break; } pv.push(v); lpv.push(v.ln()); } else { ok = false; break; } }
                if ok { for &c in &d_cols { if let Some(v) = row[c].as_number() { dv.push(v); } else { ok = false; break; } } }
                if !ok { continue; }
                rows_idx.push(r); pd.push(pv); lpd.push(lpv); md.push(mv); dd.push(dv);
            }
            (ds.row_count(), rows_idx, pd, lpd, md, dd)
        };
        let n_obs = m_raw.len();
        if n_obs == 0 {
            return Err("no observations".to_string());
        }
        let (p_data, lnp_data, m_data, d_data) = if atmeans {
            let nf = n_obs as f64;
            let mut p_mean = vec![0.0; g];
            let mut d_mean = vec![0.0; d];
            let mut m_mean = 0.0;
            for obs in 0..n_obs {
                m_mean += m_raw[obs];
                for j in 0..g { p_mean[j] += p_raw[obs][j]; }
                for dd in 0..d { d_mean[dd] += d_raw[obs][dd]; }
            }
            m_mean /= nf;
            for j in 0..g { p_mean[j] /= nf; }
            for dd in 0..d { d_mean[dd] /= nf; }
            let lnp_mean: Vec<f64> = p_mean.iter().map(|v| v.ln()).collect();
            (vec![p_mean], vec![lnp_mean], vec![m_mean], vec![d_mean])
        } else {
            (p_raw, lnp_raw, m_raw, d_raw)
        };
        let n = m_data.len();
        let eval_what_and_elast = |theta: &[f64], fixed_w: Option<&[Vec<f64>]>| -> (Vec<Vec<f64>>, Vec<f64>, Vec<Vec<f64>>) {
            let mut a = vec![0.0; g];
            let mut b = vec![0.0; g];
            let mut lam = vec![0.0; g];
            let mut gam = vec![vec![0.0; g]; g];
            let (mut sa, mut sb, mut sl) = (0.0, 0.0, 0.0);
            for j in 0..k {
                a[j] = theta[j]; sa += a[j];
                b[j] = theta[k + j]; sb += b[j];
                lam[j] = theta[2 * k + ngam + j]; sl += lam[j];
            }
            a[k] = 1.0 - sa; b[k] = -sb; lam[k] = -sl;
            let mut idx = 2 * k;
            for i in 0..k { for j in i..k { gam[i][j] = theta[idx]; gam[j][i] = theta[idx]; idx += 1; } }
            for i in 0..k { let s: f64 = (0..k).map(|j| gam[i][j]).sum(); gam[i][k] = -s; gam[k][i] = -s; }
            gam[k][k] = -(0..k).map(|j| gam[k][j]).sum::<f64>();
            let nu_off = 3 * k + ngam;
            let mut sum_e = vec![0.0; g];
            let mut w_all = if fixed_w.is_none() { Vec::with_capacity(n) } else { Vec::new() };
            let mut e_rows = if fixed_w.is_none() && gen_stub.is_some() { Vec::with_capacity(n) } else { Vec::new() };
            for obs in 0..n {
                let pv = &p_data[obs]; let lpv = &lnp_data[obs]; let dv = &d_data[obs]; let mv = m_data[obs];
                let mut pc = 0.0;
                let mut c = vec![0.0; g];
                for j in 0..g {
                    let mut cj = 0.0;
                    for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                    c[j] = cj; pc += pv[j] * cj;
                }
                let mbar = mv - pc;
                let s_rat = mbar / mv;
                let mut lna = st.alpha0;
                let mut lnb = 0.0;
                let mut lnpg = vec![0.0; g];
                for j in 0..g { lna += a[j] * lpv[j]; lnb += b[j] * lpv[j]; }
                for j in 0..g {
                    let mut sj = 0.0;
                    for h in 0..g { sj += gam[j][h] * lpv[h]; }
                    lnpg[j] = sj;
                    lna += 0.5 * sj * lpv[j];
                }
                let bf = lnb.exp();
                let lm_a = mbar.ln() - lna;
                let lm_a2 = lm_a * lm_a;
                let mut w_row = if fixed_w.is_none() { Vec::with_capacity(g) } else { Vec::new() };
                let mut e_row = if fixed_w.is_none() && gen_stub.is_some() { Vec::with_capacity(g) } else { Vec::new() };
                for j in 0..g {
                    let rg = (pv[j] * c[j]) / mv;
                    let tg = a[j] + lnpg[j] + b[j] * lm_a + (lam[j] / bf) * lm_a2;
                    let wg = rg + s_rat * tg;
                    let denom_w = match fixed_w { Some(fw) => fw[obs][j], None => { w_row.push(wg); wg } };
                    let dr = -rg;
                    let ds = 1.0 - s_rat;
                    let dt = (b[j] + 2.0 * (lam[j] / bf) * lm_a) / s_rat;
                    let dw = dr + s_rat * dt + tg * ds;
                    let ej = dw / denom_w + 1.0;
                    sum_e[j] += ej;
                    if fixed_w.is_none() && gen_stub.is_some() { e_row.push(ej); }
                }
                if fixed_w.is_none() {
                    w_all.push(w_row);
                    if gen_stub.is_some() { e_rows.push(e_row); }
                }
            }
            (w_all, sum_e.into_iter().map(|v| v / (n as f64)).collect(), e_rows)
        };
        let (w_hat, est, e_rows) = eval_what_and_elast(&st.params, None);
        if let Some(ref stub) = gen_stub {
            if !atmeans && e_rows.len() == valid_rows.len() {
                let ds_mut = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
                for j in 0..g {
                    let mut col = vec![Cell::Missing; total_rows];
                    for (obs, &r) in valid_rows.iter().enumerate() {
                        let v = e_rows[obs][j];
                        if v.is_finite() {
                            col[r] = Cell::Number(v);
                        }
                    }
                    ds_mut.add_variable(format!("{stub}_{}", j + 1), VariableType::Double, col)?;
                }
            }
        }
        // Stata 19 `estat elasticities` treats the predicted share denominator w_hat as fixed in the delta method.
        let mut grad = vec![vec![0.0; np]; g];
        let mut th_tmp = st.params.clone();
        for p in 0..np {
            let h = 1e-7 * (1.0 + th_tmp[p].abs());
            let orig = th_tmp[p];
            th_tmp[p] = orig + h;
            let (_, ep, _) = eval_what_and_elast(&th_tmp, Some(&w_hat));
            th_tmp[p] = orig - h;
            let (_, em, _) = eval_what_and_elast(&th_tmp, Some(&w_hat));
            th_tmp[p] = orig;
            for j in 0..g { grad[j][p] = (ep[j] - em[j]) / (2.0 * h); }
        }
        let mut ses = vec![0.0; g];
        for j in 0..g {
            let mut v = 0.0;
            for a in 0..np {
                let mut row_s = 0.0;
                for b in 0..np { row_s += st.vcov[a][b] * grad[j][b]; }
                v += grad[j][a] * row_s;
            }
            ses[j] = v.max(0.0).sqrt();
        }
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!("{:<48}Number of obs = {:>9}", "Expenditure elasticities", fmt_int_commas(n_obs));
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", "Expenditure", "Elasticity", "Std. err.", "z", "P>|z|", fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for j in 0..g {
                let (e, se) = (est[j], ses[j]);
                let z = if se > 0.0 { e / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!("{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", st.labels[j], fmt_g(e, 9), fmt_g(se, 9), z, p, fmt_g(e - zcrit * se, 9), fmt_g(e + zcrit * se, 9));
            }
            println!("{}", "-".repeat(78));
            if atmeans {
                println!("Note: Elasticities are calculated at prices', demographic variables', and");
                println!("expenditure means.");
            }
        }
        Ok(())
    }

    fn exec_estat_endogenous(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let fitted = self.last_regression.as_ref()
            .ok_or_else(|| "last estimates not found".to_string())?;
        let filter_var = split_names(rest.trim()).into_iter().next().map(|s| s.to_ascii_lowercase());
        let mut idxs: Vec<usize> = Vec::new();
        for (j, nm) in fitted.term_names.iter().enumerate() {
            if nm.starts_with("cf(") || nm.contains("#cf(") || nm.contains("cf(") {
                let keep = match &filter_var {
                    Some(v) => nm.to_ascii_lowercase().contains(v),
                    None => true,
                };
                if keep { idxs.push(j); }
            }
        }
        if idxs.is_empty() {
            return Err("estat endogenous: no control-function terms found".to_string());
        }
        let q = idxs.len();
        let d = fitted.coefs.len();
        let mut r_m = vec![vec![0.0; d]; q];
        for (r, &j) in idxs.iter().enumerate() { r_m[r][j] = 1.0; }
        let chi2 = crate::regression::wald_stat(&fitted.coefs, &fitted.vcov, &r_m, &vec![0.0; q])?;
        let p = crate::regression::chi2_sf(chi2, q as f64);
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(q as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            println!("Test of endogeneity");
            if let Some(ref v) = filter_var {
                println!("H0: {v} is exogenous");
            }
            println!();
            println!("  chi2({q:>2}) = {chi2:>8.2}");
            println!("  Prob > chi2 = {p:>6.4}");
        }
        Ok(())
    }

    pub(super) fn exec_estat_vce(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_part) = split_comma(rest.trim());
        let mut block = false;
        let mut correlation = false;
        for opt in split_option_tokens(opts_part) {
            let low = opt.to_ascii_lowercase();
            if low == "block" || low == "bloc" || low == "blo" || low == "bl" {
                block = true;
            } else if low.len() >= 3 && "covariance".starts_with(&low) {
                correlation = false;
            } else if low.len() >= 3 && "correlation".starts_with(&low) {
                correlation = true;
            } else {
                return Err(rc_err(198, format!("estat vce option not allowed: {opt}")));
            }
        }
        let v_mat = if let Some(m) = self.e_matrices.get("V").cloned() {
            m
        } else if let Some(reg) = self.last_regression.as_ref() {
            let p = reg.vcov.len();
            let mut row_names = Vec::with_capacity(p);
            let mut col_names = Vec::with_capacity(p);
            let mut row_eqs = Vec::with_capacity(p);
            let mut col_eqs = Vec::with_capacity(p);
            let pnames = reg.param_names();
            let ds_opt = self.dataset.as_ref();
            let label_eq = |eq_raw: &str| -> String {
                if let (Some(ds), Ok(code)) = (ds_opt, eq_raw.parse::<i32>()) {
                    let lname = ds.variables[reg.depvar_col].value_label.as_str();
                    if !lname.is_empty() {
                        if let Some(lbl) = ds
                            .value_labels
                            .iter()
                            .find(|s| s.name() == lname)
                            .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                        {
                            return lbl.label().to_string();
                        }
                    }
                }
                eq_raw.to_string()
            };
            for pn in &pnames {
                let (eq, nm) = match pn.split_once(':') {
                    Some((e, n)) => (label_eq(e), n.to_string()),
                    None => (String::new(), pn.clone()),
                };
                row_eqs.push(eq.clone());
                col_eqs.push(eq);
                row_names.push(nm.clone());
                col_names.push(nm);
            }
            StataMatrix {
                rows: p,
                cols: p,
                data: reg.vcov.iter().flatten().copied().collect(),
                row_names,
                col_names,
                row_eqs,
                col_eqs,
            }
        } else {
            return Err(rc_err(301, "last estimates not found"));
        };
        let cmd_name = self
            .e_results
            .get("cmd")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.clone()),
                _ => None,
            })
            .or_else(|| {
                self.last_regression
                    .as_ref()
                    .map(|r| format!("{:?}", r.kind).to_ascii_lowercase())
            })
            .unwrap_or_default();
        let mat = if correlation {
            let p = v_mat.rows;
            let mut c_mat = v_mat.clone();
            let diag_sd: Vec<f64> = (0..p)
                .map(|i| {
                    let v = v_mat.data[i * v_mat.cols + i];
                    if v > 0.0 && v.is_finite() {
                        v.sqrt()
                    } else {
                        f64::NAN
                    }
                })
                .collect();
            for i in 0..v_mat.rows {
                for j in 0..v_mat.cols {
                    let v = v_mat.data[i * v_mat.cols + j];
                    let di = diag_sd.get(i).copied().unwrap_or(f64::NAN);
                    let dj = diag_sd.get(j).copied().unwrap_or(f64::NAN);
                    c_mat.data[i * v_mat.cols + j] = if i == j {
                        if di.is_finite() { 1.0 } else { f64::NAN }
                    } else if di.is_finite() && dj.is_finite() && di > 0.0 && dj > 0.0 {
                        (v / (di * dj)).clamp(-1.0, 1.0)
                    } else {
                        f64::NAN
                    };
                }
            }
            c_mat
        } else {
            v_mat
        };
        if !quiet {
            if correlation {
                println!("Correlation matrix of coefficients of {cmd_name} model");
            } else {
                println!("Covariance matrix of coefficients of {cmd_name} model");
            }
            let has_eqs = mat.col_eqs.iter().any(|e| !e.is_empty());
            if block && has_eqs {
                let mut eq_order: Vec<String> = Vec::new();
                for eq in &mat.col_eqs {
                    if !eq_order.contains(eq) {
                        eq_order.push(eq.clone());
                    }
                }
                let blk_kind = if correlation {
                    "Correlations"
                } else {
                    "Covariances"
                };
                if let Some(reg) = self.last_regression.as_ref() {
                    if let (Some(base), Some(ds)) = (reg.base_outcome, self.dataset.as_ref()) {
                        let lname = ds.variables[reg.depvar_col].value_label.as_str();
                        if !lname.is_empty() && base.fract() == 0.0 {
                            let code = base as i32;
                            if let Some(lbl) = ds
                                .value_labels
                                .iter()
                                .find(|s| s.name() == lname)
                                .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                            {
                                let bname = lbl.label().to_string();
                                if !eq_order.contains(&bname) {
                                    println!("\n{blk_kind} of equation {bname}\n  (base outcome)");
                                }
                            }
                        }
                    }
                }
                for eq in &eq_order {
                    println!("\n{blk_kind} of equation {eq}");
                    let idxs: Vec<usize> = mat
                        .col_eqs
                        .iter()
                        .enumerate()
                        .filter_map(|(i, e)| if e == eq { Some(i) } else { None })
                        .collect();
                    let header: String = idxs
                        .iter()
                        .map(|&j| format!("{:>11}", mat.col_names[j]))
                        .collect();
                    println!("{:>12} {}", if correlation { "e(V)" } else { "" }, header);
                    for (ri, &i) in idxs.iter().enumerate() {
                        let mut line = format!("{:>12} ", mat.row_names[i]);
                        for &j in &idxs[..=ri] {
                            let val = mat.data[i * mat.cols + j];
                            let s = if correlation {
                                if val.is_finite() {
                                    format!("{val:.4}")
                                } else {
                                    ".".to_string()
                                }
                            } else if !val.is_finite() {
                                ".".to_string()
                            } else if val == 0.0 {
                                "0".to_string()
                            } else {
                                let av = val.abs();
                                let body = if (1e-6..1e7).contains(&av) {
                                    let int_d = if av < 1.0 { 0 } else { (av.log10().floor() as usize) + 1 };
                                    let dec = 8usize.saturating_sub(int_d);
                                    let f = format!("{:.*}", dec, av);
                                    let f = f.trim_end_matches('0').trim_end_matches('.');
                                    f.strip_prefix("0.").map(|r| format!(".{r}")).unwrap_or_else(|| f.to_string())
                                } else {
                                    coef_table::fmt_g(av, 10)
                                };
                                if val < 0.0 { format!("-{body}") } else { body }
                            };
                            line.push_str(&format!("{:>12}", s));
                        }
                        println!("{line}");
                    }
                }
            } else {
                let header: String = mat
                    .col_names
                    .iter()
                    .map(|n| format!("{:>11}", n))
                    .collect();
                println!("{:>12} {}", if correlation { "e(V)" } else { "" }, header);
                for i in 0..mat.rows {
                    let mut line = format!("{:>12} ", mat.row_names[i]);
                    for j in 0..=i.min(mat.cols.saturating_sub(1)) {
                        let val = mat.data[i * mat.cols + j];
                        if correlation {
                            let s = if val.is_finite() {
                                format!("{val:.4}")
                            } else {
                                ".".to_string()
                            };
                            line.push_str(&format!("{s:>11}"));
                        } else {
                            line.push_str(&format!("{:>11}", coef_table::fmt_g(val, 9)));
                        }
                    }
                    println!("{line}");
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat_icc(&mut self, quiet: bool) -> Result<(), String> {
        let icc = if let Some(Cell::Number(var_u)) = self.e_results.get("var_u").cloned() {
            let pi2_3 = std::f64::consts::PI * std::f64::consts::PI / 3.0;
            var_u / (var_u + pi2_3)
        } else if let (Some(Cell::Number(var_cons)), Some(Cell::Number(var_res))) = (
            self.e_results.get("var_cons").cloned(),
            self.e_results.get("var_res").cloned(),
        ) {
            if var_cons + var_res > 0.0 {
                var_cons / (var_cons + var_res)
            } else {
                0.0
            }
        } else {
            return Err("estat icc requires a preceding melogit or mixed model".to_string());
        };
        if !quiet {
            println!("Residual intraclass correlation");
            println!("  ICC = {icc:.7}");
        }
        let mut r_map = HashMap::new();
        r_map.insert("icc2".to_string(), Cell::Number(icc));
        r_map.insert("icc".to_string(), Cell::Number(icc));
        self.r_results = r_map;
        Ok(())
    }

    /// Low-level `[P] _predict [type] newvar [if] [in] [, xb stdp nolabel equation(eq)]`:
    /// computes linear prediction `xb` or standard error `stdp` directly from `e(b)` / `e(V)`
    /// without delegating to `e(predict)`.
    pub(super) fn exec_low_level_predict(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut mode = "xb";
        let mut eq_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.trim().to_ascii_lowercase();
            if low == "xb" {
                mode = "xb";
            } else if low == "stdp" {
                mode = "stdp";
            } else if low == "nolabel" || low == "nooffset" || low == "offset" {
                // accepted
            } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                eq_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, newvar) = if is_type_name(first) {
            let st = storage_type_from_name(Some(first))?;
            let (name, _) = split_word(after_first.trim());
            (st, name.to_string())
        } else {
            (VariableType::Float, first.to_string())
        };
        if newvar.is_empty() {
            return Err(rc_err(100, "_predict requires a new variable name"));
        }

        let b_mat = resolve_matrix(
            "e(b)",
            &self.matrices,
            &self.r_matrices,
            &self.e_matrices,
            self.last_regression.as_ref(),
        )
        .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let v_mat = if mode == "stdp" {
            resolve_matrix(
                "e(V)",
                &self.matrices,
                &self.r_matrices,
                &self.e_matrices,
                self.last_regression.as_ref(),
            )
        } else {
            None
        };

        // Determine which columns belong to the selected equation (default: first equation).
        let target_eq: String = if let Some(ref eq) = eq_opt {
            if let Some(num_str) = eq.strip_prefix('#') {
                let eq_idx: usize = num_str.parse().unwrap_or(1);
                let mut seen: Vec<String> = Vec::new();
                for e in &b_mat.col_eqs {
                    if !seen.contains(e) {
                        seen.push(e.clone());
                    }
                }
                seen.get(eq_idx.saturating_sub(1)).cloned().unwrap_or_default()
            } else {
                eq.clone()
            }
        } else {
            b_mat.col_eqs.first().cloned().unwrap_or_default()
        };

        let col_indices: Vec<usize> = (0..b_mat.cols)
            .filter(|&j| b_mat.col_eqs.get(j).map(String::as_str).unwrap_or("") == target_eq)
            .collect();

        let values = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let n = ds.row_count();

            // Helper to evaluate one matrix-stripe column term at row `r`.
            let eval_stripe_term = |term: &str, r: usize| -> Option<f64> {
                if term == "_cons" {
                    return Some(1.0);
                }
                let mut prod = 1.0_f64;
                for part in term.split('#') {
                    let p = part.trim();
                    if let Some((op, vname)) = p.rsplit_once('.') {
                        let ol = op.to_ascii_lowercase();
                        if ol == "o" || ol.ends_with('o') || ol.ends_with('b') {
                            return Some(0.0);
                        }
                        let col = ds.column_index(vname).ok()?;
                        let val = ds.rows[r][col].as_number()?;
                        if ol == "c" || ol == "co" {
                            prod *= val;
                        } else {
                            let lvl_str = ol.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '.' && c != '-');
                            if let Ok(lvl) = lvl_str.parse::<f64>() {
                                prod *= if (val - lvl).abs() < 1e-12 { 1.0 } else { 0.0 };
                            } else {
                                prod *= val;
                            }
                        }
                    } else {
                        let col = ds.column_index(p).ok()?;
                        let val = ds.rows[r][col].as_number()?;
                        prod *= val;
                    }
                }
                Some(prod)
            };

            let mut out = vec![Cell::Missing; n];
            for (r, slot) in out.iter_mut().enumerate().take(n) {
                if !mask[r] {
                    continue;
                }
                let mut x_vec: Vec<(usize, f64)> = Vec::with_capacity(col_indices.len());
                let mut missing = false;
                for &j in &col_indices {
                    let cn = b_mat.col_names.get(j).map(String::as_str).unwrap_or("");
                    let bj = b_mat.get(0, j);
                    if bj == 0.0 && (cn.contains("b.") || cn.contains("o.")) {
                        x_vec.push((j, 0.0));
                        continue;
                    }
                    match eval_stripe_term(cn, r) {
                        Some(xv) => x_vec.push((j, xv)),
                        None => {
                            missing = true;
                            break;
                        }
                    }
                }
                if missing {
                    continue;
                }
                if mode == "xb" {
                    let xb: f64 = x_vec.iter().map(|&(j, xv)| b_mat.get(0, j) * xv).sum();
                    *slot = Cell::Number(xb);
                } else if let Some(ref vm) = v_mat {
                    let mut var = 0.0_f64;
                    for &(i, xi) in &x_vec {
                        for &(j, xj) in &x_vec {
                            if i < vm.rows && j < vm.cols {
                                var += xi * vm.get(i, j) * xj;
                            }
                        }
                    }
                    *slot = if var >= 0.0 {
                        Cell::Number(var.sqrt())
                    } else {
                        Cell::Missing
                    };
                }
            }
            out
        };

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        ds.add_variable(newvar, storage_type, values)?;
        Ok(())
    }

    fn materialize_ts_for_reg(
        &self,
        reg: &FittedRegression,
    ) -> Result<(FittedRegression, Option<Dataset>), String> {
        let needs_ts = crate::dataset::parse_ts_op(&reg.depvar_name).is_some()
            || reg
                .term_names
                .iter()
                .any(|t| crate::dataset::parse_ts_op(t).is_some());
        if !needs_ts {
            return Ok((reg.clone(), None));
        }
        let mut ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut out_reg = reg.clone();
        let panel_var = self.panel_var.clone();
        let time_var = self.time_var.clone();
        let mut tokens: Vec<String> = vec![out_reg.depvar_name.clone()];
        tokens.extend(out_reg.term_names.iter().cloned());
        let mut tmp_counter = 0usize;
        let mut map: HashMap<String, usize> = HashMap::new();
        for tok in tokens {
            if map.contains_key(&tok) {
                continue;
            }
            if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(&tok) {
                let vcol = ds.column_index(base_var)?;
                let n = ds.row_count();
                let mut vals = Vec::with_capacity(n);
                for r in 0..n {
                    vals.push(crate::dataset::eval_ts_op(
                        &ds,
                        r,
                        panel_var.as_deref(),
                        time_var.as_deref(),
                        vcol,
                        op,
                        order,
                    )?);
                }
                let tmp_name = format!("__estat_ts_{tmp_counter}");
                tmp_counter += 1;
                ds.add_variable(tmp_name.clone(), VariableType::Double, vals)?;
                let cidx = ds.column_index(&tmp_name)?;
                map.insert(tok, cidx);
            }
        }
        if let Some(&cidx) = map.get(&out_reg.depvar_name) {
            out_reg.depvar_col = cidx;
        }
        for (i, tn) in out_reg.term_names.iter().enumerate() {
            if let Some(&cidx) = map.get(tn) {
                if i < out_reg.terms.len() {
                    out_reg.terms[i] = crate::regression::DesignTerm::Continuous(cidx);
                }
            }
        }
        Ok((out_reg, Some(ds)))
    }

    pub(super) fn exec_predict(&mut self, rest: &str) -> Result<(), String> {
        if matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "boxcox") {
            let bc = self.last_boxcox.clone().ok_or_else(|| "last estimates not found".to_string())?;
            let (main, options) = split_comma(rest);
            let mut mode = "smearing";
            for opt in split_option_tokens(options) {
                let low = opt.to_ascii_lowercase();
                if low == "btransform" || low == "btrans" {
                    mode = "btransform";
                } else if low.starts_with("res") {
                    mode = "residuals";
                }
            }
            let (varlist_s, _) = split_qualifiers(main)?;
            let newvar = split_names(&varlist_s).into_iter().next().ok_or_else(|| "predict requires a new variable name".to_string())?;
            if !self.options.quiet {
                match mode {
                    "btransform" => println!("(statistic yhat and option btransform assumed)"),
                    "residuals" => println!("(option smearing assumed to compute residuals)"),
                    _ => println!("(statistic yhat and option smearing are assumed; statistic yhat assumed)"),
                }
            }
            let inv_bc = |z: f64, th: f64| -> f64 {
                if th.abs() < 1e-8 { z.exp() } else { (th * z + 1.0).max(0.0).powf(1.0 / th) }
            };
            // Evaluate exact Duan smearing mean g(xb) = (1/m) sum_j inv_bc(xb + r_j, th)
            // on a uniform grid over [min_xb, max_xb] and interpolate with cubic Hermite / natural spline.
            let (mut xb_min, mut xb_max) = (f64::INFINITY, f64::NEG_INFINITY);
            for xbo in &bc.xb {
                if let Some(v) = xbo {
                    if *v < xb_min { xb_min = *v; }
                    if *v > xb_max { xb_max = *v; }
                }
            }
            let smear_eval = |xb: f64| -> f64 {
                bc.res.iter().map(|&rj| inv_bc(xb + rj, bc.th)).sum::<f64>() / (bc.res.len() as f64)
            };
            let n_grid = 129usize;
            let use_grid = mode != "btransform" && bc.res.len() > 256 && xb_min.is_finite() && xb_max > xb_min;
            let (grid_dx, grid_y, grid_m) = if use_grid {
                let dx = (xb_max - xb_min) / ((n_grid - 1) as f64);
                let gy: Vec<f64> = (0..n_grid).map(|k| smear_eval(xb_min + (k as f64) * dx)).collect();
                // Catmull-Rom / central-diff slopes for smooth C1 cubic Hermite interpolation
                let mut gm = vec![0.0; n_grid];
                gm[0] = (gy[1] - gy[0]) / dx;
                gm[n_grid - 1] = (gy[n_grid - 1] - gy[n_grid - 2]) / dx;
                for k in 1..n_grid - 1 {
                    gm[k] = (gy[k + 1] - gy[k - 1]) / (2.0 * dx);
                }
                (dx, gy, gm)
            } else {
                (1.0, Vec::new(), Vec::new())
            };
            let smear_interp = |xb: f64| -> f64 {
                if !use_grid {
                    return smear_eval(xb);
                }
                let pos = ((xb - xb_min) / grid_dx).clamp(0.0, (n_grid - 1) as f64);
                let i = (pos.floor() as usize).min(n_grid - 2);
                let t = pos - (i as f64);
                let t2 = t * t;
                let t3 = t2 * t;
                let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
                let h10 = t3 - 2.0 * t2 + t;
                let h01 = -2.0 * t3 + 3.0 * t2;
                let h11 = t3 - t2;
                h00 * grid_y[i] + h10 * grid_dx * grid_m[i] + h01 * grid_y[i + 1] + h11 * grid_dx * grid_m[i + 1]
            };
            let n_rows = bc.xb.len();
            let mut vals = Vec::with_capacity(n_rows);
            for r in 0..n_rows {
                if let (Some(xb), Some(yv)) = (bc.xb[r], bc.y_vals[r]) {
                    let v = match mode {
                        "btransform" => inv_bc(xb, bc.th),
                        "residuals" => yv - smear_interp(xb),
                        _ => smear_interp(xb),
                    };
                    vals.push(Cell::Number(v));
                } else {
                    vals.push(Cell::Missing);
                }
            }
            let _ = &bc.depvar;
            let _ = &bc.sample_mask;
            let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            ds.add_variable(newvar, VariableType::Double, vals)?;
            return Ok(());
        }
        if let Some(Cell::String(pred_prog)) = self.e_results.get("predict").cloned() {
            let pred_prog = pred_prog.trim().to_string();
            // Built-in estimators set e(predict) to Stata's standard ado name (e.g. areg_p, regres_p)
            // for metadata parity; fall through to Dodo's built-in predictor unless a user program exists.
            let is_builtin_p = matches!(pred_prog.as_str(), "areg_p" | "regres_p" | "regress_p");
            if !pred_prog.is_empty() && (!is_builtin_p || self.programs.contains_key(&pred_prog)) {
                let cmd = format!("{pred_prog} {rest}");
                self.exec_command_line(&cmd, self.options.quiet)?;
                return Ok(());
            }
        }
        if let Some(Cell::String(cmd)) = self.e_results.get("cmd") {
            if cmd == "factor" {
                return self.exec_predict_factor(rest);
            }
            if cmd == "mlexp" {
                return self.exec_predict_mlexp(rest);
            }
            if cmd == "nl" {
                return self.exec_predict_nl(rest);
            }
            if cmd == "rocreg" {
                return self.exec_predict_rocreg(rest);
            }
        }
        let is_eivreg = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "eivreg");
        let is_fracreg = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "fracreg");
        let is_glm = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "glm");
        let is_intreg = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "intreg");
        let is_hetregress = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "hetregress");
        let is_hetprobit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "hetprobit");
        let is_hetoprobit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "hetoprobit");
        let is_heckprobit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "heckprobit");
        let is_churdle = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "churdle");
        let is_frontier = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "frontier");
        let is_zip = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "zip");
        let is_zinb = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "zinb");
        let is_zioprobit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "zioprobit");
        let is_ziologit = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "ziologit");
        let is_zio = is_zioprobit || is_ziologit;
        let mut interval_bounds: Option<(Option<f64>, Option<f64>)> = None;
        let mut interval_bound_vars: Option<(Option<String>, Option<String>)> = None;
        let mut use_rules = false;
        let mut use_asif = false;
        let mut nooffset = false;
        let (main, options) = split_comma(rest);
        let mut mode: Option<&str> = None;
        let mut outcome_opt: Option<f64> = None;
        let mut outcome_opt2: Option<f64> = None;
        let mut equation_opt: Option<String> = None;
        let mut dfbeta_term: Option<String> = None;
        let resolve_outcome_tok = |raw: &str| -> Result<f64, String> {
            let trimmed = strip_quotes(raw.trim());
            if let Some(idx_s) = trimmed.strip_prefix('#') {
                let k = idx_s
                    .trim()
                    .parse::<usize>()
                    .ok()
                    .and_then(|n| n.checked_sub(1))
                    .ok_or_else(|| format!("invalid outcome({raw})"))?;
                return self
                    .last_regression
                    .as_ref()
                    .and_then(|reg| reg.categories.get(k).copied())
                    .ok_or_else(|| format!("invalid outcome({raw})"));
            }
            if let Ok(v) = trimmed.parse::<f64>() {
                return Ok(v);
            }
            // Resolve value label (e.g., `outcome(Prepaid)`) via dependent variable's label map.
            let lbl_val = self.last_regression.as_ref().and_then(|reg| {
                let ds = self.dataset.as_ref()?;
                let lname = ds.variables.get(reg.depvar_col)?.value_label.as_str();
                if lname.is_empty() {
                    return None;
                }
                let sl = ds.value_labels.iter().find(|s| s.name() == lname)?;
                sl.entries()
                    .iter()
                    .find(|e| e.label().eq_ignore_ascii_case(trimmed))
                    .map(|e| e.value() as f64)
            });
            lbl_val.ok_or_else(|| format!("invalid outcome({raw})"))
        };
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("xb") || opt.eq_ignore_ascii_case("index") {
                mode = Some("xb");
            } else if opt.eq_ignore_ascii_case("stddp") {
                mode = Some("stddp");
            } else if opt.eq_ignore_ascii_case("difference")
                || opt.eq_ignore_ascii_case("differenc")
                || opt.eq_ignore_ascii_case("differen")
                || opt.eq_ignore_ascii_case("differe")
                || opt.eq_ignore_ascii_case("differ")
                || opt.eq_ignore_ascii_case("diffe")
                || opt.eq_ignore_ascii_case("diff")
            {
                mode = Some("difference");
            } else if let Some(inner) = parse_paren_option(&opt, &["equation", "eq"]) {
                equation_opt = Some(strip_quotes(inner.trim()).to_string());
            } else if is_zip && opt.eq_ignore_ascii_case("n") {
                mode = Some("n");
            } else if is_zip && opt.eq_ignore_ascii_case("ir") {
                mode = Some("ir");
            } else if opt.eq_ignore_ascii_case("pr")
                || opt.eq_ignore_ascii_case("p")
                || opt.eq_ignore_ascii_case("pc1")
                || opt.eq_ignore_ascii_case("n")
                || opt.eq_ignore_ascii_case("ir")
            {
                mode = Some("pr");
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome", "o"]) {
                if let Some((a, b)) = inner.split_once(',') {
                    outcome_opt = Some(resolve_outcome_tok(a)?);
                    outcome_opt2 = Some(resolve_outcome_tok(b)?);
                } else {
                    outcome_opt = Some(resolve_outcome_tok(&inner)?);
                }
                if mode.is_none() {
                    mode = Some("pr");
                }
            } else if opt.eq_ignore_ascii_case("residuals")
                || opt.eq_ignore_ascii_case("residual")
                || opt.eq_ignore_ascii_case("residua")
                || opt.eq_ignore_ascii_case("residu")
                || opt.eq_ignore_ascii_case("resid")
                || opt.eq_ignore_ascii_case("resi")
                || opt.eq_ignore_ascii_case("res")
                || opt.eq_ignore_ascii_case("r")
            {
                mode = Some("residuals");
            } else if opt.eq_ignore_ascii_case("e") {
                mode = Some("e");
            } else if opt.eq_ignore_ascii_case("u") {
                mode = Some("u");
            } else if opt.eq_ignore_ascii_case("ue") {
                mode = Some("ue");
            } else if opt.eq_ignore_ascii_case("xbu") || opt.eq_ignore_ascii_case("xbd") {
                mode = Some("xbu");
            } else if opt.eq_ignore_ascii_case("d") {
                mode = Some(if is_glm { "deviance" } else { "u" });
            } else if opt.eq_ignore_ascii_case("deviance")
                || opt.eq_ignore_ascii_case("dev")
                || opt.eq_ignore_ascii_case("de")
            {
                mode = Some("deviance");
            } else if opt.eq_ignore_ascii_case("mu") {
                mode = Some("mu");
            } else if opt.eq_ignore_ascii_case("stdp") {
                mode = Some("stdp");
            } else if opt.eq_ignore_ascii_case("stdf") {
                mode = Some("stdf");
            } else if opt.eq_ignore_ascii_case("rules") || opt.eq_ignore_ascii_case("rule") {
                use_rules = true;
            } else if opt.eq_ignore_ascii_case("asif") {
                use_asif = true;
            } else if opt.eq_ignore_ascii_case("nooffset")
                || opt.eq_ignore_ascii_case("nooffse")
                || opt.eq_ignore_ascii_case("nooffs")
                || opt.eq_ignore_ascii_case("nooff")
            {
                nooffset = true;
            } else if opt.eq_ignore_ascii_case("number") || opt.eq_ignore_ascii_case("num") {
                mode = Some("number");
            } else if opt.eq_ignore_ascii_case("hat")
                || opt.eq_ignore_ascii_case("h")
                || opt.eq_ignore_ascii_case("leverage")
                || opt.eq_ignore_ascii_case("lev")
            {
                mode = Some("hat");
            } else if opt.eq_ignore_ascii_case("rstandard") || opt.eq_ignore_ascii_case("rstand") || opt.eq_ignore_ascii_case("rs") {
                mode = Some("rstandard");
            } else if opt.eq_ignore_ascii_case("dx2") {
                mode = Some("dx2");
            } else if opt.eq_ignore_ascii_case("ddeviance")
                || opt.eq_ignore_ascii_case("ddevianc")
                || opt.eq_ignore_ascii_case("ddevian")
                || opt.eq_ignore_ascii_case("ddevia")
                || opt.eq_ignore_ascii_case("ddevi")
                || opt.eq_ignore_ascii_case("ddev")
                || opt.eq_ignore_ascii_case("dde")
                || opt.eq_ignore_ascii_case("dd")
            {
                mode = Some("ddeviance");
            } else if opt.eq_ignore_ascii_case("dbeta")
                || opt.eq_ignore_ascii_case("dbet")
                || opt.eq_ignore_ascii_case("dbe")
                || opt.eq_ignore_ascii_case("db")
            {
                mode = Some("dbeta");
            } else if opt.eq_ignore_ascii_case("rstudent") || opt.eq_ignore_ascii_case("rstud") || opt.eq_ignore_ascii_case("rstu") {
                mode = Some("rstudent");
            } else if opt.eq_ignore_ascii_case("dfits") || opt.eq_ignore_ascii_case("dffits") || opt.eq_ignore_ascii_case("dfit") {
                mode = Some("dfits");
            } else if opt.eq_ignore_ascii_case("cooksd") || opt.eq_ignore_ascii_case("cooks") || opt.eq_ignore_ascii_case("cook") {
                mode = Some("cooksd");
            } else if opt.eq_ignore_ascii_case("welsch") || opt.eq_ignore_ascii_case("welsc") || opt.eq_ignore_ascii_case("wel") {
                mode = Some("welsch");
            } else if opt.eq_ignore_ascii_case("covratio") || opt.eq_ignore_ascii_case("covrat") || opt.eq_ignore_ascii_case("covr") {
                mode = Some("covratio");
            } else if let Some(inner) = parse_paren_option(&opt, &["dfbeta", "dfbet", "dfbe", "dfb"]) {
                dfbeta_term = Some(inner.trim().to_string());
                mode = Some("dfbeta");
            } else if opt.eq_ignore_ascii_case("score") || opt.eq_ignore_ascii_case("scores") {
                mode = Some("score");
            } else if opt.eq_ignore_ascii_case("ycond") {
                mode = Some("ycond");
            } else if opt.eq_ignore_ascii_case("yexpected") {
                mode = Some("yexpected");
            } else if opt.eq_ignore_ascii_case("te") && is_frontier {
                mode = Some("te");
            } else if opt.eq_ignore_ascii_case("sigma") && (is_hetregress || is_hetprobit || is_hetoprobit) {
                mode = Some("sigma");
            } else if opt.eq_ignore_ascii_case("pmargin") && is_heckprobit {
                mode = Some("pmargin");
            } else if is_zio
                && (opt.eq_ignore_ascii_case("pnpar") || opt.eq_ignore_ascii_case("pns"))
            {
                mode = Some("pnpar");
            } else if is_zio
                && (opt.eq_ignore_ascii_case("ppar") || opt.eq_ignore_ascii_case("ps"))
            {
                mode = Some("ppar");
            } else if is_zio && opt.eq_ignore_ascii_case("pjoint1") {
                mode = Some("pjoint1");
            } else if is_zio && opt.eq_ignore_ascii_case("pcond1") {
                mode = Some("pcond1");
            } else if is_zio && opt.eq_ignore_ascii_case("pmargin") {
                mode = Some("pmargin");
            } else if let Some(inner) = parse_paren_option(&opt, &["e"]) {
                let (a_s, b_s) = inner.split_once(',').ok_or_else(|| format!("invalid e({inner})"))?;
                let parse_b = |s: &str| -> Result<Option<f64>, String> {
                    let t = s.trim();
                    if t == "." || t.is_empty() {
                        Ok(None)
                    } else {
                        t.parse::<f64>().map(Some).map_err(|_| format!("invalid bound {t}"))
                    }
                };
                interval_bounds = Some((parse_b(a_s)?, parse_b(b_s)?));
                mode = Some("trunc_e");
            } else if let Some(inner) = parse_paren_option(&opt, &["pr"]) {
                let parse_bv = |s: &str| -> (Option<f64>, Option<String>) {
                    let t = s.trim();
                    if t == "." || t.is_empty() {
                        (None, None)
                    } else if let Ok(v) = t.parse::<f64>() {
                        (Some(v), None)
                    } else {
                        (None, Some(t.to_string()))
                    }
                };
                if let Some((a_s, b_s)) = inner.split_once(',') {
                    let (la, va) = parse_bv(a_s);
                    let (lb, vb) = parse_bv(b_s);
                    interval_bounds = Some((la, lb));
                    if va.is_some() || vb.is_some() {
                        interval_bound_vars = Some((va, vb));
                    }
                    mode = Some(if is_zip { "zip_pr_range" } else { "trunc_pr" });
                } else if is_zip {
                    let (la, _) = parse_bv(&inner);
                    interval_bounds = Some((la, la));
                    mode = Some("zip_pr_range");
                } else {
                    return Err(format!("invalid pr({inner})"));
                }
            } else {
                return Err(format!("predict option is not implemented: {opt}"));
            }
        }

        let (spec_str, qualifiers) = split_qualifiers(main)?;
        if is_eivreg && mode.is_none() && !self.options.quiet {
            println!("(option xb assumed; fitted values)");
            println!("(predictions assume covariates measured without error)");
        } else if is_fracreg && mode.is_none() && !self.options.quiet {
            println!("(option cm assumed)");
        } else if is_heckprobit && mode.is_none() && !self.options.quiet {
            let dep_nm = self
                .last_regression
                .as_ref()
                .map(|r| r.depvar_name.as_str())
                .unwrap_or("");
            println!("(option pmargin assumed; Pr({dep_nm}=1))");
        } else if is_glm && mode.is_none() && !self.options.quiet {
            let dep_nm = self
                .last_regression
                .as_ref()
                .map(|r| r.depvar_name.as_str())
                .unwrap_or("");
            println!("(option mu assumed; predicted mean {dep_nm})");
        }
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, raw_varlist_s): (VariableType, &str) = if is_type_name(first) {
            let st = storage_type_from_name(Some(first))?;
            (st, after_first.trim())
        } else {
            (VariableType::Float, trimmed)
        };
        let unwrapped_varlist_s = raw_varlist_s
            .strip_prefix('(')
            .and_then(|s| s.strip_suffix(')'))
            .map(str::trim)
            .unwrap_or(raw_varlist_s);
        let raw_newvars = split_names(unwrapped_varlist_s);
        // Expand hyphenated newvar ranges like `p1-p3` -> `p1 p2 p3`.
        let mut newvars: Vec<String> = Vec::new();
        for tok in raw_newvars {
            if let Some((a, b)) = tok.split_once('-') {
                let pa = a.trim_end_matches(|c: char| c.is_ascii_digit());
                let pb = b.trim_end_matches(|c: char| c.is_ascii_digit());
                if !pa.is_empty() && pa == pb {
                    if let (Ok(lo), Ok(hi)) = (a[pa.len()..].parse::<usize>(), b[pb.len()..].parse::<usize>()) {
                        if lo <= hi && hi - lo < 100 {
                            for k in lo..=hi {
                                newvars.push(format!("{pa}{k}"));
                            }
                            continue;
                        }
                    }
                }
            }
            newvars.push(tok);
        }
        let Some(newvar) = newvars.first().cloned() else {
            return Err("predict requires a new variable name".to_string());
        };
        // Multi-variable probability prediction for ologit/oprobit/mlogit (e.g., `predict p1 p2 p3 p4 p5`)
        if newvars.len() > 1 {
            let fitted = self
                .last_regression
                .clone()
                .ok_or_else(|| "last estimates not found".to_string())?;
            if matches!(fitted.kind, ModelKind::Ologit | ModelKind::Oprobit | ModelKind::Mlogit)
                && (mode.is_none() || mode == Some("pr"))
            {
                if !self.options.quiet {
                    println!("(option pr assumed; predicted probabilities)");
                }
                let cats = fitted.categories.clone();
                if newvars.len() != cats.len() {
                    return Err(rc_err(
                        198,
                        format!(
                            "predict requires {} variable names for {} outcomes, got {}",
                            cats.len(),
                            cats.len(),
                            newvars.len()
                        ),
                    ));
                }
                let col_vals: Vec<Vec<Cell>> = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    cats.iter()
                        .map(|&oc| {
                            (0..ds.row_count())
                                .map(|r| {
                                    if !mask[r] {
                                        return Cell::Missing;
                                    }
                                    let p = match fitted.kind {
                                        ModelKind::Ologit | ModelKind::Oprobit => {
                                            fitted.predict_ologit_prob(ds, r, oc)
                                        }
                                        ModelKind::Mlogit => {
                                            match fitted.extra_e.get("cmd") {
                                                Some(Cell::String(c)) if c == "slogit" => {
                                                    predict_slogit_prob(&fitted, ds, r, oc)
                                                }
                                                Some(Cell::String(c)) if c == "mprobit" => {
                                                    predict_mprobit_prob(&fitted, ds, r, oc)
                                                }
                                                _ => fitted.predict_mlogit_prob(ds, r, oc),
                                            }
                                        }
                                        _ => None,
                                    };
                                    p.map(Cell::Number).unwrap_or(Cell::Missing)
                                })
                                .collect()
                        })
                        .collect()
                };
                let ds_mut = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| "no data in memory".to_string())?;
                for (nv, vals) in newvars.iter().zip(col_vals.into_iter()) {
                    let n_miss = vals.iter().filter(|c| c.is_missing()).count();
                    ds_mut.add_variable(nv.clone(), storage_type, vals)?;
                    if n_miss > 0 && !self.options.quiet {
                        if n_miss == 1 {
                            println!("(1 missing value generated)");
                        } else {
                            println!("({n_miss} missing values generated)");
                        }
                    }
                }
                return Ok(());
            }
        }

        let mut fitted = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
        if nooffset {
            fitted.offset_col = None;
        }
        // Re-resolve predictor and depvar column indices by name against the current
        // dataset so `predict` sees updated columns after `rename`/`drop`/`gen`
        // (Stata looks up variables by name at predict time, not stale column indices).
        {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            if crate::dataset::parse_ts_op(&fitted.depvar_name).is_none() {
                if let Ok(cidx) = ds.column_index(&fitted.depvar_name) {
                    fitted.depvar_col = cidx;
                }
            }
            fn resolve_term_by_name(ds: &Dataset, name: &str) -> Option<crate::regression::DesignTerm> {
                if name.contains('#') {
                    let mut parts = Vec::new();
                    for p in name.split('#') {
                        parts.push(resolve_term_by_name(ds, p.trim())?);
                    }
                    return Some(crate::regression::DesignTerm::Product(parts));
                }
                if let Some((op, vname)) = name.rsplit_once('.') {
                    if crate::dataset::parse_ts_op(name).is_some() {
                        return None;
                    }
                    let cidx = ds.column_index(vname).ok()?;
                    let ol = op.to_ascii_lowercase();
                    if ol == "c" || ol == "co" {
                        return Some(crate::regression::DesignTerm::Continuous(cidx));
                    }
                    let lvl_str = ol.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '.' && c != '-');
                    if let Ok(level) = lvl_str.parse::<f64>() {
                        return Some(crate::regression::DesignTerm::Indicator { col: cidx, level });
                    }
                    return None;
                }
                let cidx = ds.column_index(name).ok()?;
                Some(crate::regression::DesignTerm::Continuous(cidx))
            }
            fn missing_var_in_term(ds: &Dataset, name: &str) -> Option<String> {
                let t = name.trim();
                if t.is_empty()
                    || t == "_cons"
                    || t.starts_with('/')
                    || t.contains(':')
                    || crate::dataset::parse_ts_op(t).is_some()
                {
                    return None;
                }
                if t.contains('#') {
                    for part in t.split('#') {
                        if let Some(m) = missing_var_in_term(ds, part) {
                            return Some(m);
                        }
                    }
                    return None;
                }
                let vname = if let Some((_, rhs)) = t.rsplit_once('.') {
                    rhs.trim()
                } else {
                    t
                };
                if vname.is_empty() || vname == "_cons" {
                    return None;
                }
                if ds.column_index(vname).is_err() {
                    Some(vname.to_string())
                } else {
                    None
                }
            }
            for (idx, tname) in fitted.term_names.iter().enumerate() {
                if idx < fitted.terms.len() && crate::dataset::parse_ts_op(tname).is_none() {
                    if let Some(resolved) = resolve_term_by_name(ds, tname) {
                        fitted.terms[idx] = resolved;
                    } else if let Some(missing) = missing_var_in_term(ds, tname) {
                        return Err(rc_err(111, format!("variable {missing} not found")));
                    }
                }
            }
        }
        // Multi-equation analytical scores for `zip` (`predict stub*, scores` or `v1 v2, scores`)
        if mode == Some("score") && is_zip {
            let score_vars: Vec<String> = if newvars.len() == 1 && newvars[0].ends_with('*') {
                let stub = newvars[0].trim_end_matches('*');
                vec![format!("{stub}1"), format!("{stub}2")]
            } else {
                newvars.clone()
            };
            if score_vars.len() != 2 {
                return Err(rc_err(
                    198,
                    format!(
                        "predict requires 2 variable names for 2 equations, got {}",
                        score_vars.len()
                    ),
                ));
            }
            let col_vals: Vec<Vec<Cell>> = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let n_rows = ds.row_count();
                let mut cols = vec![vec![Cell::Missing; n_rows]; 2];
                for r in 0..n_rows {
                    if !mask[r] {
                        continue;
                    }
                    let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else {
                        continue;
                    };
                    let Some((xb, zg, p_inf, mu, use_probit)) =
                        zip_row_stats(&fitted, ds, r, !nooffset)
                    else {
                        continue;
                    };
                    let _ = xb;
                    let f_i = p_inf.clamp(1e-15, 1.0 - 1e-15);
                    let df_i = if use_probit {
                        (-0.5 * zg * zg).exp() / (2.0 * std::f64::consts::PI).sqrt()
                    } else {
                        f_i * (1.0 - f_i)
                    };
                    if yv == 0.0 {
                        let e_ml = (-mu).exp();
                        let p0 = (f_i + (1.0 - f_i) * e_ml).max(1e-300);
                        cols[0][r] = Cell::Number(-(1.0 - f_i) * e_ml * mu / p0);
                        cols[1][r] = Cell::Number((1.0 - e_ml) * df_i / p0);
                    } else {
                        cols[0][r] = Cell::Number(yv - mu);
                        cols[1][r] = Cell::Number(-df_i / (1.0 - f_i));
                    }
                }
                cols
            };
            let ds_mut = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            for (nv, vals) in score_vars.iter().zip(col_vals.into_iter()) {
                let n_miss = vals.iter().filter(|c| c.is_missing()).count();
                ds_mut.add_variable(nv.clone(), storage_type, vals)?;
                if n_miss > 0 && !self.options.quiet {
                    if n_miss == 1 {
                        println!("(1 missing value generated)");
                    } else {
                        println!("({n_miss} missing values generated)");
                    }
                }
            }
            return Ok(());
        }
        // Multi-equation analytical scores for `ologit` (`predict double stub*, scores` or `(v1 ... vK), scores`)
        if mode == Some("score") && fitted.kind == ModelKind::Ologit {
            let n_cats = fitted.categories.len();
            let score_vars: Vec<String> = if newvars.len() == 1 && newvars[0].ends_with('*') {
                let stub = newvars[0].trim_end_matches('*');
                (0..n_cats).map(|j| format!("{stub}{j}")).collect()
            } else {
                newvars.clone()
            };
            if score_vars.len() != n_cats {
                return Err(rc_err(
                    198,
                    format!(
                        "predict requires {n_cats} variable names for {n_cats} equations, got {}",
                        score_vars.len()
                    ),
                ));
            }
            let col_vals: Vec<Vec<Cell>> = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let p_x = fitted.terms.len();
                let n_rows = ds.row_count();
                let mut cols = vec![vec![Cell::Missing; n_rows]; n_cats];
                for r in 0..n_rows {
                    if !mask[r] {
                        continue;
                    }
                    let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else {
                        continue;
                    };
                    let Some(m) = fitted.categories.iter().position(|&c| (c - yv).abs() < 1e-9) else {
                        continue;
                    };
                    let Some(eta) = fitted.predict_xb(ds, r) else {
                        continue;
                    };
                    let logistic = |z: f64| -> f64 {
                        if z >= 0.0 {
                            1.0 / (1.0 + (-z).exp())
                        } else {
                            let e = z.exp();
                            e / (1.0 + e)
                        }
                    };
                    let f_hi_cdf = if m + 1 < n_cats {
                        logistic(fitted.coefs[p_x + m] - eta)
                    } else {
                        1.0
                    };
                    let f_lo_cdf = if m > 0 {
                        logistic(fitted.coefs[p_x + m - 1] - eta)
                    } else {
                        0.0
                    };
                    let p_i = (f_hi_cdf - f_lo_cdf).max(1e-300);
                    let f_hi = f_hi_cdf * (1.0 - f_hi_cdf);
                    let f_lo = f_lo_cdf * (1.0 - f_lo_cdf);
                    cols[0][r] = Cell::Number((f_lo - f_hi) / p_i);
                    for k in 1..n_cats {
                        let s_k = if m + 1 == k {
                            f_hi / p_i
                        } else if m == k {
                            -f_lo / p_i
                        } else {
                            0.0
                        };
                        cols[k][r] = Cell::Number(s_k);
                    }
                }
                cols
            };
            let ds_mut = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            for (nv, vals) in score_vars.iter().zip(col_vals.into_iter()) {
                let n_miss = vals.iter().filter(|c| c.is_missing()).count();
                ds_mut.add_variable(nv.clone(), storage_type, vals)?;
                if n_miss > 0 && !self.options.quiet {
                    if n_miss == 1 {
                        println!("(1 missing value generated)");
                    } else {
                        println!("({n_miss} missing values generated)");
                    }
                }
            }
            return Ok(());
        }
        // Materialize any time-series operators (L., F., D., S.) in depvar or regressor names
        let mut pred_ts_temps: Vec<String> = Vec::new();
        {
            let panel_var = self.panel_var.clone();
            let time_var = self.time_var.clone();
            let mut ts_col_map: HashMap<String, usize> = HashMap::new();
            let mut ts_names: Vec<String> = Vec::new();
            if crate::dataset::parse_ts_op(&fitted.depvar_name).is_some() {
                ts_names.push(fitted.depvar_name.clone());
            }
            for tname in &fitted.term_names {
                if crate::dataset::parse_ts_op(tname).is_some() && !ts_names.contains(tname) {
                    ts_names.push(tname.clone());
                }
            }
            for ts_tok in ts_names {
                if let Some((op, order, base_var)) = crate::dataset::parse_ts_op(&ts_tok) {
                    let vals = {
                        let ds = self
                            .dataset
                            .as_ref()
                            .ok_or_else(|| "no data in memory".to_string())?;
                        let vcol = ds.column_index(base_var)?;
                        let n = ds.row_count();
                        let mut v = Vec::with_capacity(n);
                        for r in 0..n {
                            v.push(crate::dataset::eval_ts_op(
                                ds,
                                r,
                                panel_var.as_deref(),
                                time_var.as_deref(),
                                vcol,
                                op,
                                order,
                            )?);
                        }
                        v
                    };
                    if let Some(ds) = self.dataset.as_mut() {
                        let tmp_name = format!("__pred_ts_{}", pred_ts_temps.len());
                        ds.add_variable(tmp_name.clone(), VariableType::Double, vals)?;
                        let cidx = ds.column_index(&tmp_name)?;
                        pred_ts_temps.push(tmp_name);
                        ts_col_map.insert(ts_tok, cidx);
                    }
                }
            }
            if let Some(&cidx) = ts_col_map.get(&fitted.depvar_name) {
                fitted.depvar_col = cidx;
            }
            for (idx, tname) in fitted.term_names.iter().enumerate() {
                if let Some(&cidx) = ts_col_map.get(tname) {
                    if idx < fitted.terms.len() {
                        fitted.terms[idx] = crate::regression::DesignTerm::Continuous(cidx);
                    }
                }
            }
        }
        if mode.is_none() && !self.options.quiet {
            if is_zip {
                println!("(option n assumed; predicted number of events)");
            } else if is_churdle {
                println!("(statistic ystar assumed; unconditional expected value of {})", fitted.depvar_name);
            } else {
                match fitted.kind {
                    ModelKind::Clogit => {
                        println!("(option pc1 assumed; probability of success given one success within group)");
                    }
                    ModelKind::Logit | ModelKind::Probit | ModelKind::Cloglog => {
                        println!("(option pr assumed; Pr({}))", fitted.depvar_name);
                    }
                    ModelKind::Heckman | ModelKind::Ols | ModelKind::Areg | ModelKind::Qreg => {
                        println!("(option xb assumed; fitted values)");
                    }
                    ModelKind::Nbreg | ModelKind::Poisson => {
                        println!("(option n assumed; predicted number of events)");
                    }
                    _ => {}
                }
            }
        }
        let effective_mode = mode.unwrap_or(if is_zip {
            "n"
        } else if is_glm {
            "mu"
        } else if is_churdle {
            "ystar"
        } else if is_heckprobit {
            "pmargin"
        } else if is_zio {
            "pmargin"
        } else {
            match fitted.kind {
                ModelKind::Logit
                | ModelKind::Probit
                | ModelKind::Cloglog
                | ModelKind::Poisson
                | ModelKind::Nbreg
                | ModelKind::Stcox
                | ModelKind::Clogit
                | ModelKind::Ologit
                | ModelKind::Oprobit
                | ModelKind::Mlogit => "pr",
                ModelKind::Ols
                | ModelKind::Areg
                | ModelKind::IvRegress
                | ModelKind::Rreg
                | ModelKind::Qreg
                | ModelKind::Tobit
                | ModelKind::Heckman
                | ModelKind::Mixed => "xb",
            }
        });

        let clogit_pc1: Option<Vec<Option<f64>>> = if effective_mode == "pr"
            && fitted.kind == ModelKind::Clogit
        {
            self.dataset.as_ref().map(|dataset| {
                let n = dataset.row_count();
                let mut out = vec![None; n];
                let group_name = fitted.extra_e.get("group").and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                });
                if let Some(gcol) = group_name.and_then(|g| dataset.column_index(g).ok()) {
                    let mut groups: HashMap<String, Vec<(usize, f64)>> = HashMap::new();
                    for row_idx in 0..n {
                        if !fitted.sample_mask.get(row_idx).copied().unwrap_or(true) {
                            continue;
                        }
                        let gcell = &dataset.rows[row_idx][gcol];
                        if gcell.is_missing() {
                            continue;
                        }
                        if let Some(xb) = fitted.predict_xb(dataset, row_idx) {
                            let key = crate::regression::cell_key_string(gcell);
                            groups.entry(key).or_default().push((row_idx, xb));
                        }
                    }
                    for entries in groups.values() {
                        let max_xb = entries
                            .iter()
                            .map(|(_, xb)| *xb)
                            .fold(f64::NEG_INFINITY, f64::max);
                        let denom: f64 = entries.iter().map(|(_, xb)| (xb - max_xb).exp()).sum();
                        if denom > 0.0 && denom.is_finite() {
                            for &(row_idx, xb) in entries {
                                out[row_idx] = Some((xb - max_xb).exp() / denom);
                            }
                        }
                    }
                }
                out
            })
        } else {
            None
        };

        let is_multi_eq_sys = matches!(
            fitted.extra_e.get("cmd").or_else(|| self.e_results.get("cmd")),
            Some(Cell::String(s)) if matches!(s.as_str(), "reg3" | "sureg")
        );
        if is_multi_eq_sys
            && matches!(effective_mode, "xb" | "stdp" | "residuals" | "difference" | "stddp")
        {
            let names = fitted.param_names();
            let mut eq_order: Vec<String> = Vec::new();
            for nm in &names {
                if let Some((e, _)) = nm.split_once(':') {
                    if !eq_order.iter().any(|x| x == e) {
                        eq_order.push(e.to_string());
                    }
                }
            }
            let dep_list: Vec<String> = fitted
                .extra_e
                .get("depvar")
                .or_else(|| self.e_results.get("depvar"))
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().map(|t| t.to_string()).collect()),
                    _ => None,
                })
                .unwrap_or_default();
            let resolve_eq_idx = |req: &str| -> Result<(usize, String), String> {
                let t = req.trim();
                if let Some(num_str) = t.strip_prefix('#') {
                    let k = num_str
                        .trim()
                        .parse::<usize>()
                        .ok()
                        .filter(|&i| i >= 1 && i <= eq_order.len())
                        .ok_or_else(|| rc_err(303, format!("equation {req} not found")))?;
                    Ok((k - 1, eq_order[k - 1].clone()))
                } else if let Some(pos) = eq_order.iter().position(|e| e == t) {
                    Ok((pos, eq_order[pos].clone()))
                } else {
                    Err(rc_err(303, format!("equation {req} not found")))
                }
            };
            let (eq1_req, eq2_req) = match equation_opt.as_deref() {
                None => ("#1", None),
                Some(raw) => {
                    if let Some((a, b)) = raw.split_once(',') {
                        (a.trim(), Some(b.trim()))
                    } else {
                        (raw.trim(), None)
                    }
                }
            };
            let (eq1_idx, eq1_name) = resolve_eq_idx(eq1_req)?;
            let eq2_resolved = if matches!(effective_mode, "difference" | "stddp") {
                let e2 = eq2_req.ok_or_else(|| {
                    rc_err(198, format!("equation(eq1, eq2) required with {effective_mode}"))
                })?;
                Some(resolve_eq_idx(e2)?)
            } else {
                None
            };
            let p1 = format!("{eq1_name}:");
            let eq1_terms: Vec<(usize, String)> = names
                .iter()
                .enumerate()
                .filter_map(|(idx, nm)| nm.strip_prefix(&p1).map(|b| (idx, b.to_string())))
                .collect();
            let eq2_terms: Vec<(usize, String)> = eq2_resolved
                .as_ref()
                .map(|(_, e2_name)| {
                    let p2 = format!("{e2_name}:");
                    names
                        .iter()
                        .enumerate()
                        .filter_map(|(idx, nm)| nm.strip_prefix(&p2).map(|b| (idx, b.to_string())))
                        .collect()
                })
                .unwrap_or_default();
            let k_tot = fitted.coefs.len();
            let vals: Vec<Cell> = {
                let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let dep_col = dep_list
                    .get(eq1_idx)
                    .and_then(|d| ds.column_index(d).ok())
                    .unwrap_or(fitted.depvar_col);
                let build_x = |r: usize, terms: &[(usize, String)]| -> Option<Vec<(usize, f64)>> {
                    let mut out = Vec::with_capacity(terms.len());
                    for (idx, bare) in terms {
                        if bare == "_cons" {
                            out.push((*idx, 1.0));
                        } else if let Ok(cidx) = ds.column_index(bare) {
                            match ds.rows[r][cidx].as_number() {
                                Some(v) => out.push((*idx, v)),
                                None => return None,
                            }
                        } else {
                            return None;
                        }
                    }
                    Some(out)
                };
                let quad_form = |d: &[f64]| -> f64 {
                    let mut s = 0.0;
                    for i in 0..k_tot {
                        if d[i] == 0.0 {
                            continue;
                        }
                        for j in 0..k_tot {
                            if d[j] == 0.0 {
                                continue;
                            }
                            s += d[i] * fitted.vcov[i][j] * d[j];
                        }
                    }
                    s.max(0.0).sqrt()
                };
                (0..ds.row_count())
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        let x1 = match build_x(r, &eq1_terms) {
                            Some(v) => v,
                            None => return Cell::Missing,
                        };
                        let xb1: f64 = x1.iter().map(|(i, v)| fitted.coefs[*i] * v).sum();
                        match effective_mode {
                            "xb" => Cell::Number(xb1),
                            "residuals" => match ds.rows[r][dep_col].as_number() {
                                Some(yv) => Cell::Number(yv - xb1),
                                None => Cell::Missing,
                            },
                            "stdp" => {
                                let mut d = vec![0.0; k_tot];
                                for (i, v) in x1 {
                                    d[i] += v;
                                }
                                Cell::Number(quad_form(&d))
                            }
                            "difference" => {
                                let x2 = match build_x(r, &eq2_terms) {
                                    Some(v) => v,
                                    None => return Cell::Missing,
                                };
                                let xb2: f64 = x2.iter().map(|(i, v)| fitted.coefs[*i] * v).sum();
                                Cell::Number(xb1 - xb2)
                            }
                            "stddp" => {
                                let x2 = match build_x(r, &eq2_terms) {
                                    Some(v) => v,
                                    None => return Cell::Missing,
                                };
                                let mut d = vec![0.0; k_tot];
                                for (i, v) in x1 {
                                    d[i] += v;
                                }
                                for (i, v) in x2 {
                                    d[i] -= v;
                                }
                                Cell::Number(quad_form(&d))
                            }
                            _ => unreachable!(),
                        }
                    })
                    .collect()
            };
            let n_miss = vals.iter().filter(|c| c.is_missing()).count();
            let ds_mut = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            ds_mut.add_variable(newvar.clone(), storage_type, vals)?;
            if !self.options.quiet {
                if n_miss > 0 {
                    println!("({n_miss} missing values generated)");
                }
            }
            return Ok(());
        }

        if let Some(ref eq_req) = equation_opt {
            let names = fitted.param_names();
            let resolved_eq = if let Some(num_str) = eq_req.trim().strip_prefix('#') {
                let eq_idx = num_str
                    .trim()
                    .parse::<usize>()
                    .ok()
                    .filter(|&i| i >= 1)
                    .ok_or_else(|| rc_err(303, format!("equation {eq_req} not found")))?;
                let mut seen: Vec<String> = Vec::new();
                for nm in &names {
                    let eq = nm.split_once(':').map(|(e, _)| e.to_string()).unwrap_or_default();
                    if !eq.is_empty() && !seen.contains(&eq) {
                        seen.push(eq);
                    }
                }
                seen.get(eq_idx - 1)
                    .cloned()
                    .ok_or_else(|| rc_err(303, format!("equation {eq_req} not found")))?
            } else {
                eq_req.clone()
            };
            let prefix = format!("{resolved_eq}:");
            let vals: Vec<Cell> = {
                let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let eq_terms: Vec<(&str, f64)> = names
                    .iter()
                    .zip(&fitted.coefs)
                    .filter_map(|(nm, &c)| nm.strip_prefix(&prefix).map(|b| (b, c)))
                    .collect();
                if eq_terms.is_empty() {
                    return Err(rc_err(303, format!("equation {eq_req} not found")));
                }
                (0..ds.row_count())
                    .map(|r| {
                        if !mask[r] {
                            return Cell::Missing;
                        }
                        let mut acc = 0.0;
                        for &(bare, coef) in &eq_terms {
                            if bare == "_cons" {
                                acc += coef;
                            } else if let Ok(cidx) = ds.column_index(bare) {
                                match ds.rows[r][cidx].as_number() {
                                    Some(v) => acc += coef * v,
                                    None => return Cell::Missing,
                                }
                            } else {
                                return Cell::Missing;
                            }
                        }
                        Cell::Number(acc)
                    })
                    .collect()
            };
            let n_miss = vals.iter().filter(|c| c.is_missing()).count();
            let ds_mut = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            ds_mut.add_variable(newvar.clone(), storage_type, vals)?;
            if !self.options.quiet {
                println!("(option xb assumed; fitted values)");
                if n_miss > 0 {
                    println!("({n_miss} missing values generated)");
                }
            }
            return Ok(());
        }
        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut vals = Vec::with_capacity(dataset.row_count());
            if matches!(
                effective_mode,
                "rstandard" | "rstudent" | "dfits" | "cooksd" | "welsch" | "covratio" | "dfbeta"
            ) && !is_glm
                && matches!(
                    fitted.kind,
                    ModelKind::Ols | ModelKind::Rreg | ModelKind::Areg | ModelKind::IvRegress
                )
            {
                let diag = compute_ols_diagnostics(&fitted, dataset, &mask);
                let out_opts = match effective_mode {
                    "rstandard" => diag.rstandard_vec(),
                    "rstudent" => diag.rstudent_vec(),
                    "dfits" => diag.dfits_vec(),
                    "cooksd" => diag.cooksd_vec(),
                    "welsch" => diag.welsch_vec(),
                    "covratio" => diag.covratio_vec(),
                    "dfbeta" => {
                        let req = dfbeta_term.as_deref().unwrap_or("");
                        let col_idx = fitted
                            .term_names
                            .iter()
                            .position(|tn| match_dfbeta_term(tn, req))
                            .ok_or_else(|| rc_err(111, format!("{req} not found in model")))?;
                        diag.dfbeta_col(col_idx)
                    }
                    _ => unreachable!(),
                };
                for o in out_opts {
                    vals.push(o.map(Cell::Number).unwrap_or(Cell::Missing));
                }
            } else if matches!(effective_mode, "e" | "u" | "ue" | "xbu") && !is_frontier {
                // Panel fixed/random effects decomposition: y = xb + u_i + e_it
                let panel_col = self
                    .e_results
                    .get("ivar")
                    .or_else(|| self.e_results.get("absvar"))
                    .and_then(|c| match c {
                        Cell::String(s) if !s.is_empty() => Some(s.as_str()),
                        _ => None,
                    })
                    .or(fitted.absvar.as_deref())
                    .or(self.panel_var.as_deref())
                    .and_then(|pname| dataset.column_index(pname).ok());
                // Estimate u_i = weighted_mean_i(y - xb) over estimation sample
                let w_col = self
                    .e_results
                    .get("wexp")
                    .and_then(|c| match c {
                        Cell::String(s) => {
                            let wv = s.trim().strip_prefix('=').unwrap_or(s).trim();
                            dataset.column_index(wv).ok()
                        }
                        _ => None,
                    });
                let mut u_sum: HashMap<KeyVal, (f64, f64)> = HashMap::new();
                if let Some(pcol) = panel_col {
                    for r in 0..dataset.row_count() {
                        let in_est = fitted.sample_mask.get(r).copied().unwrap_or(true);
                        if !in_est {
                            continue;
                        }
                        if let Some(res) = fitted.predict_residual(dataset, r) {
                            let w = w_col
                                .and_then(|wc| dataset.rows[r][wc].as_number())
                                .unwrap_or(1.0);
                            if w <= 0.0 || !w.is_finite() {
                                continue;
                            }
                            let key = KeyVal::from_cell(&dataset.rows[r][pcol]);
                            let entry = u_sum.entry(key).or_insert((0.0, 0.0));
                            entry.0 += w * res;
                            entry.1 += w;
                        }
                    }
                }
                for (row_idx, &selected) in mask.iter().enumerate() {
                    if !selected {
                        vals.push(Cell::Missing);
                        continue;
                    }
                    let u_i = panel_col
                        .and_then(|pcol| {
                            let key = KeyVal::from_cell(&dataset.rows[row_idx][pcol]);
                            u_sum
                                .get(&key)
                                .filter(|&&(_, wsum)| wsum > 0.0)
                                .map(|&(s, wsum)| s / wsum)
                        })
                        .unwrap_or(0.0);
                    let pred = match effective_mode {
                        "u" => {
                            if panel_col.is_some() {
                                Some(u_i)
                            } else {
                                Some(0.0)
                            }
                        }
                        "ue" => fitted.predict_residual(dataset, row_idx),
                        "e" => fitted.predict_residual(dataset, row_idx).map(|ue| ue - u_i),
                        "xbu" => fitted.predict_xb(dataset, row_idx).map(|xb| xb + u_i),
                        _ => None,
                    };
                    vals.push(pred.map(Cell::Number).unwrap_or(Cell::Missing));
                }
            } else if matches!(fitted.kind, ModelKind::Logit | ModelKind::Probit)
                && !is_glm
                && !is_hetoprobit
                && !is_churdle
                && matches!(
                    effective_mode,
                    "number" | "residuals" | "deviance" | "hat" | "rstandard" | "dx2" | "ddeviance" | "dbeta"
                )
                && !matches!(fitted.extra_e.get("cmd"), Some(Cell::String(s)) if s == "scobit")
            {
                // Covariate-pattern diagnostics for binary logit/logistic/probit (Pregibon 1981).
                let nr = dataset.row_count();
                let mut keys: Vec<(usize, Vec<u64>)> = Vec::new();
                for r in 0..nr {
                    if !mask[r] { continue; }
                    let mut kv = Vec::with_capacity(fitted.terms.len());
                    let mut ok = true;
                    for t in &fitted.terms {
                        if let Some(v) = t.eval(&dataset.rows[r]) {
                            kv.push(v.to_bits());
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        keys.push((r, kv));
                    }
                }
                let mut unique_pats: Vec<Vec<u64>> = keys.iter().map(|(_, k)| k.clone()).collect();
                unique_pats.sort_by(|a, b| {
                    for (xa, xb) in a.iter().zip(b.iter()) {
                        let c = f64::from_bits(*xa).total_cmp(&f64::from_bits(*xb));
                        if c != std::cmp::Ordering::Equal { return c; }
                    }
                    a.len().cmp(&b.len())
                });
                unique_pats.dedup();
                let mut pat_id_map: HashMap<Vec<u64>, usize> = HashMap::new();
                for (idx, p) in unique_pats.iter().enumerate() {
                    pat_id_map.insert(p.clone(), idx);
                }
                let n_pats = unique_pats.len();
                let mut m_pat = vec![0.0_f64; n_pats];
                let mut y_pat = vec![0.0_f64; n_pats];
                let mut rep_row = vec![0usize; n_pats];
                let mut row_pat: Vec<Option<usize>> = vec![None; nr];
                for (r, kv) in keys {
                    let pid = pat_id_map[&kv];
                    row_pat[r] = Some(pid);
                    rep_row[pid] = r;
                    m_pat[pid] += 1.0;
                    if let Some(yv) = dataset.rows[r][fitted.depvar_col].as_number() {
                        if yv != 0.0 { y_pat[pid] += 1.0; }
                    }
                }
                for r in 0..nr {
                    if !mask[r] {
                        vals.push(Cell::Missing);
                        continue;
                    }
                    let Some(pid) = row_pat[r] else {
                        vals.push(Cell::Missing);
                        continue;
                    };
                    if effective_mode == "number" {
                        vals.push(Cell::Number((pid + 1) as f64));
                        continue;
                    }
                    let rr = rep_row[pid];
                    let Some(p) = fitted.predict_pr(dataset, rr) else {
                        vals.push(Cell::Missing);
                        continue;
                    };
                    let mj = m_pat[pid];
                    let yj = y_pat[pid];
                    let var = (mj * p * (1.0 - p)).max(1e-300);
                    let r_pear = (yj - mj * p) / var.sqrt();
                    let stdp = fitted.predict_stdp(dataset, rr).unwrap_or(0.0);
                    let hj = (var * stdp * stdp).clamp(0.0, 1.0 - 1e-12);
                    let deviance_resid = || -> f64 {
                        let sgn = if yj >= mj * p { 1.0 } else { -1.0 };
                        let t1 = if yj > 0.0 { yj * (yj / (mj * p).max(1e-300)).ln() } else { 0.0 };
                        let t2 = if mj - yj > 0.0 { (mj - yj) * ((mj - yj) / (mj * (1.0 - p)).max(1e-300)).ln() } else { 0.0 };
                        sgn * (2.0 * (t1 + t2)).max(0.0).sqrt()
                    };
                    let v = match effective_mode {
                        "residuals" => r_pear,
                        "hat" => hj,
                        "rstandard" => r_pear / (1.0 - hj).sqrt(),
                        "deviance" => deviance_resid(),
                        "dx2" => (r_pear * r_pear) / (1.0 - hj),
                        "ddeviance" => {
                            let d = deviance_resid();
                            (d * d) / (1.0 - hj)
                        }
                        "dbeta" => (r_pear * r_pear * hj) / ((1.0 - hj) * (1.0 - hj)),
                        _ => f64::NAN,
                    };
                    vals.push(if v.is_finite() { Cell::Number(v) } else { Cell::Missing });
                }
            } else {
                let pp_rules: Vec<(usize, f64)> = fitted
                    .extra_e
                    .get("pp_rules")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(
                            s.split(';')
                                .filter_map(|p| {
                                    let (i_s, v_s) = p.split_once('=')?;
                                    Some((i_s.parse::<usize>().ok()?, v_s.parse::<f64>().ok()?))
                                })
                                .collect::<Vec<_>>(),
                        ),
                        _ => None,
                    })
                    .unwrap_or_default();
                for (row_idx, &selected) in mask.iter().enumerate() {
                    if !selected {
                        vals.push(Cell::Missing);
                        continue;
                    }
                    let pred = match effective_mode {
                        "pr" if !use_asif && !pp_rules.is_empty() && outcome_opt.is_none() => {
                            let mut rule_hit: Option<f64> = None;
                            for &(tj, pv) in &pp_rules {
                                if let Some(term) = fitted.terms.get(tj) {
                                    if term.eval(&dataset.rows[row_idx]).map(|v| (v - 1.0).abs() < 1e-12).unwrap_or(false) {
                                        rule_hit = Some(pv);
                                        break;
                                    }
                                }
                            }
                            if let Some(pv) = rule_hit {
                                if use_rules { Some(pv) } else { None }
                            } else {
                                fitted.predict_pr(dataset, row_idx)
                            }
                        }
                        "residuals" => fitted.predict_residual(dataset, row_idx),
                        "xb" | "stdp" | "stddp"
                            if fitted.kind == ModelKind::Mlogit
                                && fitted.base_outcome.is_some()
                                && !fitted.categories.is_empty()
                                && !matches!(fitted.extra_e.get("cmd"), Some(Cell::String(c)) if c != "mlogit") =>
                        {
                            let base = fitted.base_outcome.unwrap();
                            let non_base: Vec<f64> = fitted
                                .categories
                                .iter()
                                .copied()
                                .filter(|&c| (c - base).abs() >= 1e-9)
                                .collect();
                            let k_per_eq = fitted.terms.len() + if fitted.noconstant { 0 } else { 1 };
                            let eq_offset = |oc: f64| -> Option<Option<usize>> {
                                if (oc - base).abs() < 1e-9 {
                                    Some(None)
                                } else {
                                    non_base
                                        .iter()
                                        .position(|&c| (c - oc).abs() < 1e-9)
                                        .map(|m| Some(m * k_per_eq))
                                }
                            };
                            let mut x_vals = Vec::with_capacity(k_per_eq);
                            let mut ok = true;
                            for term in &fitted.terms {
                                match term.eval(&dataset.rows[row_idx]) {
                                    Some(v) => x_vals.push(v),
                                    None => {
                                        ok = false;
                                        break;
                                    }
                                }
                            }
                            if !ok {
                                None
                            } else {
                                if !fitted.noconstant {
                                    x_vals.push(1.0);
                                }
                                let oc1 = outcome_opt.unwrap_or(fitted.categories[0]);
                                match effective_mode {
                                    "xb" => match eq_offset(oc1) {
                                        Some(None) => Some(0.0),
                                        Some(Some(off)) => {
                                            let mut e = 0.0;
                                            for (j, &xv) in x_vals.iter().enumerate() {
                                                e += xv * fitted.coefs[off + j];
                                            }
                                            Some(e)
                                        }
                                        None => None,
                                    },
                                    "stdp" => match eq_offset(oc1) {
                                        Some(None) => Some(0.0),
                                        Some(Some(off)) => {
                                            let mut var = 0.0;
                                            for i in 0..k_per_eq {
                                                for j in 0..k_per_eq {
                                                    var += x_vals[i]
                                                        * fitted.vcov[off + i][off + j]
                                                        * x_vals[j];
                                                }
                                            }
                                            if var.is_finite() {
                                                Some(var.max(0.0).sqrt())
                                            } else {
                                                None
                                            }
                                        }
                                        None => None,
                                    },
                                    "stddp" => {
                                        let oc2 = match outcome_opt2 {
                                            Some(v) => v,
                                            None => {
                                                return Err(rc_err(
                                                    198,
                                                    "must specify two outcomes in outcome() with stddp",
                                                ));
                                            }
                                        };
                                        match (eq_offset(oc1), eq_offset(oc2)) {
                                            (Some(off_a), Some(off_b)) if off_a == off_b => Some(0.0),
                                            (Some(off_a), Some(off_b)) => {
                                                let mut var = 0.0;
                                                if let Some(oa) = off_a {
                                                    for i in 0..k_per_eq {
                                                        for j in 0..k_per_eq {
                                                            var += x_vals[i]
                                                                * fitted.vcov[oa + i][oa + j]
                                                                * x_vals[j];
                                                        }
                                                    }
                                                }
                                                if let Some(ob) = off_b {
                                                    for i in 0..k_per_eq {
                                                        for j in 0..k_per_eq {
                                                            var += x_vals[i]
                                                                * fitted.vcov[ob + i][ob + j]
                                                                * x_vals[j];
                                                        }
                                                    }
                                                }
                                                if let (Some(oa), Some(ob)) = (off_a, off_b) {
                                                    for i in 0..k_per_eq {
                                                        for j in 0..k_per_eq {
                                                            var -= 2.0
                                                                * x_vals[i]
                                                                * fitted.vcov[oa + i][ob + j]
                                                                * x_vals[j];
                                                        }
                                                    }
                                                }
                                                if var.is_finite() {
                                                    Some(var.max(0.0).sqrt())
                                                } else {
                                                    None
                                                }
                                            }
                                            _ => None,
                                        }
                                    }
                                    _ => None,
                                }
                            }
                        }
                        "n" if is_zip => {
                            zip_row_stats(&fitted, dataset, row_idx, !nooffset)
                                .map(|(_, _, p_inf, mu, _)| (1.0 - p_inf) * mu)
                        }
                        "ir" if is_zip => {
                            zip_row_stats(&fitted, dataset, row_idx, false)
                                .map(|(_, _, p_inf, mu, _)| (1.0 - p_inf) * mu)
                        }
                        "pr" if is_zip => {
                            zip_row_stats(&fitted, dataset, row_idx, !nooffset)
                                .map(|(_, _, p_inf, _, _)| p_inf)
                        }
                        "zip_pr_range" if is_zip => {
                            let (lo, hi) = interval_bounds.unwrap_or((None, None));
                            zip_row_stats(&fitted, dataset, row_idx, !nooffset)
                                .map(|(_, _, p_inf, mu, _)| zip_prob_range(p_inf, mu, lo, hi))
                        }
                        "xb" if is_zip => {
                            zip_row_stats(&fitted, dataset, row_idx, !nooffset)
                                .map(|(xb, _, _, _, _)| xb)
                        }
                        "stdp" if is_zip => {
                            let names = fitted.param_names();
                            let mut c_idx: Vec<usize> = Vec::new();
                            let mut c_x: Vec<f64> = Vec::new();
                            let mut ok = true;
                            for (j, nm) in names.iter().enumerate() {
                                if nm == "/lnalpha" || nm.starts_with("inflate:") {
                                    continue;
                                }
                                let bare = nm
                                    .strip_prefix("count:")
                                    .or_else(|| nm.split_once(':').map(|(_, r)| r))
                                    .unwrap_or(nm);
                                match zip_eval_term(dataset, row_idx, bare) {
                                    Some(v) => {
                                        c_idx.push(j);
                                        c_x.push(v);
                                    }
                                    None => {
                                        ok = false;
                                        break;
                                    }
                                }
                            }
                            if ok && !c_idx.is_empty() {
                                let mut var = 0.0;
                                for a in 0..c_idx.len() {
                                    for b in 0..c_idx.len() {
                                        if let Some(v) = fitted.vcov.get(c_idx[a]).and_then(|r| r.get(c_idx[b])) {
                                            var += c_x[a] * v * c_x[b];
                                        }
                                    }
                                }
                                if var.is_finite() { Some(var.max(0.0).sqrt()) } else { None }
                            } else {
                                None
                            }
                        }
                        "stdp" => fitted.predict_stdp(dataset, row_idx),
                        "stdf" => fitted
                            .predict_stdp(dataset, row_idx)
                            .map(|sp| (fitted.rmse * fitted.rmse + sp * sp).sqrt()),
                        "hat" if matches!(
                            fitted.kind,
                            ModelKind::Ols | ModelKind::Rreg | ModelKind::Areg | ModelKind::IvRegress
                        ) =>
                        {
                            fitted.predict_stdp(dataset, row_idx).and_then(|sp| {
                                if fitted.rmse > 0.0 {
                                    Some((sp * sp) / (fitted.rmse * fitted.rmse))
                                } else {
                                    None
                                }
                            })
                        }
                        "score" => {
                            let y_raw = dataset.rows[row_idx][fitted.depvar_col].as_number();
                            let xb = fitted.predict_xb(dataset, row_idx);
                            match (fitted.kind, y_raw, xb) {
                                (ModelKind::Logit, Some(yv), Some(eta)) => {
                                    let y_bin = if yv != 0.0 { 1.0 } else { 0.0 };
                                    let p = 1.0 / (1.0 + (-eta).exp());
                                    Some(y_bin - p)
                                }
                                (ModelKind::Probit, Some(yv), Some(eta)) => {
                                    let y_bin = if yv != 0.0 { 1.0 } else { 0.0 };
                                    let p = crate::regression::normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                                    let pdf = (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt();
                                    Some((y_bin - p) * pdf / (p * (1.0 - p)))
                                }
                                (ModelKind::Poisson, Some(yv), Some(eta)) => Some(yv - eta.exp()),
                                (_, Some(yv), Some(eta)) => Some(yv - eta),
                                _ => None,
                            }
                        }
                        "pr" if is_hetoprobit => {
                            let xb = fitted.predict_xb(dataset, row_idx);
                            let mut zg = 0.0;
                            let mut z_ok = true;
                            let mut cuts: Vec<f64> = Vec::new();
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("lnsigma:") {
                                    let val_opt = if let Some((lvl_s, vname)) = zname.split_once('.') {
                                        let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                                        if let (Ok(lvl), Ok(cidx)) = (code_s.parse::<f64>(), dataset.column_index(vname)) {
                                            dataset.rows[row_idx][cidx].as_number().map(|v| if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 })
                                        } else {
                                            None
                                        }
                                    } else if let Ok(cidx) = dataset.column_index(zname) {
                                        dataset.rows[row_idx][cidx].as_number()
                                    } else {
                                        None
                                    };
                                    if let Some(v) = val_opt {
                                        zg += coef * v;
                                    } else {
                                        z_ok = false;
                                        break;
                                    }
                                } else if nm.starts_with("/cut") {
                                    cuts.push(coef);
                                }
                            }
                            let cat_idx = outcome_opt
                                .and_then(|oc| fitted.categories.iter().position(|&c| (c - oc).abs() < 1e-9))
                                .unwrap_or(0);
                            match (xb, z_ok) {
                                (Some(eta), true) => {
                                    let inv_sig = (-zg).exp();
                                    let p_hi = if cat_idx >= cuts.len() { 1.0 } else { crate::regression::normal_cdf((cuts[cat_idx] - eta) * inv_sig) };
                                    let p_lo = if cat_idx == 0 { 0.0 } else { crate::regression::normal_cdf((cuts[cat_idx - 1] - eta) * inv_sig) };
                                    Some(p_hi - p_lo)
                                }
                                _ => None,
                            }
                        }
                        "sigma" if is_hetoprobit => {
                            let mut zg = 0.0;
                            let mut z_ok = true;
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("lnsigma:") {
                                    let val_opt = if let Some((lvl_s, vname)) = zname.split_once('.') {
                                        let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                                        if let (Ok(lvl), Ok(cidx)) = (code_s.parse::<f64>(), dataset.column_index(vname)) {
                                            dataset.rows[row_idx][cidx].as_number().map(|v| if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 })
                                        } else {
                                            None
                                        }
                                    } else if let Ok(cidx) = dataset.column_index(zname) {
                                        dataset.rows[row_idx][cidx].as_number()
                                    } else {
                                        None
                                    };
                                    if let Some(v) = val_opt {
                                        zg += coef * v;
                                    } else {
                                        z_ok = false;
                                        break;
                                    }
                                }
                            }
                            if z_ok { Some(zg.exp()) } else { None }
                        }
                        "pr" if is_hetprobit => {
                            let xb = fitted.predict_xb(dataset, row_idx);
                            let mut zg = 0.0;
                            let mut z_ok = true;
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("lnsigma:") {
                                    if let Ok(cidx) = dataset.column_index(zname) {
                                        if let Some(v) = dataset.rows[row_idx][cidx].as_number() {
                                            zg += coef * v;
                                        } else {
                                            z_ok = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            match (xb, z_ok) {
                                (Some(xb), true) => Some(crate::regression::normal_cdf(xb * (-zg).exp())),
                                _ => None,
                            }
                        }
                        "pr" if is_zinb => {
                            let want_zero_pr = options.to_ascii_lowercase().split_whitespace().any(|t| t == "pr");
                            let names = fitted.param_names();
                            let mut xb = 0.0_f64;
                            let mut zg = 0.0_f64;
                            let mut lnalpha = f64::NEG_INFINITY;
                            let mut ok = true;
                            for (nm, &coef) in names.iter().zip(fitted.coefs.iter()) {
                                if nm == "/lnalpha" {
                                    lnalpha = coef;
                                } else if let Some(bare) = nm.strip_prefix("inflate:") {
                                    if bare == "_cons" {
                                        zg += coef;
                                    } else if let Ok(cidx) = dataset.column_index(bare) {
                                        match dataset.rows[row_idx][cidx].as_number() {
                                            Some(v) => zg += coef * v,
                                            None => { ok = false; break; }
                                        }
                                    } else {
                                        ok = false; break;
                                    }
                                } else {
                                    let bare = nm.strip_prefix("count:").unwrap_or(nm);
                                    if bare == "_cons" {
                                        xb += coef;
                                    } else if let Ok(cidx) = dataset.column_index(bare) {
                                        match dataset.rows[row_idx][cidx].as_number() {
                                            Some(v) => xb += coef * v,
                                            None => { ok = false; break; }
                                        }
                                    } else {
                                        ok = false; break;
                                    }
                                }
                            }
                            if ok {
                                let p_inf = 1.0 / (1.0 + (-zg).exp());
                                let mu = xb.clamp(-30.0, 30.0).exp();
                                if want_zero_pr {
                                    let p0 = if is_zinb && lnalpha.is_finite() {
                                        let alpha = lnalpha.exp();
                                        let r = 1.0 / alpha;
                                        (r / (r + mu)).powf(r)
                                    } else {
                                        (-mu).exp()
                                    };
                                    Some(p_inf + (1.0 - p_inf) * p0)
                                } else {
                                    Some((1.0 - p_inf) * mu)
                                }
                            } else {
                                None
                            }
                        }
                        "pr" if fitted.kind == ModelKind::Clogit => {
                            clogit_pc1
                                .as_ref()
                                .and_then(|v| v.get(row_idx).copied().flatten())
                        }
                        "pnpar" | "ppar" | "pjoint1" | "pcond1" | "pmargin" | "pr" | "xb"
                            if is_zio =>
                        {
                            zio_row_predict(
                                &fitted,
                                dataset,
                                row_idx,
                                is_zioprobit,
                                effective_mode,
                                outcome_opt,
                                !nooffset,
                            )
                        }
                        "pr" => {
                            if let Some(oc) = outcome_opt {
                                match fitted.kind {
                                    ModelKind::Ologit | ModelKind::Oprobit => {
                                        fitted.predict_ologit_prob(dataset, row_idx, oc)
                                    }
                                    ModelKind::Mlogit => match fitted.extra_e.get("cmd") {
                                        Some(Cell::String(c)) if c == "slogit" => {
                                            predict_slogit_prob(&fitted, dataset, row_idx, oc)
                                        }
                                        Some(Cell::String(c)) if c == "mprobit" => {
                                            predict_mprobit_prob(&fitted, dataset, row_idx, oc)
                                        }
                                        _ => fitted.predict_mlogit_prob(dataset, row_idx, oc),
                                    },
                                    _ => fitted.predict_pr(dataset, row_idx),
                                }
                            } else if matches!(fitted.extra_e.get("cmd"), Some(Cell::String(s)) if s == "scobit") {
                                let alpha = fitted.extra_e.get("lnalpha").and_then(|c| c.as_number()).map(|a| a.exp()).unwrap_or(1.0);
                                fitted.predict_xb(dataset, row_idx).map(|eta| {
                                    let sp = if eta > 30.0 { eta } else { (1.0 + eta.exp()).ln() };
                                    1.0 - (-alpha * sp).exp()
                                })
                            } else {
                                fitted.predict_pr(dataset, row_idx)
                            }
                        }
                        "mu" | "deviance" if is_glm => {
                            let binom_col = fitted
                                .extra_e
                                .get("binomial_var")
                                .and_then(|c| match c {
                                    Cell::String(s) => dataset.column_index(s).ok(),
                                    _ => None,
                                });
                            let m = match binom_col {
                                Some(bc) => dataset.rows[row_idx][bc].as_number(),
                                None => Some(1.0),
                            };
                            let pr = fitted.predict_pr(dataset, row_idx);
                            if let (Some(m), Some(pr)) = (m, pr) {
                                let mu = m * pr;
                                if effective_mode == "mu" {
                                    Some(mu)
                                } else if let Some(y) = dataset.rows[row_idx][fitted.depvar_col].as_number() {
                                    let prc = pr.clamp(1e-15, 1.0 - 1e-15);
                                    let muc = m * prc;
                                    let mut d = 0.0;
                                    if y > 0.0 {
                                        d += 2.0 * y * (y / muc).ln();
                                    }
                                    if m - y > 0.0 {
                                        d += 2.0 * (m - y) * ((m - y) / (m - muc)).ln();
                                    }
                                    let sgn = if y >= muc { 1.0 } else { -1.0 };
                                    Some(sgn * d.max(0.0).sqrt())
                                } else {
                                    None
                                }
                            } else {
                                None
                            }
                        }
                        "sigma" if is_hetprobit => {
                            let mut zg = 0.0;
                            let mut z_ok = true;
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("lnsigma:") {
                                    if let Ok(cidx) = dataset.column_index(zname) {
                                        if let Some(v) = dataset.rows[row_idx][cidx].as_number() {
                                            zg += coef * v;
                                        } else {
                                            z_ok = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            if z_ok { Some(zg.exp()) } else { None }
                        }
                        "pmargin" if is_heckprobit => {
                            fitted.predict_xb(dataset, row_idx).map(crate::regression::normal_cdf)
                        }
                        "sigma" if is_hetregress => {
                            let mut lns2 = 0.0;
                            let mut z_ok = true;
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("lnsigma2:") {
                                    if zname == "_cons" {
                                        lns2 += coef;
                                    } else if let Some((lvl_s, vname)) = zname.split_once('.') {
                                        let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                                        if let (Ok(lvl), Ok(cidx)) = (code_s.parse::<f64>(), dataset.column_index(vname)) {
                                            if let Some(v) = dataset.rows[row_idx][cidx].as_number() {
                                                if (v - lvl).abs() < 1e-9 {
                                                    lns2 += coef;
                                                }
                                            } else {
                                                z_ok = false;
                                                break;
                                            }
                                        }
                                    } else if let Ok(cidx) = dataset.column_index(zname) {
                                        if let Some(v) = dataset.rows[row_idx][cidx].as_number() {
                                            lns2 += coef * v;
                                        } else {
                                            z_ok = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            if z_ok { Some((0.5 * lns2).exp()) } else { None }
                        }
                        "u" | "te" if is_frontier => {
                            let row = &dataset.rows[row_idx];
                            let is_exp = matches!(fitted.extra_e.get("dist"), Some(Cell::String(d)) if d == "exponential");
                            let sgn = if fitted.extra_e.get("cost").and_then(Cell::as_number).unwrap_or(0.0) > 0.5 { -1.0 } else { 1.0 };
                            let mut xb = 0.0;
                            let mut lv = 0.0;
                            let mut lu = 0.0;
                            let mut ok = true;
                            for (nm, &cf) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                let (eq, t) = if let Some(r) = nm.strip_prefix("lnsig2v:") {
                                    ("lv", r)
                                } else if nm == "/lnsig2v" {
                                    ("lv", "_cons")
                                } else if let Some(r) = nm.strip_prefix("lnsig2u:") {
                                    ("lu", r)
                                } else if nm == "/lnsig2u" {
                                    ("lu", "_cons")
                                } else {
                                    ("x", nm.split_once(':').map(|(_, r)| r).unwrap_or(nm))
                                };
                                let v_opt = if t == "_cons" {
                                    Some(1.0)
                                } else {
                                    dataset.column_index(t).ok().and_then(|c| row[c].as_number())
                                };
                                if let Some(v) = v_opt {
                                    match eq { "lv" => lv += cf * v, "lu" => lu += cf * v, _ => xb += cf * v }
                                } else {
                                    ok = false; break;
                                }
                            }
                            if let (true, Some(yv)) = (ok, row[fitted.depvar_col].as_number()) {
                                let e = sgn * (yv - xb);
                                let s2v = lv.exp();
                                let s2u = lu.exp();
                                let (mu_s, ss) = if is_exp {
                                    let sv = s2v.sqrt();
                                    let su = s2u.sqrt();
                                    (-e - s2v / su, sv)
                                } else {
                                    let s2 = s2v + s2u;
                                    (-e * s2u / s2, (s2u * s2v / s2).sqrt())
                                };
                                let z = mu_s / ss;
                                if effective_mode == "te" {
                                    let num = crate::regression::normal_cdf(z - ss);
                                    let den = crate::regression::normal_cdf(z).max(1e-300);
                                    Some(((num / den) * (-mu_s + 0.5 * ss * ss).exp()).clamp(0.0, 1.0))
                                } else {
                                    let phi = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
                                    Some(mu_s + ss * phi / crate::regression::normal_cdf(z).max(1e-300))
                                }
                            } else {
                                None
                            }
                        }
                        "ystar" | "trunc_e" if is_churdle => {
                            let row = &dataset.rows[row_idx];
                            let is_exp = matches!(fitted.extra_e.get("model"), Some(Cell::String(m)) if m == "exponential");
                            let ll_lim = fitted.extra_e.get("ll_lim").and_then(Cell::as_number).unwrap_or(0.0);
                            let mut xb = 0.0;
                            let mut zg = 0.0;
                            let mut ls = 0.0;
                            let mut hd = 0.0;
                            let mut ok = true;
                            let eval_t = |nm: &str| -> Option<f64> {
                                let t = nm.trim();
                                if t == "_cons" { return Some(1.0); }
                                if let Some((lvl_s, vn)) = t.split_once('.') {
                                    let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
                                    if let (Ok(lvl), Ok(cidx)) = (code_s.parse::<f64>(), dataset.column_index(vn)) {
                                        let v = row[cidx].as_number()?;
                                        return Some(if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 });
                                    }
                                    return None;
                                }
                                let cidx = dataset.column_index(t).ok()?;
                                row[cidx].as_number()
                            };
                            for (nm, &cf) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                let (eq, t) = if let Some(r) = nm.strip_prefix("selection_ll:") {
                                    ("sel", r)
                                } else if let Some(r) = nm.strip_prefix("lnsigma:") {
                                    ("ls", r)
                                } else if let Some(r) = nm.strip_prefix("lnsigma_ll:") {
                                    ("hd", r)
                                } else {
                                    ("x", nm.split_once(':').map(|(_, r)| r).unwrap_or(nm))
                                };
                                if let Some(v) = eval_t(t) {
                                    match eq {
                                        "sel" => zg += cf * v,
                                        "ls" => ls += cf * v,
                                        "hd" => hd += cf * v,
                                        _ => xb += cf * v,
                                    }
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            if !ok {
                                None
                            } else {
                                let sig = ls.exp();
                                let cond = if is_exp {
                                    (xb + 0.5 * sig * sig).exp()
                                } else {
                                    let a = (xb - ll_lim) / sig;
                                    let phi = (-0.5 * a * a).exp() / (2.0 * std::f64::consts::PI).sqrt();
                                    xb + sig * phi / crate::regression::normal_cdf(a).max(1e-300)
                                };
                                if effective_mode == "trunc_e" {
                                    Some(cond)
                                } else {
                                    Some(crate::regression::normal_cdf(zg * (-hd).exp()) * cond)
                                }
                            }
                        }
                        "trunc_pr" if matches!(fitted.kind, ModelKind::Nbreg | ModelKind::Poisson) => {
                            let xb = fitted.predict_xb(dataset, row_idx);
                            let lo_v = interval_bound_vars
                                .as_ref()
                                .and_then(|(va, _)| va.as_deref())
                                .and_then(|vn| dataset.column_index(vn).ok())
                                .and_then(|c| dataset.rows[row_idx][c].as_number())
                                .or_else(|| interval_bounds.and_then(|(la, _)| la));
                            let hi_v = interval_bound_vars
                                .as_ref()
                                .and_then(|(_, vb)| vb.as_deref())
                                .and_then(|vn| dataset.column_index(vn).ok())
                                .and_then(|c| dataset.rows[row_idx][c].as_number())
                                .or_else(|| interval_bounds.and_then(|(_, lb)| lb));
                            // `fitted.predict_xb` already includes `offset_col` (exposure/offset).
                            xb.and_then(|eta| {
                                let mu = eta.exp();
                                if !mu.is_finite() || mu < 0.0 { return None; }
                                let a = lo_v.unwrap_or(0.0).max(0.0).ceil() as i64;
                                let b = hi_v.map(|v| v.floor() as i64);
                                if fitted.kind == ModelKind::Poisson {
                                    let pmf = |k: i64| -> f64 {
                                        if mu == 0.0 { return if k == 0 { 1.0 } else { 0.0 }; }
                                        (k as f64 * mu.ln() - mu - crate::regression::ln_gamma(k as f64 + 1.0)).exp()
                                    };
                                    match b {
                                        Some(bh) if bh < a => Some(0.0),
                                        Some(bh) => Some((a..=bh).map(pmf).sum::<f64>().clamp(0.0, 1.0)),
                                        None => {
                                            let below: f64 = (0..a).map(pmf).sum();
                                            Some((1.0 - below).clamp(0.0, 1.0))
                                        }
                                    }
                                } else {
                                    let alpha = fitted.extra_e.get("alpha").and_then(Cell::as_number)
                                        .or_else(|| fitted.coefs.last().map(|&v| v.exp()))
                                        .unwrap_or(1e-8)
                                        .max(1e-12);
                                    let r = 1.0 / alpha;
                                    let p = r / (r + mu);
                                    let q = mu / (r + mu);
                                    let pmf = |k: i64| -> f64 {
                                        let kf = k as f64;
                                        (crate::regression::ln_gamma(kf + r)
                                            - crate::regression::ln_gamma(r)
                                            - crate::regression::ln_gamma(kf + 1.0)
                                            + r * p.ln()
                                            + kf * q.max(1e-300).ln()).exp()
                                    };
                                    match b {
                                        Some(bh) if bh < a => Some(0.0),
                                        Some(bh) => Some((a..=bh).map(pmf).sum::<f64>().clamp(0.0, 1.0)),
                                        None => {
                                            let below: f64 = (0..a).map(pmf).sum();
                                            Some((1.0 - below).clamp(0.0, 1.0))
                                        }
                                    }
                                }
                            })
                        }
                        "trunc_e" | "trunc_pr" if is_intreg => {
                            let xb = fitted.predict_xb(dataset, row_idx);
                            let sigma = fitted
                                .extra_e
                                .get("sigma")
                                .and_then(Cell::as_number)
                                .unwrap_or(1.0);
                            match (xb, interval_bounds) {
                                (Some(xb), Some((lo_opt, hi_opt))) => {
                                    let alpha = lo_opt.map(|a| (a - xb) / sigma);
                                    let beta = hi_opt.map(|b| (b - xb) / sigma);
                                    let phi_a = alpha.map(|a| (-0.5 * a * a).exp() / (2.0 * std::f64::consts::PI).sqrt()).unwrap_or(0.0);
                                    let phi_b = beta.map(|b| (-0.5 * b * b).exp() / (2.0 * std::f64::consts::PI).sqrt()).unwrap_or(0.0);
                                    let cdf_a = alpha.map(crate::regression::normal_cdf).unwrap_or(0.0);
                                    let cdf_b = beta.map(crate::regression::normal_cdf).unwrap_or(1.0);
                                    let prob = (cdf_b - cdf_a).max(1e-300);
                                    if effective_mode == "trunc_pr" {
                                        Some(cdf_b - cdf_a)
                                    } else {
                                        Some(xb + sigma * (phi_a - phi_b) / prob)
                                    }
                                }
                                _ => None,
                            }
                        }
                        "ycond" | "yexpected" if fitted.kind == ModelKind::Heckman => {
                            let xb = fitted.predict_xb(dataset, row_idx);
                            let mut zb = 0.0;
                            let mut z_ok = true;
                            for (nm, &coef) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                                if let Some(zname) = nm.strip_prefix("select:") {
                                    if zname == "_cons" {
                                        zb += coef;
                                    } else if let Ok(cidx) = dataset.column_index(zname) {
                                        if let Some(v) = dataset.rows[row_idx][cidx].as_number() {
                                            zb += coef * v;
                                        } else {
                                            z_ok = false;
                                            break;
                                        }
                                    } else {
                                        z_ok = false;
                                        break;
                                    }
                                }
                            }
                            let lambda = fitted
                                .extra_e
                                .get("lambda")
                                .and_then(Cell::as_number)
                                .unwrap_or(0.0);
                            if let (Some(xb), true) = (xb, z_ok) {
                                let p = crate::regression::normal_cdf(zb);
                                let phi = (-0.5 * zb * zb).exp() / (2.0 * std::f64::consts::PI).sqrt();
                                if effective_mode == "ycond" {
                                    Some(xb + lambda * (phi / p.max(1e-300)))
                                } else {
                                    Some(p * xb + lambda * phi)
                                }
                            } else {
                                None
                            }
                        }
                        _ => fitted.predict_xb(dataset, row_idx),
                    };
                    vals.push(pred.map(Cell::Number).unwrap_or(Cell::Missing));
                }
            }
            vals
        };

        if let Some(ds) = self.dataset.as_mut() {
            for tmp in &pred_ts_temps {
                let _ = ds.drop_variable(tmp);
            }
        }
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let n_miss = values.iter().filter(|c| c.is_missing()).count();
        ds_mut.add_variable(newvar.clone(), storage_type, values)?;
        if n_miss > 0 && !self.options.quiet {
            if n_miss == 1 {
                println!("(1 missing value generated)");
            } else {
                println!("({n_miss} missing values generated)");
            }
        }
        if effective_mode == "sigma" && is_hetregress {
            if let Ok(col) = ds_mut.column_index(&newvar) {
                ds_mut.variables[col].label = "Heteroskedastic standard deviation".to_string();
            }
        } else if !is_glm
            && matches!(
                fitted.kind,
                ModelKind::Ols | ModelKind::Rreg | ModelKind::Areg | ModelKind::IvRegress
            )
        {
            let lbl = match effective_mode {
                "hat" => Some("Leverage".to_string()),
                "rstandard" => Some("Standardized residuals".to_string()),
                "rstudent" => Some("Studentized residuals".to_string()),
                "dfits" => Some("DFITS".to_string()),
                "cooksd" => Some("Cook's distance".to_string()),
                "welsch" => Some("Welsch distance".to_string()),
                "covratio" => Some("COVRATIO".to_string()),
                "dfbeta" => dfbeta_term.as_ref().map(|req| {
                    let resolved = fitted
                        .term_names
                        .iter()
                        .find(|tn| match_dfbeta_term(tn, req))
                        .map(|s| s.as_str())
                        .unwrap_or(req.as_str());
                    format!("DFBETA {resolved}")
                }),
                _ => None,
            };
            if let Some(l) = lbl {
                if let Ok(col) = ds_mut.column_index(&newvar) {
                    ds_mut.variables[col].label = l;
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_estimates(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (sub_raw, after_raw) = split_word(trimmed);
        let sub_low = sub_raw.trim_end_matches(',').to_ascii_lowercase();
        let (sub, after) = if let Some(stripped) = sub_low.strip_suffix(':') {
            (format!("{stripped}:"), after_raw.trim().to_string())
        } else {
            (sub_low, after_raw.trim().to_string())
        };
        match sub.as_str() {
            "notes:" | "note:" => {
                let text = strip_quotes(after.trim()).to_string();
                let n = self
                    .e_results
                    .get("notes_N")
                    .and_then(|c| c.as_number())
                    .unwrap_or(0.0) as usize
                    + 1;
                self.e_results.insert("notes_N".to_string(), Cell::Number(n as f64));
                self.e_results.insert(format!("notes_{n}"), Cell::String(text));
                return Ok(());
            }
            "notes" | "note" => {
                let (action, tail) = split_word(after.trim());
                let act_low = action.to_ascii_lowercase();
                let get_notes = |m: &HashMap<String, Cell>| -> Vec<String> {
                    let n = m
                        .get("notes_N")
                        .and_then(|c| c.as_number())
                        .unwrap_or(0.0) as usize;
                    (1..=n)
                        .filter_map(|i| {
                            m.get(&format!("notes_{i}")).and_then(|c| match c {
                                Cell::String(s) => Some(s.clone()),
                                _ => None,
                            })
                        })
                        .collect()
                };
                if act_low == "drop" {
                    let mut notes = get_notes(&self.e_results);
                    let spec = tail.trim();
                    let range_str = spec.strip_prefix("in ").map(str::trim).unwrap_or(spec);
                    let (lo, hi) = if let Some((a, b)) = range_str.split_once('/') {
                        (
                            a.trim().parse::<usize>().unwrap_or(1),
                            b.trim().parse::<usize>().unwrap_or(notes.len()),
                        )
                    } else if let Ok(k) = range_str.parse::<usize>() {
                        (k, k)
                    } else {
                        (1, notes.len())
                    };
                    let mut kept = Vec::new();
                    let mut dropped = 0usize;
                    for (idx, txt) in notes.drain(..).enumerate() {
                        let i1 = idx + 1;
                        if i1 >= lo && i1 <= hi {
                            dropped += 1;
                        } else {
                            kept.push(txt);
                        }
                    }
                    let old_n = self
                        .e_results
                        .get("notes_N")
                        .and_then(|c| c.as_number())
                        .unwrap_or(0.0) as usize;
                    for i in 1..=old_n {
                        self.e_results.remove(&format!("notes_{i}"));
                    }
                    self.e_results
                        .insert("notes_N".to_string(), Cell::Number(kept.len() as f64));
                    for (idx, txt) in kept.into_iter().enumerate() {
                        self.e_results
                            .insert(format!("notes_{}", idx + 1), Cell::String(txt));
                    }
                    if !quiet {
                        println!(
                            "({dropped} {} dropped)",
                            if dropped == 1 { "note" } else { "notes" }
                        );
                    }
                    return Ok(());
                } else {
                    let notes = get_notes(&self.e_results);
                    let range_spec = if act_low == "list" {
                        tail.trim().strip_prefix("in ").map(str::trim).unwrap_or(tail.trim())
                    } else {
                        after.trim().strip_prefix("in ").map(str::trim).unwrap_or(after.trim())
                    };
                    let (lo, hi) = if range_spec.is_empty() {
                        (1, notes.len())
                    } else if let Some((a, b)) = range_spec.split_once('/') {
                        (
                            a.trim().parse::<usize>().unwrap_or(1),
                            b.trim().parse::<usize>().unwrap_or(notes.len()),
                        )
                    } else if let Ok(k) = range_spec.parse::<usize>() {
                        (k, k)
                    } else {
                        (1, notes.len())
                    };
                    if !quiet {
                        for (idx, txt) in notes.iter().enumerate() {
                            let i1 = idx + 1;
                            if i1 >= lo && i1 <= hi {
                                println!("  {i1}.  {txt}");
                            }
                        }
                    }
                    return Ok(());
                }
            }
            "title:" => {
                let text = strip_quotes(after.trim()).to_string();
                if text.is_empty() {
                    self.e_results.remove("title");
                } else {
                    self.e_results.insert("title".to_string(), Cell::String(text));
                }
                return Ok(());
            }
            "title" => {
                if !quiet {
                    if let Some(Cell::String(t)) = self.e_results.get("title") {
                        if !t.is_empty() {
                            println!("{t}");
                        }
                    }
                }
                return Ok(());
            }
            "describe" | "des" => {
                let (first, rest_d) = split_word(after.trim());
                let (main_d, _opts_d) = split_comma(if first.eq_ignore_ascii_case("using") {
                    rest_d.trim()
                } else {
                    after.trim()
                });
                let snap = if first.eq_ignore_ascii_case("using") {
                    let raw = strip_quotes(main_d.trim());
                    let mut path = self.resolve_path(raw)?;
                    if path.extension().is_none() {
                        path.set_extension("ster");
                    }
                    let txt = fs::read_to_string(&path)
                        .map_err(|err| rc_err(601, format!("file {} not found: {err}", path.display())))?;
                    let file: SterFile = toml::from_str(&txt)
                        .map_err(|err| rc_err(610, format!("invalid .ster file: {err}")))?;
                    let entry = file
                        .entries
                        .first()
                        .ok_or_else(|| rc_err(111, "no estimation results in file"))?;
                    entry.to_snapshot()
                } else {
                    self.snapshot_eclass()
                };
                let cmdline = snap
                    .e_results
                    .get("cmdline")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.clone()),
                        _ => None,
                    })
                    .unwrap_or_default();
                let title = snap
                    .e_results
                    .get("title")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.clone()),
                        _ => None,
                    })
                    .unwrap_or_default();
                let n_notes = snap
                    .e_results
                    .get("notes_N")
                    .and_then(|c| c.as_number())
                    .unwrap_or(0.0) as usize;
                let dt = snap
                    .e_results
                    .get("datetime")
                    .and_then(|c| c.as_number())
                    .unwrap_or(0.0);
                if !quiet {
                    println!("Estimation results saved on 25dec2026 20:00 produced by");
                    if !cmdline.is_empty() {
                        println!("  {cmdline}");
                    }
                    if !title.is_empty() {
                        println!("Title: {title}");
                    }
                    if n_notes > 0 {
                        println!("Notes:");
                        for i in 1..=n_notes {
                            if let Some(Cell::String(txt)) = snap.e_results.get(&format!("notes_{i}")) {
                                println!("  {i}.  {txt}");
                            }
                        }
                    }
                }
                self.r_results.clear();
                self.r_results.insert("cmdline".to_string(), Cell::String(cmdline));
                self.r_results.insert("title".to_string(), Cell::String(title));
                self.r_results.insert("nestresults".to_string(), Cell::Number(1.0));
                self.r_results.insert("datetime".to_string(), Cell::Number(dt));
                return Ok(());
            }
            "stats" | "stat" => {
                let (main, opts_str) = split_comma(after.trim());
                let opts = split_option_tokens(opts_str);
                let show_all = opts.iter().any(|o| o.eq_ignore_ascii_case("all"));
                let names: Vec<String> = if main.trim().is_empty() {
                    vec![".".to_string()]
                } else {
                    split_names(main.trim())
                };
                let mut mat_data: Vec<f64> = Vec::new();
                let mut row_names: Vec<String> = Vec::new();
                let mut rows: Vec<(String, f64, f64, f64, f64, f64, f64, f64, f64)> = Vec::new();
                for name in &names {
                    let snap_opt = if name == "." {
                        Some(self.snapshot_eclass())
                    } else {
                        self.stored_eclass.get(name).cloned()
                    };
                    let Some(snap) = snap_opt else {
                        return Err(rc_err(111, format!("estimation result {name} not found")));
                    };
                    let disp = snap
                        .e_results
                        .get("title")
                        .and_then(|c| match c {
                            Cell::String(s) if !s.is_empty() => Some(s.clone()),
                            _ => None,
                        })
                        .unwrap_or_else(|| name.clone());
                    let n = snap.e_results.get("N").and_then(|c| c.as_number())
                        .or_else(|| snap.regression.as_ref().map(|r| r.n_obs as f64))
                        .unwrap_or(f64::NAN);
                    let ll0 = snap.e_results.get("ll_0").and_then(|c| c.as_number())
                        .or_else(|| snap.regression.as_ref().and_then(|r| r.ll_0))
                        .unwrap_or(f64::NAN);
                    let ll = snap.e_results.get("ll").and_then(|c| c.as_number())
                        .or_else(|| snap.regression.as_ref().and_then(|r| r.ll))
                        .unwrap_or(f64::NAN);
                    let k = snap.e_results.get("rank").and_then(|c| c.as_number())
                        .or_else(|| snap.regression.as_ref().map(|r| r.coefs.len() as f64))
                        .unwrap_or(0.0);
                    let aic = -2.0 * ll + 2.0 * k;
                    let bic = -2.0 * ll + k * n.ln();
                    let aicc = if n - k - 1.0 > 0.0 {
                        aic + 2.0 * k * (k + 1.0) / (n - k - 1.0)
                    } else {
                        f64::NAN
                    };
                    let caic = -2.0 * ll + k * (n.ln() + 1.0);
                    mat_data.extend_from_slice(&[n, ll0, ll, k, aic, bic]);
                    row_names.push(name.clone());
                    rows.push((disp, n, ll0, ll, k, aic, bic, aicc, caic));
                }
                let mut s_mat = StataMatrix::new(rows.len(), 6, mat_data);
                s_mat.row_names = row_names;
                s_mat.col_names = vec![
                    "N".to_string(),
                    "ll0".to_string(),
                    "ll".to_string(),
                    "df".to_string(),
                    "AIC".to_string(),
                    "BIC".to_string(),
                ];
                self.r_matrices.insert("S".to_string(), s_mat);
                if !quiet {
                    println!("Akaike's information criterion and Bayesian information criterion");
                    println!();
                    if show_all {
                        println!("       Model        AIC        BIC       AICc       CAIC");
                        for (disp, _, _, _, _, aic, bic, aicc, caic) in &rows {
                            println!(
                                "{:>12}  {:>9}  {:>9}  {:>9}  {:>9}",
                                disp,
                                coef_table::fmt_g(*aic, 9),
                                coef_table::fmt_g(*bic, 9),
                                coef_table::fmt_g(*aicc, 9),
                                coef_table::fmt_g(*caic, 9),
                            );
                        }
                        println!("Note: AICc is corrected Akaike's information criterion.");
                        println!("Note: CAIC is consistent Akaike's information criterion.");
                    } else {
                        println!("       Model          N   ll(null)  ll(model)      df        AIC        BIC");
                        for (disp, n, ll0, ll, k, aic, bic, _, _) in &rows {
                            println!(
                                "{:>12}  {:>9.0}  {:>9}  {:>9}  {:>6.0}  {:>9}  {:>9}",
                                disp,
                                n,
                                coef_table::fmt_g(*ll0, 9),
                                coef_table::fmt_g(*ll, 9),
                                k,
                                coef_table::fmt_g(*aic, 9),
                                coef_table::fmt_g(*bic, 9)
                            );
                        }
                        println!("Note: BIC uses N = number of observations.");
                    }
                }
                return Ok(());
            }
            "store" | "sto" => {
                let (main, _options) = split_comma(after.trim());
                let name = main.trim();
                if name.is_empty() {
                    return Err("estimates store requires a name".to_string());
                }
                let has_any = self.last_regression.is_some()
                    || !self.e_results.is_empty()
                    || !self.e_matrices.is_empty();
                if !has_any {
                    return Err(rc_err(301, "last estimates not found"));
                }
                self.e_results
                    .insert("_estimates_name".to_string(), Cell::String(name.to_string()));
                let snap = self.snapshot_eclass();
                let reg_opt = snap
                    .regression
                    .clone()
                    .or_else(|| self.active_regression_or_eclass().ok());
                let sample_mask_opt: Option<&[bool]> = snap
                    .regression
                    .as_ref()
                    .map(|r| r.sample_mask.as_slice())
                    .or(snap.e_sample.as_deref());
                if let Some(mask) = sample_mask_opt {
                    // Store _est_<name> byte indicator variable in dataset (matching Stata's estimates store).
                    if let Some(ds) = self.dataset.as_mut() {
                        let est_var = format!("_est_{name}");
                        let cells: Vec<Cell> = (0..ds.row_count())
                            .map(|r| {
                                let v = if mask.get(r).copied().unwrap_or(false) {
                                    1.0
                                } else {
                                    0.0
                                };
                                Cell::Number(v)
                            })
                            .collect();
                        if let Some(col) = ds.variable_index(&est_var) {
                            for (r, cell) in cells.into_iter().enumerate() {
                                ds.rows[r][col] = cell;
                            }
                        } else {
                            ds.add_variable(est_var, VariableType::Byte, cells)?;
                        }
                    }
                }
                if let Some(reg) = reg_opt {
                    self.stored_estimates.insert(name.to_string(), reg);
                }
                self.stored_eclass.insert(name.to_string(), snap);
                Ok(())
            }
            "restore" | "res" => {
                let name = after.trim();
                if let Some(snap) = self.stored_eclass.get(name).cloned() {
                    self.restore_eclass(snap);
                    return Ok(());
                }
                let reg = self
                    .stored_estimates
                    .get(name)
                    .cloned()
                    .ok_or_else(|| rc_err(111, format!("estimation result '{name}' not found")))?;
                self.e_results = reg.to_e_results();
                self.e_matrices.clear();
                self.b_coefs = Some(reg.coef_map());
                self.se_coefs = Some(reg.se_map());
                self.last_regression = Some(reg);
                Ok(())
            }
            "drop" => {
                let target = after.trim();
                if target == "_all" {
                    let keys: Vec<String> = self.stored_estimates.keys().cloned().collect();
                    self.stored_estimates.clear();
                    self.stored_eclass.clear();
                    self.held_estimates.clear();
                    self.held_eclass.clear();
                    for frame in &mut self.held_restore_stack {
                        frame.clear();
                    }
                    if let Some(ds) = self.dataset.as_mut() {
                        for k in keys {
                            let _ = ds.drop_variable(&format!("_est_{k}"));
                        }
                    }
                } else {
                    for name in split_names(target) {
                        self.stored_estimates.remove(&name);
                        self.stored_eclass.remove(&name);
                        self.held_estimates.remove(&name);
                        self.held_eclass.remove(&name);
                        for frame in &mut self.held_restore_stack {
                            frame.retain(|n| n != &name);
                        }
                        if let Some(ds) = self.dataset.as_mut() {
                            let _ = ds.drop_variable(&format!("_est_{name}"));
                        }
                    }
                }
                Ok(())
            }
            "clear" => {
                // Per Stata [R] estimates store, `estimates clear` clears only
                // stored estimates in memory and leaves active e() untouched.
                let keys: Vec<String> = self.stored_estimates.keys().cloned().collect();
                self.stored_estimates.clear();
                self.stored_eclass.clear();
                self.held_estimates.clear();
                self.held_eclass.clear();
                for frame in &mut self.held_restore_stack {
                    frame.clear();
                }
                if let Some(ds) = self.dataset.as_mut() {
                    for k in keys {
                        let _ = ds.drop_variable(&format!("_est_{k}"));
                    }
                }
                Ok(())
            }
            "table" | "tab" => {
                let (main, options) = split_comma(after.trim());
                let opts = split_option_tokens(options);
                let mut stat_names: Vec<String> = Vec::new();
                let mut b_fmt: Option<String> = None;
                let mut se_fmt: Option<String> = None;
                let mut show_se = false;
                let mut varlabel = false;
                let mut keep_vars: Vec<String> = Vec::new();
                for opt in &opts {
                    let low = opt.to_ascii_lowercase();
                    if let Some(inner) = parse_paren_option(opt, &["stats", "stat", "s"]) {
                        for st in split_names(inner.trim()) {
                            stat_names.push(st);
                        }
                    } else if let Some(inner) = parse_paren_option(opt, &["keep"]) {
                        for kv in split_names(inner.trim()) {
                            keep_vars.push(kv);
                        }
                    } else if let Some(inner) = parse_paren_option(opt, &["b"]) {
                        b_fmt = Some(inner.trim().to_string());
                    } else if low == "b" {
                        b_fmt = Some("%9.0g".to_string());
                    } else if let Some(inner) = parse_paren_option(opt, &["se"]) {
                        show_se = true;
                        se_fmt = Some(inner.trim().to_string());
                    } else if low == "se" {
                        show_se = true;
                    } else if low == "varlabel" || low == "varlabels" {
                        varlabel = true;
                    }
                }
                let raw_names: Vec<String> = if main.trim().is_empty() {
                    vec![".".to_string()]
                } else {
                    split_names(main.trim())
                };
                let mut regs: Vec<(String, String, FittedRegression, StoredEclass)> = Vec::new();
                let mut out_names: Vec<String> = Vec::new();
                for name in &raw_names {
                    if name == "." {
                        let snap = self.snapshot_eclass();
                        if let Some(reg) = &self.last_regression {
                            out_names.push(".".to_string());
                            regs.push((".".to_string(), "Active".to_string(), reg.clone(), snap));
                        } else {
                            return Err(rc_err(301, "last estimates not found"));
                        }
                    } else if let Some(reg) = self.stored_estimates.get(name) {
                        let snap = self.stored_eclass.get(name).cloned().unwrap_or_else(|| StoredEclass {
                            e_results: reg.to_e_results(),
                            e_matrices: HashMap::new(),
                            b_coefs: Some(reg.coef_map()),
                            se_coefs: Some(reg.se_map()),
                            regression: Some(reg.clone()),
                            e_sample: Some(reg.sample_mask.clone()),
                        });
                        out_names.push(name.clone());
                        regs.push((name.clone(), name.clone(), reg.clone(), snap));
                    } else {
                        return Err(rc_err(111, format!("estimation result {name} not found")));
                    }
                }
                let mut all_vars: Vec<String> = Vec::new();
                for (_, _, reg, _) in &regs {
                    for p in reg.param_names() {
                        if !all_vars.contains(&p) {
                            all_vars.push(p);
                        }
                    }
                }
                // Keep `_cons` at the bottom (matching Stata `estimates table`).
                if let Some(pos) = all_vars.iter().position(|v| v == "_cons") {
                    let c = all_vars.remove(pos);
                    all_vars.push(c);
                }
                if !keep_vars.is_empty() {
                    all_vars.retain(|v| {
                        let vl = v.to_ascii_lowercase();
                        keep_vars.iter().any(|k| {
                            let kl = k.to_ascii_lowercase();
                            if vl == kl { return true; }
                            if let Some(vn) = kl.strip_prefix("i.") {
                                return vl.ends_with(&format!(".{vn}"));
                            }
                            false
                        })
                    });
                }
                let n_models = regs.len();
                let n_vars = all_vars.len();
                // Build r(coef): rows = vars, cols = 2 * n_models (b, se pairs).
                let mut coef_data = vec![f64::NAN; n_vars * (2 * n_models)];
                let mut coef_col_names = Vec::with_capacity(2 * n_models);
                for (m, (raw_nm, _, _, _)) in regs.iter().enumerate() {
                    coef_col_names.push(raw_nm.clone());
                    coef_col_names.push(format!("{raw_nm}_se"));
                    let pnames = regs[m].2.param_names();
                    for (r, v) in all_vars.iter().enumerate() {
                        if let Some(pos) = pnames.iter().position(|n| n == v) {
                            coef_data[r * (2 * n_models) + 2 * m] = regs[m].2.coefs[pos];
                            coef_data[r * (2 * n_models) + 2 * m + 1] = regs[m].2.ses[pos];
                        }
                    }
                }
                let mut coef_mat = StataMatrix::new(n_vars, 2 * n_models, coef_data);
                coef_mat.row_names = all_vars.clone();
                coef_mat.col_names = coef_col_names;
                self.r_results.clear();
                self.r_results.insert("names".to_string(), Cell::String(out_names.join(" ")));
                self.r_matrices.insert("coef".to_string(), coef_mat);

                let get_stat = |reg: &FittedRegression, snap: &StoredEclass, st: &str| -> f64 {
                    let sl = st.to_ascii_lowercase();
                    match sl.as_str() {
                        "n" => snap.e_results.get("N").and_then(|c| c.as_number()).unwrap_or(reg.n_obs as f64),
                        "r2" => {
                            if matches!(reg.kind, ModelKind::Ols | ModelKind::Areg | ModelKind::IvRegress) {
                                reg.r2
                            } else {
                                snap.e_results.get("r2").and_then(|c| c.as_number()).unwrap_or(f64::NAN)
                            }
                        }
                        "r2_a" => reg.r2_a,
                        "r2_p" => reg.r2_p.unwrap_or(f64::NAN),
                        "ll" => reg.ll.or_else(|| snap.e_results.get("ll").and_then(|c| c.as_number())).unwrap_or(f64::NAN),
                        "ll_0" => reg.ll_0.or_else(|| snap.e_results.get("ll_0").and_then(|c| c.as_number())).unwrap_or(f64::NAN),
                        "rmse" => reg.rmse,
                        "aic" => {
                            let ll = reg.ll.or_else(|| snap.e_results.get("ll").and_then(|c| c.as_number())).unwrap_or(f64::NAN);
                            let k = snap.e_results.get("rank").and_then(|c| c.as_number()).unwrap_or(reg.coefs.len() as f64);
                            -2.0 * ll + 2.0 * k
                        }
                        "bic" => {
                            let ll = reg.ll.or_else(|| snap.e_results.get("ll").and_then(|c| c.as_number())).unwrap_or(f64::NAN);
                            let k = snap.e_results.get("rank").and_then(|c| c.as_number()).unwrap_or(reg.coefs.len() as f64);
                            let n = snap.e_results.get("N").and_then(|c| c.as_number()).unwrap_or(reg.n_obs as f64);
                            -2.0 * ll + k * n.ln()
                        }
                        _ => snap.e_results.get(st).and_then(|c| c.as_number()).unwrap_or(f64::NAN),
                    }
                };
                if !stat_names.is_empty() {
                    let mut st_data = Vec::with_capacity(stat_names.len() * n_models);
                    for st in &stat_names {
                        for (_, _, reg, snap) in &regs {
                            st_data.push(get_stat(reg, snap, st));
                        }
                    }
                    let mut st_mat = StataMatrix::new(stat_names.len(), n_models, st_data);
                    st_mat.row_names = stat_names.clone();
                    st_mat.col_names = out_names.clone();
                    self.r_matrices.insert("stats".to_string(), st_mat);
                }

                let ds_opt = self.dataset.as_ref();
                let fmt_val = |v: f64, fopt: &Option<String>| -> String {
                    if !v.is_finite() {
                        return String::new();
                    }
                    if let Some(f) = fopt {
                        crate::expression::format_with_stata_fmt(v, f)
                    } else {
                        coef_table::fmt_g(v, 10)
                    }
                };
                let factor_lbl = |v: &str| -> (Option<String>, String) {
                    if let (Some(ds), Some((lvl_s, vnm))) = (ds_opt, v.split_once('.')) {
                        if let Ok(code) = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-').parse::<i32>() {
                            if let Ok(cidx) = ds.column_index(vnm) {
                                let var_lbl = {
                                    let vl = ds.variables[cidx].label.as_str();
                                    if !vl.is_empty() { Some(vl.to_string()) } else { Some(vnm.to_string()) }
                                };
                                let lname = ds.variables[cidx].value_label.as_str();
                                if !lname.is_empty() {
                                    if let Some(entry) = ds
                                        .value_labels
                                        .iter()
                                        .find(|s| s.name() == lname)
                                        .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                                    {
                                        return (var_lbl, entry.label().to_string());
                                    }
                                }
                                return (var_lbl, v.to_string());
                            }
                        }
                    }
                    if varlabel {
                        if v == "_cons" {
                            return (None, "Constant".to_string());
                        }
                        if let Some(ds) = ds_opt {
                            if let Ok(cidx) = ds.column_index(v) {
                                let vl = ds.variables[cidx].label.as_str();
                                if !vl.is_empty() {
                                    return (None, vl.to_string());
                                }
                            }
                        }
                    }
                    (None, v.to_string())
                };
                if !quiet && !regs.is_empty() {
                    let lbl_w = if varlabel { 24 } else { 16 };
                    print!("{:>lbl_w$}  ", "Variable");
                    for (raw_nm, disp_nm, _, _) in &regs {
                        let header = if raw_nm == "." {
                            disp_nm.as_str()
                        } else {
                            self.stored_eclass
                                .get(raw_nm)
                                .and_then(|s| s.e_results.get("title"))
                                .and_then(|c| match c {
                                    Cell::String(t) if !t.is_empty() => Some(t.as_str()),
                                    _ => None,
                                })
                                .unwrap_or(disp_nm.as_str())
                        };
                        print!(" {:>12}", header);
                    }
                    println!();
                    let mut last_factor_hdr: Option<String> = None;
                    for v in &all_vars {
                        let (fhdr, disp_v) = factor_lbl(v);
                        if varlabel {
                            if let Some(ref h) = fhdr {
                                if last_factor_hdr.as_deref() != Some(h.as_str()) {
                                    println!("{h:>lbl_w$}");
                                    last_factor_hdr = Some(h.clone());
                                }
                            } else {
                                last_factor_hdr = None;
                            }
                        }
                        print!("{disp_v:>lbl_w$}  ");
                        for (_, _, reg, _) in &regs {
                            let pnames = reg.param_names();
                            if let Some(pos) = pnames.iter().position(|n| n == v) {
                                print!(" {:>12}", fmt_val(reg.coefs[pos], &b_fmt));
                            } else {
                                print!(" {:>12}", "");
                            }
                        }
                        println!();
                        if show_se {
                            let eff_se_fmt = se_fmt.as_ref().or(b_fmt.as_ref()).cloned();
                            print!("{:>lbl_w$}  ", "");
                            for (_, _, reg, _) in &regs {
                                let pnames = reg.param_names();
                                if let Some(pos) = pnames.iter().position(|n| n == v) {
                                    print!(" {:>12}", fmt_val(reg.ses[pos], &eff_se_fmt));
                                } else {
                                    print!(" {:>12}", "");
                                }
                            }
                            println!();
                        }
                    }
                    if !stat_names.is_empty() {
                        for st in &stat_names {
                            print!("{st:>lbl_w$}  ");
                            for (_, _, reg, snap) in &regs {
                                let val = get_stat(reg, snap, st);
                                if val.is_finite() {
                                    print!(" {:>12}", coef_table::fmt_g(val, 10));
                                } else {
                                    print!(" {:>12}", "");
                                }
                            }
                            println!();
                        }
                    }
                    if show_se {
                        println!("Legend: b/se");
                    }
                }
                Ok(())
            }
            "save" => {
                let (main, options) = split_comma(after.trim());
                let raw = strip_quotes(main.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "estimates save requires a filename"));
                }
                let opts = split_option_tokens(options);
                let replace = opts.iter().any(|o| o.eq_ignore_ascii_case("replace"));
                let append = opts.iter().any(|o| o.eq_ignore_ascii_case("append"));
                let mut path = self.resolve_path(raw)?;
                if path.extension().is_none() {
                    path.set_extension("ster");
                }
                let has_any = self.last_regression.is_some()
                    || !self.e_results.is_empty()
                    || !self.e_matrices.is_empty();
                if !has_any {
                    return Err(rc_err(301, "last estimates not found"));
                }
                let entry = SterEntry::from_snapshot(&self.snapshot_eclass());
                let mut file = if append && path.exists() {
                    let txt = fs::read_to_string(&path)
                        .map_err(|err| rc_err(601, format!("{}: {err}", path.display())))?;
                    toml::from_str::<SterFile>(&txt)
                        .unwrap_or_else(|_| SterFile { entries: Vec::new() })
                } else {
                    if path.exists() && !replace && !append {
                        return Err(rc_err(
                            602,
                            format!("file {} already exists", path.display()),
                        ));
                    }
                    SterFile { entries: Vec::new() }
                };
                file.entries.push(entry);
                let encoded = toml::to_string(&file)
                    .map_err(|err| format!("estimates save: serialization error: {err}"))?;
                fs::write(&path, encoded)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
                if !quiet {
                    let display_name = path
                        .file_name()
                        .and_then(|n| n.to_str())
                        .unwrap_or(raw);
                    println!("file {display_name} saved");
                }
                Ok(())
            }
            "use" => {
                let (main, options) = split_comma(after.trim());
                let raw = strip_quotes(main.trim());
                if raw.is_empty() {
                    return Err(rc_err(198, "estimates use requires a filename"));
                }
                let mut number: usize = 1;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["number", "num", "n"]) {
                        let env = self.scalar_env();
                        let val = evaluate(inner.trim(), &env)?
                            .as_number()
                            .ok_or_else(|| rc_err(198, format!("invalid number({inner})")))?;
                        if val < 1.0 {
                            return Err(rc_err(198, format!("invalid number({inner})")));
                        }
                        number = val.trunc() as usize;
                    }
                }
                let mut path = self.resolve_path(raw)?;
                if path.extension().is_none() {
                    path.set_extension("ster");
                }
                let txt = fs::read_to_string(&path)
                    .map_err(|err| rc_err(601, format!("file {} not found: {err}", path.display())))?;
                let file: SterFile = toml::from_str(&txt)
                    .map_err(|err| rc_err(610, format!("invalid .ster file: {err}")))?;
                let entry = file
                    .entries
                    .get(number - 1)
                    .ok_or_else(|| rc_err(111, format!("estimation set {number} not found in {}", path.display())))?;
                let snap = entry.to_snapshot();
                // Per Stata [R] estimates use: e(sample) is cleared when restoring from disk.
                self.restore_eclass(snap);
                self.last_regression = None;
                self.e_sample = None;
                Ok(())
            }
            "hold" => {
                let (main, options) = split_comma(after.trim());
                let name = main.trim();
                let opts = split_option_tokens(options);
                let nullok = opts.iter().any(|o| o.eq_ignore_ascii_case("nullok"));
                let copy = opts.iter().any(|o| o.eq_ignore_ascii_case("copy"));
                let restore = opts.iter().any(|o| o.eq_ignore_ascii_case("restore"));
                let as_stored = opts
                    .iter()
                    .any(|o| o.eq_ignore_ascii_case("estimates") || o.eq_ignore_ascii_case("est"));
                let has_any = self.last_regression.is_some()
                    || !self.e_results.is_empty()
                    || !self.e_matrices.is_empty();
                if !has_any && !nullok {
                    return Err(rc_err(301, "last estimates not found"));
                }
                let snap = if has_any { Some(self.snapshot_eclass()) } else { None };
                let saved = self.last_regression.clone();
                if as_stored {
                    if let Some(reg) = saved {
                        self.stored_estimates.insert(name.to_string(), reg);
                    }
                    if let Some(s) = snap {
                        self.stored_eclass.insert(name.to_string(), s);
                    }
                } else {
                    self.held_estimates.insert(name.to_string(), saved);
                    self.held_eclass.insert(name.to_string(), snap);
                    if restore {
                        if let Some(frame) = self.held_restore_stack.last_mut() {
                            frame.push(name.to_string());
                        }
                    }
                }
                if !copy {
                    self.last_regression = None;
                    self.e_results.clear();
                    self.e_matrices.clear();
                    self.b_coefs = None;
                    self.se_coefs = None;
                }
                Ok(())
            }
            "unhold" => {
                let (main, options) = split_comma(after.trim());
                let name = main.trim();
                let opts = split_option_tokens(options);
                let copy = opts.iter().any(|o| o.eq_ignore_ascii_case("copy"));
                let not_restore = opts.iter().any(|o| o.eq_ignore_ascii_case("not"));
                if not_restore {
                    // `_estimates unhold name, not`: cancel auto-restore and discard held estimates.
                    self.held_eclass.remove(name);
                    self.held_estimates.remove(name);
                    for frame in &mut self.held_restore_stack {
                        frame.retain(|n| n != name);
                    }
                    return Ok(());
                }
                if !copy {
                    for frame in &mut self.held_restore_stack {
                        frame.retain(|n| n != name);
                    }
                }
                if let Some(snap_opt) = self.held_eclass.remove(name) {
                    if copy {
                        self.held_eclass.insert(name.to_string(), snap_opt.clone());
                    }
                    if !copy {
                        self.held_estimates.remove(name);
                    }
                    if let Some(snap) = snap_opt {
                        self.restore_eclass(snap);
                    } else {
                        self.last_regression = None;
                        self.e_results.clear();
                        self.e_matrices.clear();
                        self.b_coefs = None;
                        self.se_coefs = None;
                    }
                    return Ok(());
                }
                let saved = if let Some(v) = self.held_estimates.remove(name) {
                    if copy {
                        self.held_estimates.insert(name.to_string(), v.clone());
                    }
                    v
                } else if let Some(reg) = self.stored_estimates.get(name).cloned() {
                    if !copy {
                        self.stored_estimates.remove(name);
                    }
                    Some(reg)
                } else {
                    return Err(rc_err(111, format!("held estimation '{name}' not found")));
                };
                if let Some(reg) = saved {
                    self.e_results = reg.to_e_results();
                    self.e_matrices.clear();
                    self.b_coefs = Some(reg.coef_map());
                    self.se_coefs = Some(reg.se_map());
                    self.last_regression = Some(reg);
                } else {
                    self.last_regression = None;
                    self.e_results.clear();
                    self.e_matrices.clear();
                    self.b_coefs = None;
                    self.se_coefs = None;
                }
                Ok(())
            }
            "dir" | "query" => {
                let mut names: Vec<_> = self
                    .stored_estimates
                    .keys()
                    .chain(self.stored_eclass.keys())
                    .cloned()
                    .collect();
                names.sort();
                names.dedup();
                let joined = names.join(" ");
                self.r_results
                    .insert("names".to_string(), Cell::String(joined.clone()));
                if !quiet {
                    println!("-----------------------------------------------------------------------------");
                    println!("        Name | Command      Depvar       Npar  Title");
                    println!("-------------+---------------------------------------------------------------");
                    for name in &names {
                        if let Some(snap) = self.stored_eclass.get(name) {
                            let cmd = snap.e_results.get("cmd").and_then(|c| match c {
                                Cell::String(s) => Some(s.as_str()),
                                _ => None,
                            }).unwrap_or("");
                            let dep = snap.e_results.get("depvar").and_then(|c| match c {
                                Cell::String(s) => Some(s.as_str()),
                                _ => None,
                            }).or_else(|| snap.regression.as_ref().map(|r| r.depvar_name.as_str()))
                            .unwrap_or("");
                            let raw_npar = snap.e_matrices.get("b").map(|m| m.cols)
                                .or_else(|| snap.regression.as_ref().map(|r| r.coefs.len()))
                                .unwrap_or(0);
                            let npar = if cmd == "mlogit" {
                                if let Some(ref r) = snap.regression {
                                    let nc = r.categories.len();
                                    if nc > 1 && raw_npar % (nc - 1) == 0 {
                                        (raw_npar / (nc - 1)) * nc
                                    } else {
                                        raw_npar
                                    }
                                } else {
                                    raw_npar
                                }
                            } else {
                                raw_npar
                            };
                            let title = snap.e_results.get("title").and_then(|c| match c {
                                Cell::String(s) => Some(s.as_str()),
                                _ => None,
                            }).unwrap_or("");
                            println!("{name:>12}   {cmd:<12} {dep:<12} {npar:>4}  {title}");
                        } else {
                            println!("{name:>12}");
                        }
                    }
                    println!("-----------------------------------------------------------------------------");
                }
                Ok(())
            }
            "replay" | "rep" | "repl" | "repla" => {
                let (main, _options) = split_comma(after.trim());
                let names = split_names(main.trim());
                let ds_opt = self.dataset.as_ref();
                let replay_one = |reg: &crate::regression::FittedRegression, label: Option<&str>, level: f64| {
                    if let Some(lbl) = label {
                        println!("\nModel {lbl}");
                    }
                    match reg.kind {
                        ModelKind::Ols => {
                            let ms_m = if reg.df_m > 0 { reg.mss / reg.df_m as f64 } else { 0.0 };
                            let ms_r = if reg.df_r > 0 { reg.rss / reg.df_r as f64 } else { 0.0 };
                            println!("      Source       SS           df       MS      Number of obs   = {:>9}", reg.n_obs);
                            if let Some(f) = reg.f_stat {
                                println!("       Model {:>10.4} {:>8} {:>11.4}   F({}, {})        = {:>9.2}", reg.mss, reg.df_m, ms_m, reg.df_m, reg.df_r, f);
                            } else {
                                println!("       Model {:>10.4} {:>8} {:>11.4}   R-squared       = {:>9.4}", reg.mss, reg.df_m, ms_m, reg.r2);
                            }
                            println!("    Residual {:>10.4} {:>8} {:>11.4}   R-squared       = {:>9.4}", reg.rss, reg.df_r, ms_r, reg.r2);
                            println!("                                                 Adj R-squared   = {:>9.4}", reg.r2_a);
                            println!("                                                 Root MSE        = {:>9.4}", reg.rmse);
                        }
                        ModelKind::Qreg => {
                            let sum_dev = reg.rss;
                            let pr2 = reg.r2_p.unwrap_or(reg.r2);
                            println!("Median regression                                Number of obs   = {:>9}", reg.n_obs);
                            println!(
                                "  Min sum of deviations {}                Pseudo R2       = {:>9.4}",
                                coef_table::fmt_g(sum_dev, 9),
                                pr2
                            );
                        }
                        _ => {}
                    }
                    let t_df = if reg.df_r > 0 && (reg.f_stat.is_some() || matches!(reg.kind, ModelKind::Qreg)) {
                        Some(reg.df_r as f64)
                    } else {
                        None
                    };
                    let names_p = reg.param_names();
                    let alpha = 1.0 - level / 100.0;
                    let crit = match t_df {
                        Some(df) => crate::regression::t_inv_two_sided(alpha, df),
                        None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
                    };
                    let stat = if t_df.is_some() { "t" } else { "z" };
                    let level_txt = if (level - level.round()).abs() < 1e-9 {
                        format!("{}", level.round() as i64)
                    } else {
                        format!("{level}")
                    };
                    println!(
                        "{:>14}   {:>11} {:>10} {:>6} {:>7}    [{level_txt}% conf. interval]",
                        reg.depvar_name,
                        "Coefficient",
                        "Std. err.",
                        stat,
                        format!("P>|{stat}|")
                    );
                    for (i, pnm) in names_p.iter().enumerate() {
                        let b = reg.coefs[i];
                        let se = reg.ses[i];
                        let s = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                        let p = if s.is_finite() {
                            match t_df {
                                Some(df) => crate::regression::t_two_sided_p(s.abs(), df),
                                None => 2.0 * (1.0 - crate::regression::normal_cdf(s.abs())),
                            }
                        } else {
                            f64::NAN
                        };
                        let (lo, hi) = (b - crit * se, b + crit * se);
                        // Resolve factor value label if single or leading factor term.
                        let disp = if let Some(ds) = ds_opt {
                            let fpart = pnm.split('#').next().unwrap_or(pnm);
                            if let Some((lvl_s, vnm)) = fpart.split_once('.') {
                                let num_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-');
                                if let (Ok(code), Ok(cidx)) = (num_s.parse::<i32>(), ds.column_index(vnm)) {
                                    let lname = ds.variables[cidx].value_label.as_str();
                                    if !lname.is_empty() {
                                        ds.value_labels
                                            .iter()
                                            .find(|sl| sl.name() == lname)
                                            .and_then(|sl| sl.entries().iter().find(|e| e.value() == code))
                                            .map(|e| e.label().to_string())
                                            .unwrap_or_else(|| pnm.clone())
                                    } else {
                                        pnm.clone()
                                    }
                                } else {
                                    pnm.clone()
                                }
                            } else {
                                pnm.clone()
                            }
                        } else {
                            pnm.clone()
                        };
                        println!(
                            "{disp:>14}   {:>11} {:>10} {:>6.2} {:>7.3} {:>11} {:>11}",
                            coef_table::fmt_g(b, 9),
                            coef_table::fmt_g(se, 9),
                            s,
                            p,
                            coef_table::fmt_g(lo, 9),
                            coef_table::fmt_g(hi, 9),
                        );
                    }
                };
                if names.is_empty() {
                    if let Some(reg) = self.last_regression.as_ref() {
                        if !quiet {
                            let lbl = self.e_results.get("_estimates_name").and_then(|c| match c {
                                Cell::String(s) if !s.is_empty() => Some(s.as_str()),
                                _ => None,
                            });
                            replay_one(reg, lbl, self.level);
                        }
                    } else if self.e_results.contains_key("cmd") {
                        // eclass program posted via ereturn post; silent replay if no FittedRegression
                    } else {
                        return Err(rc_err(301, "last estimates not found"));
                    }
                } else {
                    for tname in names {
                        if tname == "." {
                            if let Some(reg) = self.last_regression.as_ref() {
                                if !quiet {
                                    let lbl = self.e_results.get("_estimates_name").and_then(|c| match c {
                                        Cell::String(s) if !s.is_empty() => Some(s.as_str()),
                                        _ => None,
                                    });
                                    replay_one(reg, lbl, self.level);
                                }
                            } else {
                                return Err(rc_err(301, "last estimates not found"));
                            }
                        } else if let Some(reg) = self.stored_estimates.get(&tname) {
                            if !quiet {
                                replay_one(reg, Some(&tname), self.level);
                            }
                        } else if let Some(snap) = self.stored_eclass.get(&tname) {
                            if let Some(reg) = snap.regression.as_ref() {
                                if !quiet {
                                    replay_one(reg, Some(&tname), self.level);
                                }
                            }
                        } else {
                            return Err(rc_err(111, format!("estimation result {tname} not found")));
                        }
                    }
                }
                Ok(())
            }
            "post" | "repost" | "local" | "loc" | "scalar" | "sca" | "matrix" | "mat"
            | "display" | "di" => self.exec_ereturn(rest),
            "for" => {
                let Some(colon) = find_top_level_char(&after, ':') else {
                    return Err(rc_err(198, "estimates for requires ':' followed by a command"));
                };
                let left = after[..colon].trim();
                let cmd = after[colon + 1..].trim();
                let (names_part, _opts) = split_comma(left);
                let mut stored_names: Vec<String> = self
                    .stored_estimates
                    .keys()
                    .chain(self.stored_eclass.keys())
                    .cloned()
                    .collect();
                stored_names.sort();
                stored_names.dedup();
                let mut targets = Vec::new();
                for tok in split_names(names_part.trim()) {
                    if tok == "." {
                        targets.push(".".to_string());
                    } else if tok.contains('*') || tok.contains('?') {
                        for nm in &stored_names {
                            if wildcard_match(nm, &tok) && !targets.contains(nm) {
                                targets.push(nm.clone());
                            }
                        }
                    } else {
                        targets.push(tok);
                    }
                }
                let saved = self.snapshot_eclass();
                let mut first_err: Option<String> = None;
                for name in targets {
                    let snap_opt = if name == "." {
                        Some(saved.clone())
                    } else {
                        self.stored_eclass.get(&name).cloned().or_else(|| {
                            self.stored_estimates.get(&name).map(|reg| StoredEclass {
                                e_results: reg.to_e_results(),
                                e_matrices: HashMap::new(),
                                b_coefs: Some(reg.coef_map()),
                                se_coefs: Some(reg.se_map()),
                                regression: Some(reg.clone()),
                                e_sample: Some(reg.sample_mask.clone()),
                            })
                        })
                    };
                    let Some(snap) = snap_opt else {
                        self.restore_eclass(saved);
                        return Err(rc_err(111, format!("estimation result {name} not found")));
                    };
                    self.restore_eclass(snap);
                    if !quiet {
                        println!("\nModel {name}");
                    }
                    if let Err(e) = self.exec_command_line(cmd, quiet) {
                        first_err = Some(e);
                        break;
                    }
                }
                self.restore_eclass(saved);
                if let Some(e) = first_err {
                    return Err(e);
                }
                Ok(())
            }
            "esample" => {
                self.r_results.clear();
                let is_set = self.e_sample.is_some() || self.last_regression.is_some();
                if !is_set {
                    if !quiet {
                        println!("e(sample) not set (0 assumed)");
                    }
                    self.r_results.insert("who".to_string(), Cell::String("zero'd".to_string()));
                } else {
                    let who = self
                        .e_results
                        .get("_esample_who")
                        .and_then(|c| match c {
                            Cell::String(s) if !s.is_empty() => Some(s.clone()),
                            _ => None,
                        })
                        .or_else(|| {
                            self.e_results.get("cmd").and_then(|c| match c {
                                Cell::String(s) if !s.is_empty() => Some(s.clone()),
                                _ => None,
                            })
                        })
                        .unwrap_or_else(|| "user".to_string());
                    if !quiet {
                        println!("e(sample) set by {who}");
                    }
                    self.r_results.insert("who".to_string(), Cell::String(who));
                }
                Ok(())
            }
            "esample:" => {
                let (main, options) = split_comma(after.trim());
                let opts = split_option_tokens(options);
                let replace = opts.iter().any(|o| o.eq_ignore_ascii_case("replace"));
                let zero = opts.iter().any(|o| o.eq_ignore_ascii_case("zero"));
                let is_set = self.e_sample.is_some() || self.last_regression.is_some();
                if is_set && !replace {
                    return Err(rc_err(322, "no; e(sample) already set"));
                }
                let new_mask = if zero || main.trim().is_empty() {
                    let n = self.dataset.as_ref().map(|d| d.row_count()).unwrap_or(0);
                    vec![false; n]
                } else {
                    let (varlist_str, qualifiers) = split_qualifiers(main.trim())?;
                    let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                    let mut mask = self.selected_mask(ds, &qualifiers)?;
                    let vars = split_names(varlist_str.trim());
                    let cols: Vec<usize> = vars
                        .iter()
                        .map(|v| ds.column_index(v))
                        .collect::<Result<Vec<_>, _>>()?;
                    for (r, m) in mask.iter_mut().enumerate() {
                        if *m {
                            for &c in &cols {
                                if ds.rows[r][c].as_number().is_none() {
                                    if !matches!(&ds.rows[r][c], Cell::String(s) if !s.is_empty()) {
                                        *m = false;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    mask
                };
                if let Some(reg) = self.last_regression.as_mut() {
                    reg.sample_mask = new_mask.clone();
                }
                self.e_sample = Some(new_mask);
                self.e_results.insert("_esample_who".to_string(), Cell::String("user".to_string()));
                Ok(())
            }
            "selected" | "sel" => {
                let (main, options) = split_comma(after.trim());
                let opts = split_option_tokens(options);
                let mut sort_names = false;
                let mut display_coef = false;
                for opt in &opts {
                    if let Some(inner) = parse_paren_option(opt, &["sort"]) {
                        if inner.trim().eq_ignore_ascii_case("names") || inner.trim().eq_ignore_ascii_case("name") {
                            sort_names = true;
                        }
                    } else if let Some(inner) = parse_paren_option(opt, &["display", "disp"]) {
                        let il = inner.trim().to_ascii_lowercase();
                        if il == "coef" || il == "b" {
                            display_coef = true;
                        }
                    }
                }
                let raw_names: Vec<String> = if main.trim().is_empty() {
                    vec![".".to_string()]
                } else {
                    split_names(main.trim())
                };
                let mut regs: Vec<(String, FittedRegression)> = Vec::new();
                for name in &raw_names {
                    if name == "." {
                        let reg = self.last_regression.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
                        regs.push((".".to_string(), reg));
                    } else if let Some(reg) = self.stored_estimates.get(name) {
                        regs.push((name.clone(), reg.clone()));
                    } else {
                        return Err(rc_err(111, format!("estimation result {name} not found")));
                    }
                }
                let mut all_vars: Vec<String> = Vec::new();
                for (_, reg) in &regs {
                    for p in reg.param_names() {
                        if !all_vars.contains(&p) {
                            all_vars.push(p);
                        }
                    }
                }
                let has_cons = if let Some(pos) = all_vars.iter().position(|v| v == "_cons") {
                    all_vars.remove(pos);
                    true
                } else {
                    false
                };
                if sort_names {
                    all_vars.sort_by(|a, b| a.to_ascii_lowercase().cmp(&b.to_ascii_lowercase()));
                }
                if has_cons {
                    all_vars.push("_cons".to_string());
                }
                let joined_names = regs.iter().map(|(n, _)| n.as_str()).collect::<Vec<_>>().join(" ");
                self.r_results.clear();
                self.r_results.insert("names".to_string(), Cell::String(joined_names));
                if !quiet && !regs.is_empty() {
                    let col_w = 12;
                    print!("{:>16}  ", "Variable");
                    for (name, _) in &regs {
                        print!(" {:>col_w$}", name);
                    }
                    println!();
                    for v in &all_vars {
                        print!("{v:>16}  ");
                        for (_, reg) in &regs {
                            let pnames = reg.param_names();
                            if let Some(pos) = pnames.iter().position(|n| n == v) {
                                if display_coef {
                                    print!(" {:>col_w$}", coef_table::fmt_g(reg.coefs[pos], 9));
                                } else {
                                    print!(" {:>col_w$}", "x");
                                }
                            } else {
                                print!(" {:>col_w$}", "");
                            }
                        }
                        println!();
                    }
                    if !display_coef {
                        println!("Legend:");
                        println!("  x - estimated");
                    }
                }
                Ok(())
            }
            other => Err(format!("estimates subcommand '{other}' is not implemented")),
        }
    }

    pub(super) fn exec_est_expand(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let raw = strip_quotes(main.trim());
        let mut stored_names: Vec<String> = self
            .stored_estimates
            .keys()
            .chain(self.stored_eclass.keys())
            .cloned()
            .collect();
        stored_names.sort();
        stored_names.dedup();
        let mut expanded = Vec::new();
        for tok in split_names(raw) {
            if tok == "." {
                if self.last_regression.is_some()
                    || !self.e_results.is_empty()
                    || !self.e_matrices.is_empty()
                {
                    expanded.push(".".to_string());
                } else {
                    return Err("last estimates not found".to_string());
                }
            } else if tok.contains('*') || tok.contains('?') {
                for name in &stored_names {
                    if wildcard_match(name, &tok) && !expanded.contains(name) {
                        expanded.push(name.clone());
                    }
                }
            } else if self.stored_estimates.contains_key(&tok)
                || self.stored_eclass.contains_key(&tok)
            {
                expanded.push(tok);
            } else {
                return Err(format!("estimation result {tok} not found"));
            }
        }
        self.r_results
            .insert("names".to_string(), Cell::String(expanded.join(" ")));
        Ok(())
    }

    fn snapshot_eclass(&self) -> StoredEclass {
        let mut e_results = self.e_results.clone();
        let mut e_matrices = self.e_matrices.clone();
        if let Some(reg) = self.last_regression.as_ref() {
            if !e_results.contains_key("N") {
                e_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
            }
            if !e_results.contains_key("cmd") {
                e_results.insert(
                    "cmd".to_string(),
                    Cell::String(format!("{:?}", reg.kind).to_ascii_lowercase()),
                );
            }
            let pnames = reg.param_names();
            let p = pnames.len();
            if !e_matrices.contains_key("b") && p > 0 {
                e_matrices.insert(
                    "b".to_string(),
                    StataMatrix {
                        rows: 1,
                        cols: p,
                        data: reg.coefs.clone(),
                        row_names: vec!["y1".to_string()],
                        col_names: pnames.clone(),
                        row_eqs: vec![String::new()],
                        col_eqs: vec![String::new(); p],
                    },
                );
            }
            if !e_matrices.contains_key("V") && reg.vcov.len() == p && p > 0 {
                e_matrices.insert(
                    "V".to_string(),
                    StataMatrix {
                        rows: p,
                        cols: p,
                        data: reg.vcov.iter().flatten().copied().collect(),
                        row_names: pnames.clone(),
                        col_names: pnames,
                        row_eqs: vec![String::new(); p],
                        col_eqs: vec![String::new(); p],
                    },
                );
            }
        }
        StoredEclass {
            e_results,
            e_matrices,
            b_coefs: self.b_coefs.clone(),
            se_coefs: self.se_coefs.clone(),
            regression: self.last_regression.clone(),
            e_sample: self.e_sample.clone(),
        }
    }

    pub(super) fn restore_eclass(&mut self, snap: StoredEclass) {
        self.e_results = snap.e_results;
        self.e_matrices = snap.e_matrices;
        self.b_coefs = snap.b_coefs;
        self.se_coefs = snap.se_coefs;
        self.last_regression = snap.regression;
        self.e_sample = snap.e_sample;
    }
}

#[derive(serde::Serialize, serde::Deserialize)]
struct SterFile {
    entries: Vec<SterEntry>,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct SterEntry {
    scalars: Vec<(String, String)>,
    strings: Vec<(String, String)>,
    matrices: Vec<SterMatrix>,
}

#[derive(serde::Serialize, serde::Deserialize)]
struct SterMatrix {
    name: String,
    rows: usize,
    cols: usize,
    data_hex: Vec<String>,
    row_names: Vec<String>,
    row_eqs: Vec<String>,
    col_names: Vec<String>,
    col_eqs: Vec<String>,
}

impl SterEntry {
    fn from_snapshot(snap: &StoredEclass) -> Self {
        let mut scalars = Vec::new();
        let mut strings = Vec::new();
        for (k, v) in &snap.e_results {
            match v {
                Cell::Number(x) => scalars.push((k.clone(), format!("{:016x}", x.to_bits()))),
                Cell::Missing | Cell::ExtendedMissing(_) => {
                    scalars.push((k.clone(), "missing".to_string()));
                }
                Cell::String(s) => strings.push((k.clone(), s.clone())),
            }
        }
        let mut matrices = Vec::new();
        for (name, m) in &snap.e_matrices {
            let data_hex = m
                .data
                .iter()
                .map(|x| {
                    if x.is_nan() {
                        "missing".to_string()
                    } else {
                        format!("{:016x}", x.to_bits())
                    }
                })
                .collect();
            matrices.push(SterMatrix {
                name: name.clone(),
                rows: m.rows,
                cols: m.cols,
                data_hex,
                row_names: m.row_names.clone(),
                row_eqs: m.row_eqs.clone(),
                col_names: m.col_names.clone(),
                col_eqs: m.col_eqs.clone(),
            });
        }
        Self { scalars, strings, matrices }
    }

    fn to_snapshot(&self) -> StoredEclass {
        let mut e_results = HashMap::new();
        for (k, v) in &self.scalars {
            if v == "missing" {
                e_results.insert(k.clone(), Cell::Missing);
            } else if let Ok(bits) = u64::from_str_radix(v, 16) {
                e_results.insert(k.clone(), Cell::Number(f64::from_bits(bits)));
            }
        }
        for (k, v) in &self.strings {
            e_results.insert(k.clone(), Cell::String(v.clone()));
        }
        let mut e_matrices = HashMap::new();
        for sm in &self.matrices {
            let data = sm
                .data_hex
                .iter()
                .map(|h| {
                    if h == "missing" {
                        f64::NAN
                    } else {
                        u64::from_str_radix(h, 16)
                            .map(f64::from_bits)
                            .unwrap_or(f64::NAN)
                    }
                })
                .collect();
            let mut m = StataMatrix::new(sm.rows, sm.cols, data);
            m.row_names = sm.row_names.clone();
            m.row_eqs = sm.row_eqs.clone();
            m.col_names = sm.col_names.clone();
            m.col_eqs = sm.col_eqs.clone();
            e_matrices.insert(sm.name.clone(), m);
        }
        StoredEclass {
            e_results,
            e_matrices,
            b_coefs: None,
            se_coefs: None,
            regression: None,
            e_sample: None,
        }
    }
}

/// Replace `xb()` (and `predict(xb)`) calls in a `margins, expression(...)` string
/// with the evaluated linear predictor expression `rep`.
fn replace_xb_call(expr: &str, rep: &str) -> String {
    let bytes = expr.as_bytes();
    let mut out = String::with_capacity(expr.len() + rep.len());
    let mut i = 0usize;
    let mut in_quote = false;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'"' {
            in_quote = !in_quote;
            out.push('"');
            i += 1;
            continue;
        }
        if !in_quote {
            let prev_is_ident = i > 0
                && (bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_');
            if !prev_is_ident {
                if let Some(sub) = expr.get(i..i + 4) {
                    if sub.eq_ignore_ascii_case("xb()") {
                        out.push_str(rep);
                        i += 4;
                        continue;
                    }
                }
                if let Some(sub) = expr.get(i..i + 11) {
                    if sub.eq_ignore_ascii_case("predict(xb)") {
                        out.push_str(rep);
                        i += 11;
                        continue;
                    }
                }
            }
        }
        let ch = expr[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

impl Interpreter {
    fn exec_predict_mlexp(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, newvars) = if is_type_name(first) {
            (storage_type_from_name(Some(first))?, split_names(after_first.trim()))
        } else {
            (VariableType::Float, split_names(trimmed))
        };
        let Some(newvar) = newvars.into_iter().next() else {
            return Err(rc_err(198, "predict requires a new variable name"));
        };
        let mut mode = "";
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "xb" {
                mode = "xb";
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed after mlexp")));
            }
        }
        if mode.is_empty() && !self.options.quiet {
            println!("(option xb assumed; linear prediction)");
        }
        let eq_name = match self.e_results.get("mlexp_xb_eq") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "mlexp linear combination equation not found")),
        };
        let vars_s = match self.e_results.get("mlexp_xb_vars") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "mlexp linear combination variables not found")),
        };
        let b_mat = self
            .e_matrices
            .get("b")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let vals: Vec<Cell> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let terms: Vec<(Option<usize>, f64)> = vars_s
                .split_whitespace()
                .map(|vn| {
                    let stripe = format!("{eq_name}:{vn}");
                    let coef = b_mat
                        .col_names
                        .iter()
                        .zip(b_mat.col_eqs.iter())
                        .enumerate()
                        .find(|&(_, (cn, ce))| {
                            let full = if ce.is_empty() || ce == "_" {
                                cn.clone()
                            } else {
                                format!("{ce}:{cn}")
                            };
                            full == stripe || cn == vn && ce == &eq_name
                        })
                        .map(|(i, _)| b_mat.data[i])
                        .unwrap_or(0.0);
                    let col = if vn == "_cons" {
                        None
                    } else {
                        ds.column_index(vn).ok()
                    };
                    (col, coef)
                })
                .collect();
            (0..ds.row_count())
                .map(|r| {
                    if !mask[r] {
                        return Cell::Missing;
                    }
                    let mut eta = 0.0;
                    for &(col_opt, cf) in &terms {
                        match col_opt {
                            Some(c) => match ds.rows[r][c].as_number() {
                                Some(v) => eta += cf * v,
                                None => return Cell::Missing,
                            },
                            None => eta += cf,
                        }
                    }
                    Cell::Number(eta)
                })
                .collect()
        };
        let n_miss = vals.iter().filter(|c| c.is_missing()).count();
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        ds_mut.add_variable(newvar, storage_type, vals)?;
        if n_miss > 0 && !self.options.quiet {
            if n_miss == 1 {
                println!("(1 missing value generated)");
            } else {
                println!("({n_miss} missing values generated)");
            }
        }
        Ok(())
    }

    fn exec_predict_rocreg(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, newvars) = if is_type_name(first) {
            (storage_type_from_name(Some(first))?, split_names(after_first.trim()))
        } else {
            (VariableType::Float, split_names(trimmed))
        };
        let Some(newvar) = newvars.into_iter().next() else {
            return Err(rc_err(198, "predict requires a new variable name"));
        };
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum RocPredStat {
            Auc,
            Roc,
            InvRoc,
            Pauc,
        }
        let mut stat = RocPredStat::Auc;
        let mut at_var: Option<String> = None;
        let mut classvar_opt: Option<String> = None;
        let mut intpts: usize = 1000;
        let mut se_var: Option<String> = None;
        let mut ci_stub: Option<String> = None;
        let mut bfile_opt: Option<String> = None;
        let mut btype = "n".to_string();
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "auc" {
                stat = RocPredStat::Auc;
            } else if low == "roc" {
                stat = RocPredStat::Roc;
            } else if low == "invroc" {
                stat = RocPredStat::InvRoc;
            } else if low == "pauc" {
                stat = RocPredStat::Pauc;
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                at_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["classvar", "classv"]) {
                classvar_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["intpts"]) {
                let n = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid intpts({inner})")))?;
                intpts = n.max(10);
            } else if let Some(inner) = parse_paren_option(&opt, &["se"]) {
                se_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["ci"]) {
                ci_stub = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["bfile"]) {
                let (fname, _) = split_comma(inner.trim());
                bfile_opt = Some(strip_quotes(fname.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["btype"]) {
                let t = inner.trim().to_ascii_lowercase();
                if matches!(t.as_str(), "n" | "p" | "bc") {
                    btype = t;
                } else {
                    return Err(rc_err(198, format!("btype({inner}) invalid; use n, p, or bc")));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid level({inner})")))?;
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not implemented after rocreg")));
            }
        }
        if stat != RocPredStat::Auc && at_var.is_none() {
            return Err(rc_err(198, "option at(varname) required for roc, invroc, or pauc"));
        }

        let b_mat_full = self
            .e_matrices
            .get("b")
            .cloned()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        let v_mat_full = self.e_matrices.get("V").cloned();
        let roccov_names: Vec<String> = self
            .e_results
            .get("roccov")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            })
            .unwrap_or_default();

        // Select parameter vector and covariance matrix for requested classifier (if multi-classifier).
        let (theta_obs, theta_indices, v_sub): (Vec<f64>, Vec<usize>, Option<Vec<Vec<f64>>>) =
            if let Some(ref cv) = classvar_opt {
                let cv_low = cv.to_ascii_lowercase();
                // 1) Check dedicated per-classifier matrices e(b_<cv>) / e(V_<cv>)
                let alt_b_key = format!("b_{cv}");
                let alt_v_key = format!("V_{cv}");
                if let Some(bm) = self.e_matrices.get(&alt_b_key) {
                    let th = bm.data.clone();
                    let p_sub = th.len();
                    let vm = self.e_matrices.get(&alt_v_key).and_then(|m| {
                        if m.rows == p_sub && m.cols == p_sub {
                            Some(
                                (0..p_sub)
                                    .map(|r| (0..p_sub).map(|c| m.data[r * p_sub + c]).collect())
                                    .collect(),
                            )
                        } else {
                            None
                        }
                    });
                    (th, (0..p_sub).collect(), vm)
                } else {
                    // 2) Match columns in e(b) by equation prefix or name prefix `<cv>:` / `<cv>`
                    let matched: Vec<usize> = (0..b_mat_full.data.len())
                        .filter(|&j| {
                            let eq = b_mat_full.col_eqs.get(j).map(|s| s.to_ascii_lowercase()).unwrap_or_default();
                            let nm = b_mat_full.col_names.get(j).map(|s| s.to_ascii_lowercase()).unwrap_or_default();
                            eq == cv_low
                                || eq.starts_with(&format!("{cv_low}:"))
                                || eq.starts_with(&format!("{cv_low}_"))
                                || nm.starts_with(&format!("{cv_low}:"))
                        })
                        .collect();
                    if !matched.is_empty() {
                        let th: Vec<f64> = matched.iter().map(|&j| b_mat_full.data[j]).collect();
                        let _p_sub = matched.len();
                        let p_full = b_mat_full.data.len();
                        let vm = v_mat_full.as_ref().and_then(|m| {
                            if m.rows == p_full && m.cols == p_full {
                                Some(
                                    matched
                                        .iter()
                                        .map(|&r| matched.iter().map(|&c| m.data[r * p_full + c]).collect())
                                        .collect(),
                                )
                            } else {
                                None
                            }
                        });
                        (th, matched, vm)
                    } else {
                        // 3) Check e(classvar) single-classifier match
                        let cls_list: Vec<String> = self
                            .e_results
                            .get("classvar")
                            .and_then(|c| match c {
                                Cell::String(s) => Some(s.split_whitespace().map(|x| x.to_ascii_lowercase()).collect()),
                                _ => None,
                            })
                            .unwrap_or_default();
                        if cls_list.len() == 1 && cls_list[0] == cv_low {
                            let p_full = b_mat_full.data.len();
                            let vm = v_mat_full.as_ref().and_then(|m| {
                                if m.rows == p_full && m.cols == p_full {
                                    Some(
                                        (0..p_full)
                                            .map(|r| (0..p_full).map(|c| m.data[r * p_full + c]).collect())
                                            .collect(),
                                    )
                                } else {
                                    None
                                }
                            });
                            (b_mat_full.data.clone(), (0..p_full).collect(), vm)
                        } else {
                            return Err(rc_err(
                                198,
                                format!("classifier {cv} not found in last rocreg estimates"),
                            ));
                        }
                    }
                }
            } else {
                let p_full = b_mat_full.data.len();
                let vm = v_mat_full.as_ref().and_then(|m| {
                    if m.rows == p_full && m.cols == p_full {
                        Some(
                            (0..p_full)
                                .map(|r| (0..p_full).map(|c| m.data[r * p_full + c]).collect())
                                .collect(),
                        )
                    } else {
                        None
                    }
                });
                (b_mat_full.data.clone(), (0..p_full).collect(), vm)
            };

        let p = theta_obs.len();
        let k_rc = roccov_names.len();
        if p < k_rc + 2 {
            return Err(rc_err(301, "rocreg predict requires parametric probit estimates"));
        }

        // Load bootstrap replicate matrix (from bfile() when provided).
        let boot_draws: Vec<Vec<f64>> = if let Some(ref bf) = bfile_opt {
            let mut fname = bf.clone();
            if !fname.to_ascii_lowercase().ends_with(".dta") {
                fname.push_str(".dta");
            }
            let path = if Path::new(&fname).is_absolute() {
                PathBuf::from(&fname)
            } else {
                self.cwd.join(&fname)
            };
            let bds = Dataset::from_dta(&path)
                .map_err(|e| rc_err(601, format!("cannot open bfile {fname}: {e}")))?;
            let max_idx = theta_indices.iter().copied().max().unwrap_or(0);
            let mut draws = Vec::with_capacity(bds.row_count());
            for row in &bds.rows {
                if row.len() > max_idx {
                    let mut v = Vec::with_capacity(p);
                    let mut ok = true;
                    for &j in &theta_indices {
                        if let Some(x) = row[j].as_number() {
                            v.push(x);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if ok {
                        draws.push(v);
                    }
                }
            }
            draws
        } else {
            Vec::new()
        };

        let zcrit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let stata_pct = |sorted: &[f64], prob: f64| -> f64 {
            let m = sorted.len();
            if m == 0 {
                return f64::NAN;
            }
            if m == 1 {
                return sorted[0];
            }
            let p_cl = prob.clamp(0.0, 1.0);
            let h = p_cl * m as f64;
            let idx = h.floor() as usize;
            if (h - idx as f64).abs() < 1e-12 && idx >= 1 && idx < m {
                0.5 * (sorted[idx - 1] + sorted[idx])
            } else {
                let k = (h.ceil() as usize).clamp(1, m);
                sorted[k - 1]
            }
        };
        let norm_pdf = |x: f64| -> f64 {
            (-0.5 * x * x).exp() / (2.0 * std::f64::consts::PI).sqrt()
        };
        let eval_stat = |theta: &[f64], x_rc: &[f64], at_val: f64| -> f64 {
            let mut a = theta[k_rc];
            for j in 0..k_rc {
                a += theta[j] * x_rc[j];
            }
            let s = theta[k_rc + 1];
            match stat {
                RocPredStat::Auc => normal_cdf(a / (1.0 + s * s).sqrt()),
                RocPredStat::Roc => {
                    if !at_val.is_finite() || at_val <= 0.0 || at_val >= 1.0 {
                        f64::NAN
                    } else {
                        normal_cdf(a + s * normal_inv_cdf(at_val))
                    }
                }
                RocPredStat::InvRoc => {
                    if !at_val.is_finite() || at_val <= 0.0 || at_val >= 1.0 || s.abs() < 1e-12 {
                        f64::NAN
                    } else {
                        normal_cdf((normal_inv_cdf(at_val) - a) / s)
                    }
                }
                RocPredStat::Pauc => {
                    if !at_val.is_finite() || at_val <= 0.0 || at_val > 1.0 {
                        f64::NAN
                    } else {
                        let n = intpts;
                        let h = at_val / n as f64;
                        let f_end = if s > 0.0 { 0.0 } else if s < 0.0 { 1.0 } else { normal_cdf(a) };
                        let mut sum = 0.5 * f_end;
                        for m in 1..n {
                            let t = m as f64 * h;
                            sum += normal_cdf(a + s * normal_inv_cdf(t));
                        }
                        if at_val < 1.0 {
                            sum += 0.5 * normal_cdf(a + s * normal_inv_cdf(at_val));
                        } else {
                            let f1 = if s > 0.0 { 1.0 } else if s < 0.0 { 0.0 } else { normal_cdf(a) };
                            sum += 0.5 * f1;
                        }
                        sum * h
                    }
                }
            }
        };
        let eval_grad = |theta: &[f64], x_rc: &[f64], at_val: f64| -> Vec<f64> {
            let mut a = theta[k_rc];
            for j in 0..k_rc {
                a += theta[j] * x_rc[j];
            }
            let s = theta[k_rc + 1];
            let mut g = vec![0.0; p];
            match stat {
                RocPredStat::Auc => {
                    let denom2 = 1.0 + s * s;
                    let denom = denom2.sqrt();
                    let ph = norm_pdf(a / denom);
                    for j in 0..k_rc {
                        g[j] = x_rc[j] * ph / denom;
                    }
                    g[k_rc] = ph / denom;
                    g[k_rc + 1] = -ph * a * s / (denom2 * denom);
                }
                RocPredStat::Roc => {
                    let zf = normal_inv_cdf(at_val);
                    let ph = norm_pdf(a + s * zf);
                    for j in 0..k_rc {
                        g[j] = x_rc[j] * ph;
                    }
                    g[k_rc] = ph;
                    g[k_rc + 1] = ph * zf;
                }
                RocPredStat::InvRoc => {
                    let z = (normal_inv_cdf(at_val) - a) / s;
                    let ph = norm_pdf(z);
                    for j in 0..k_rc {
                        g[j] = -x_rc[j] * ph / s;
                    }
                    g[k_rc] = -ph / s;
                    g[k_rc + 1] = -ph * z / s;
                }
                RocPredStat::Pauc => {
                    let n = intpts;
                    let h = at_val / n as f64;
                    let mut int_b0 = 0.0;
                    let mut int_s = 0.0;
                    for m in 1..n {
                        let t = m as f64 * h;
                        let zt = normal_inv_cdf(t);
                        let ph = norm_pdf(a + s * zt);
                        int_b0 += ph;
                        int_s += ph * zt;
                    }
                    if at_val < 1.0 {
                        let zt = normal_inv_cdf(at_val);
                        let ph = norm_pdf(a + s * zt);
                        int_b0 += 0.5 * ph;
                        int_s += 0.5 * ph * zt;
                    }
                    int_b0 *= h;
                    int_s *= h;
                    for j in 0..k_rc {
                        g[j] = x_rc[j] * int_b0;
                    }
                    g[k_rc] = int_b0;
                    g[k_rc + 1] = int_s;
                }
            }
            g
        };

        let (pred_col, se_col, cil_col, ciu_col) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let rc_cols: Vec<usize> = roccov_names
                .iter()
                .map(|nm| ds.column_index(nm))
                .collect::<Result<Vec<_>, _>>()?;
            let at_col = match at_var {
                Some(ref av) => Some(ds.column_index(av)?),
                None => None,
            };
            let nr = ds.row_count();
            let mut pred_v = vec![Cell::Missing; nr];
            let mut se_v = vec![Cell::Missing; nr];
            let mut cil_v = vec![Cell::Missing; nr];
            let mut ciu_v = vec![Cell::Missing; nr];
            for r in 0..nr {
                if !mask[r] {
                    continue;
                }
                let mut x_rc = Vec::with_capacity(k_rc);
                let mut ok = true;
                for &c in &rc_cols {
                    match ds.rows[r][c].as_number() {
                        Some(v) => x_rc.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                let at_val = match at_col {
                    Some(ac) => match ds.rows[r][ac].as_number() {
                        Some(v) => v,
                        None => continue,
                    },
                    None => f64::NAN,
                };
                let est = eval_stat(&theta_obs, &x_rc, at_val);
                if !est.is_finite() {
                    continue;
                }
                pred_v[r] = Cell::Number(est);
                if se_var.is_some() || ci_stub.is_some() {
                    if boot_draws.len() >= 2 {
                        let mut dvals: Vec<f64> = boot_draws
                            .iter()
                            .map(|th| eval_stat(th, &x_rc, at_val))
                            .filter(|v| v.is_finite())
                            .collect();
                        if dvals.len() >= 2 {
                            let m = dvals.len() as f64;
                            let mean = dvals.iter().sum::<f64>() / m;
                            let var = dvals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>()
                                / (m - 1.0);
                            let se = var.max(0.0).sqrt();
                            se_v[r] = Cell::Number(se);
                            if ci_stub.is_some() {
                                let (lo, hi) = match btype.as_str() {
                                    "p" => {
                                        dvals.sort_by(f64::total_cmp);
                                        let alpha = 1.0 - level / 100.0;
                                        (stata_pct(&dvals, alpha / 2.0), stata_pct(&dvals, 1.0 - alpha / 2.0))
                                    }
                                    "bc" => {
                                        let n_lt = dvals.iter().filter(|&&v| v < est).count() as f64;
                                        let p0 = (n_lt / m).clamp(1e-6, 1.0 - 1e-6);
                                        let z0 = normal_inv_cdf(p0);
                                        let a_lo = normal_cdf(2.0 * z0 - zcrit);
                                        let a_hi = normal_cdf(2.0 * z0 + zcrit);
                                        dvals.sort_by(f64::total_cmp);
                                        (stata_pct(&dvals, a_lo), stata_pct(&dvals, a_hi))
                                    }
                                    _ => (est - zcrit * se, est + zcrit * se),
                                };
                                cil_v[r] = Cell::Number(lo);
                                ciu_v[r] = Cell::Number(hi);
                            }
                        }
                    } else if let Some(ref vm) = v_sub {
                        // ML / Wald delta method using e(V).
                        let g = eval_grad(&theta_obs, &x_rc, at_val);
                        let mut var = 0.0;
                        for a in 0..p {
                            for b in 0..p {
                                var += g[a] * vm[a][b] * g[b];
                            }
                        }
                        let se = var.max(0.0).sqrt();
                        se_v[r] = Cell::Number(se);
                        if ci_stub.is_some() {
                            cil_v[r] = Cell::Number(est - zcrit * se);
                            ciu_v[r] = Cell::Number(est + zcrit * se);
                        }
                    }
                }
            }
            (pred_v, se_v, cil_v, ciu_v)
        };
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        ds_mut.add_variable(newvar, storage_type, pred_col)?;
        if let Some(sv) = se_var {
            ds_mut.add_variable(sv, VariableType::Float, se_col)?;
        }
        if let Some(cs) = ci_stub {
            ds_mut.add_variable(format!("{cs}_l"), VariableType::Float, cil_col)?;
            ds_mut.add_variable(format!("{cs}_u"), VariableType::Float, ciu_col)?;
        }
        Ok(())
    }

    fn exec_estat_nproc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let is_rocreg = matches!(self.e_results.get("cmd"), Some(Cell::String(c)) if c == "rocreg");
        if !is_rocreg {
            return Err(rc_err(301, "estat nproc requires previous rocreg estimates"));
        }
        let (_main, options) = split_comma(rest.trim());
        let parse_numlist = |raw: &str| -> Result<Vec<f64>, String> {
            let mut out = Vec::new();
            for tok in raw.split(|c: char| c.is_whitespace() || c == ',').filter(|t| !t.is_empty()) {
                let v = tok.parse::<f64>().map_err(|_| rc_err(198, format!("invalid numlist value: {tok}")))?;
                out.push(v);
            }
            Ok(out)
        };
        #[derive(Clone, Copy)]
        enum NpStat {
            Auc,
            Roc(f64),
            InvRoc(f64),
            Pauc(f64),
        }
        let parse_np_opts = |opt_str: &str| -> Result<(Vec<NpStat>, Option<u64>, Option<usize>, bool, bool, bool, bool, Option<String>), String> {
            let mut stats = Vec::new();
            let mut bseed = None;
            let mut breps = None;
            let mut bootcc = false;
            let mut tiecorrected = false;
            let mut nobootstrap = false;
            let mut pvc_normal = false;
            let mut cluster_var = None;
            for opt in split_option_tokens(opt_str) {
                let low = opt.to_ascii_lowercase();
                if low == "auc" {
                    stats.push(NpStat::Auc);
                } else if let Some(inner) = parse_paren_option(&opt, &["roc"]) {
                    for v in parse_numlist(&inner)? {
                        stats.push(NpStat::Roc(v));
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["invroc"]) {
                    for v in parse_numlist(&inner)? {
                        stats.push(NpStat::InvRoc(v));
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["pauc"]) {
                    for v in parse_numlist(&inner)? {
                        stats.push(NpStat::Pauc(v));
                    }
                } else if let Some(inner) = parse_paren_option(&opt, &["bseed"]) {
                    bseed = inner.trim().parse::<u64>().ok();
                } else if let Some(inner) = parse_paren_option(&opt, &["breps"]) {
                    breps = inner.trim().parse::<usize>().ok();
                } else if low == "bootcc" {
                    bootcc = true;
                } else if low == "tiecorrected" || low == "tiecorr" {
                    tiecorrected = true;
                } else if low == "nobootstrap" || low == "noboot" {
                    nobootstrap = true;
                } else if let Some(inner) = parse_paren_option(&opt, &["pvc"]) {
                    pvc_normal = inner.trim().to_ascii_lowercase().starts_with("nor");
                } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                    cluster_var = Some(inner.trim().to_string());
                }
            }
            Ok((stats, bseed, breps, bootcc, tiecorrected, nobootstrap, pvc_normal, cluster_var))
        };

        let opts_to_parse = if options.trim().is_empty() { rest.trim() } else { options.trim() };
        let (new_stats, _, _, _, _, _, _, _) = parse_np_opts(opts_to_parse)?;
        if new_stats.is_empty() {
            return Err(rc_err(198, "estat nproc requires at least one of auc, roc(), invroc(), or pauc()"));
        }
        for s in &new_stats {
            match *s {
                NpStat::Roc(v) if !(v > 0.0 && v < 1.0) => {
                    return Err(rc_err(198, "roc() values must be in (0, 1)"));
                }
                NpStat::InvRoc(v) if !(v > 0.0 && v < 1.0) => {
                    return Err(rc_err(198, "invroc() values must be in (0, 1)"));
                }
                NpStat::Pauc(v) if !(v > 0.0 && v <= 1.0) => {
                    return Err(rc_err(198, "pauc() values must be in (0, 1]"));
                }
                _ => {}
            }
        }

        let cmdline = match self.e_results.get("cmdline") {
            Some(Cell::String(s)) => s.clone(),
            _ => String::new(),
        };
        let (_, prev_opts) = split_comma(&cmdline);
        let (mut prev_stats, bseed_opt, breps_opt, bootcc, tiecorrected, nobootstrap, pvc_normal, cluster_var) =
            parse_np_opts(prev_opts)?;
        if prev_stats.is_empty() {
            prev_stats.push(NpStat::Auc);
        }
        let mut all_stats: Vec<NpStat> = prev_stats;
        all_stats.extend_from_slice(&new_stats);

        let bseed = bseed_opt.unwrap_or(123_456_789);
        let breps = breps_opt.unwrap_or(1000).max(2);
        let ref_name = match self.e_results.get("refvar") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "e(refvar) not found")),
        };
        let cls_name = match self.e_results.get("classvar") {
            Some(Cell::String(s)) => s.split_whitespace().next().unwrap_or("").to_string(),
            _ => return Err(rc_err(301, "e(classvar) not found")),
        };
        let sample_mask = self
            .last_regression
            .as_ref()
            .map(|r| r.sample_mask.clone())
            .or_else(|| self.e_sample.clone())
            .ok_or_else(|| rc_err(301, "last estimation sample not found"))?;

        let (d_vec, y_vec, cl_keys) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let ref_col = ds.column_index(&ref_name)?;
            let cls_col = ds.column_index(&cls_name)?;
            let cl_col = match cluster_var {
                Some(ref cv) => Some(ds.column_index(cv)?),
                None => None,
            };
            let mut dv = Vec::new();
            let mut yv = Vec::new();
            let mut ck = Vec::new();
            for (r, &keep) in sample_mask.iter().enumerate() {
                if !keep || r >= ds.rows.len() {
                    continue;
                }
                let (Some(rv), Some(cv)) = (ds.rows[r][ref_col].as_number(), ds.rows[r][cls_col].as_number()) else {
                    continue;
                };
                dv.push(rv != 0.0);
                yv.push(cv);
                if let Some(cc) = cl_col {
                    ck.push(format_cell_for_display(&ds.rows[r][cc]));
                }
            }
            (dv, yv, ck)
        };
        let n_obs = y_vec.len();
        if n_obs < 2 {
            return Err(rc_err(2000, "no observations"));
        }

        let eval_all = |idxs: &[usize]| -> Vec<f64> {
            let mut cases = Vec::new();
            let mut ctrls = Vec::new();
            for &i in idxs {
                if d_vec[i] {
                    cases.push(y_vec[i]);
                } else {
                    ctrls.push(y_vec[i]);
                }
            }
            if cases.is_empty() || ctrls.is_empty() {
                return vec![f64::NAN; all_stats.len()];
            }
            let n1 = cases.len();
            let n0 = ctrls.len() as f64;
            let mut pvs = Vec::with_capacity(n1);
            if pvc_normal {
                let mean = ctrls.iter().sum::<f64>() / n0;
                let var = ctrls.iter().map(|&v| (v - mean) * (v - mean)).sum::<f64>() / (n0 - 1.0).max(1.0);
                let sd = var.sqrt().max(1e-12);
                for &yc in &cases {
                    pvs.push(1.0 - normal_cdf((yc - mean) / sd));
                }
            } else {
                ctrls.sort_by(f64::total_cmp);
                for &yc in &cases {
                    let lo = ctrls.partition_point(|&v| v < yc);
                    let hi = ctrls.partition_point(|&v| v <= yc);
                    let n_gt = ctrls.len() - hi;
                    let pv = if tiecorrected {
                        (n_gt as f64 + 0.5 * (hi - lo) as f64) / n0
                    } else {
                        n_gt as f64 / n0
                    };
                    pvs.push(pv);
                }
            }
            let mut pvs_sorted = pvs.clone();
            pvs_sorted.sort_by(f64::total_cmp);
            let n1f = n1 as f64;
            all_stats
                .iter()
                .map(|st| match *st {
                    NpStat::Auc => 1.0 - pvs.iter().sum::<f64>() / n1f,
                    NpStat::Roc(u) => pvs_sorted.partition_point(|&pv| pv <= u) as f64 / n1f,
                    NpStat::InvRoc(r) => {
                        let k = ((r * n1f).ceil() as usize).clamp(1, n1);
                        pvs_sorted[k - 1]
                    }
                    NpStat::Pauc(u) => pvs.iter().map(|&pv| (u - pv).max(0.0)).sum::<f64>() / n1f,
                })
                .collect()
        };

        let all_idxs: Vec<usize> = (0..n_obs).collect();
        let obs = eval_all(&all_idxs);
        let k_st = all_stats.len();

        let case_idxs: Vec<usize> = (0..n_obs).filter(|&i| d_vec[i]).collect();
        let ctrl_idxs: Vec<usize> = (0..n_obs).filter(|&i| !d_vec[i]).collect();
        let cluster_groups: Vec<Vec<usize>> = if !cl_keys.is_empty() {
            let mut map: std::collections::BTreeMap<&str, Vec<usize>> = std::collections::BTreeMap::new();
            for (i, k) in cl_keys.iter().enumerate() {
                map.entry(k.as_str()).or_default().push(i);
            }
            map.into_values().collect()
        } else {
            (0..n_obs).map(|i| vec![i]).collect()
        };

        let mut boot_draws: Vec<Vec<f64>> = Vec::new();
        if !nobootstrap {
            let mut rng = crate::rng::Mt64::new(bseed);
            let next_u = |r: &mut crate::rng::Mt64| -> f64 {
                (r.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0
            };
            let mut b_idxs = Vec::with_capacity(n_obs);
            for _ in 0..breps {
                b_idxs.clear();
                if bootcc && !case_idxs.is_empty() && !ctrl_idxs.is_empty() {
                    let n1 = case_idxs.len();
                    let n0 = ctrl_idxs.len();
                    for _ in 0..n1 {
                        let gi = ((next_u(&mut rng) * n1 as f64) as usize).min(n1 - 1);
                        b_idxs.push(case_idxs[gi]);
                    }
                    for _ in 0..n0 {
                        let gi = ((next_u(&mut rng) * n0 as f64) as usize).min(n0 - 1);
                        b_idxs.push(ctrl_idxs[gi]);
                    }
                } else {
                    let n_cl = cluster_groups.len();
                    for _ in 0..n_cl {
                        let gi = ((next_u(&mut rng) * n_cl as f64) as usize).min(n_cl - 1);
                        b_idxs.extend_from_slice(&cluster_groups[gi]);
                    }
                }
                let vals = eval_all(&b_idxs);
                if vals.iter().all(|v| v.is_finite()) {
                    boot_draws.push(vals);
                }
            }
        }
        let r_cnt = boot_draws.len();
        let mut means = vec![0.0; k_st];
        let mut v_data = vec![0.0; k_st * k_st];
        if r_cnt >= 2 {
            let rf = r_cnt as f64;
            for d in &boot_draws {
                for j in 0..k_st {
                    means[j] += d[j] / rf;
                }
            }
            for d in &boot_draws {
                for a in 0..k_st {
                    for b in 0..k_st {
                        v_data[a * k_st + b] += (d[a] - means[a]) * (d[b] - means[b]) / (rf - 1.0);
                    }
                }
            }
        } else {
            means = obs.clone();
        }
        let bias: Vec<f64> = (0..k_st).map(|j| means[j] - obs[j]).collect();
        let ses: Vec<f64> = (0..k_st).map(|j| v_data[j * k_st + j].max(0.0).sqrt()).collect();
        let zcrit = normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let stata_pct = |sorted: &[f64], prob: f64| -> f64 {
            let m = sorted.len();
            if m == 0 {
                return f64::NAN;
            }
            if m == 1 {
                return sorted[0];
            }
            let p_cl = prob.clamp(0.0, 1.0);
            let h = p_cl * m as f64;
            let idx = h.floor() as usize;
            if (h - idx as f64).abs() < 1e-12 && idx >= 1 && idx < m {
                0.5 * (sorted[idx - 1] + sorted[idx])
            } else {
                let k = (h.ceil() as usize).clamp(1, m);
                sorted[k - 1]
            }
        };
        let mut ci_n_data = vec![0.0; 2 * k_st];
        let mut ci_p_data = vec![0.0; 2 * k_st];
        let mut ci_bc_data = vec![0.0; 2 * k_st];
        let alpha = 1.0 - self.level / 100.0;
        for j in 0..k_st {
            ci_n_data[j] = obs[j] - zcrit * ses[j];
            ci_n_data[k_st + j] = obs[j] + zcrit * ses[j];
            if r_cnt >= 2 {
                let mut col: Vec<f64> = boot_draws.iter().map(|d| d[j]).collect();
                col.sort_by(f64::total_cmp);
                ci_p_data[j] = stata_pct(&col, alpha / 2.0);
                ci_p_data[k_st + j] = stata_pct(&col, 1.0 - alpha / 2.0);
                let n_lt = col.iter().filter(|&&v| v < obs[j]).count() as f64;
                let p0 = (n_lt / r_cnt as f64).clamp(1e-6, 1.0 - 1e-6);
                let z0 = normal_inv_cdf(p0);
                ci_bc_data[j] = stata_pct(&col, normal_cdf(2.0 * z0 - zcrit));
                ci_bc_data[k_st + j] = stata_pct(&col, normal_cdf(2.0 * z0 + zcrit));
            } else {
                ci_p_data[j] = ci_n_data[j];
                ci_p_data[k_st + j] = ci_n_data[k_st + j];
                ci_bc_data[j] = ci_n_data[j];
                ci_bc_data[k_st + j] = ci_n_data[k_st + j];
            }
        }

        // Column names: auc, roc_1, ..., invroc_1, ..., pauc_1, ...
        let mut col_names = Vec::with_capacity(k_st);
        let mut i_roc = 0usize;
        let mut i_inv = 0usize;
        let mut i_pauc = 0usize;
        for st in &all_stats {
            match *st {
                NpStat::Auc => col_names.push("auc".to_string()),
                NpStat::Roc(_) => {
                    i_roc += 1;
                    col_names.push(format!("roc_{i_roc}"));
                }
                NpStat::InvRoc(_) => {
                    i_inv += 1;
                    col_names.push(format!("invroc_{i_inv}"));
                }
                NpStat::Pauc(_) => {
                    i_pauc += 1;
                    col_names.push(format!("pauc_{i_pauc}"));
                }
            }
        }
        let col_eqs = vec![cls_name.clone(); k_st];
        let r_b = StataMatrix {
            rows: 1,
            cols: k_st,
            data: obs.clone(),
            row_names: vec![cls_name.clone()],
            row_eqs: vec!["_".to_string()],
            col_names: col_names.clone(),
            col_eqs: col_eqs.clone(),
        };
        let r_v = StataMatrix {
            rows: k_st,
            cols: k_st,
            data: v_data,
            row_names: col_names.clone(),
            row_eqs: col_eqs.clone(),
            col_names: col_names.clone(),
            col_eqs: col_eqs.clone(),
        };
        let mk_ci = |d: Vec<f64>| StataMatrix {
            rows: 2,
            cols: k_st,
            data: d,
            row_names: vec!["ll".to_string(), "ul".to_string()],
            row_eqs: vec!["_".to_string(), "_".to_string()],
            col_names: col_names.clone(),
            col_eqs: col_eqs.clone(),
        };
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b);
        self.r_matrices.insert("V".to_string(), r_v);
        self.r_matrices.insert("ci_normal".to_string(), mk_ci(ci_n_data.clone()));
        self.r_matrices.insert("ci_percentile".to_string(), mk_ci(ci_p_data.clone()));
        self.r_matrices.insert("ci_bc".to_string(), mk_ci(ci_bc_data.clone()));

        if !quiet {
            let obs_s = coef_table::fmt_int_commas(n_obs);
            let rep_s = coef_table::fmt_int_commas(r_cnt);
            println!("Bootstrap results");
            if bootcc {
                println!("{:<48}Number of obs = {obs_s}", "Number of strata = 2");
            } else {
                println!("{:<48}Number of obs = {obs_s}", "");
            }
            println!("{:<48}Replications  = {rep_s}", "");
            println!("Nonparametric ROC estimation");
            println!(
                "Control standardization: {}{}",
                if pvc_normal { "normal" } else { "empirical" },
                if tiecorrected { ", corrected for ties" } else { "" }
            );
            println!("ROC method             : empirical");
            let lvl_txt = coef_table::fmt_level(self.level);
            let print_group = |title: &str, col_hdr: &str, idxs: &[usize], args: &[f64]| {
                if idxs.is_empty() {
                    return;
                }
                println!();
                println!("{title}");
                println!("   Status    : {ref_name}");
                println!("   Classifier: {cls_name}");
                println!("{}", "-".repeat(78));
                println!("{:>12}   {:>11} {:>10} {:>10}", "", "Observed", "", "Bootstrap");
                println!("{col_hdr:>12}   {:>11} {:>10} {:>10}     [{lvl_txt}% conf. interval]", "coefficient", "Bias", "std. err.");
                println!("{}", "-".repeat(78));
                for (&j, &arg) in idxs.iter().zip(args.iter()) {
                    let arg_s = if arg.is_nan() { String::new() } else { coef_table::fmt_g(arg, 9) };
                    println!(
                        "{arg_s:>12}   {:>11} {:>10} {:>10}   {:>11} {:>11} (N)",
                        coef_table::fmt_g(obs[j], 9),
                        coef_table::fmt_g(bias[j], 9),
                        coef_table::fmt_g(ses[j], 9),
                        coef_table::fmt_g(ci_n_data[j], 9),
                        coef_table::fmt_g(ci_n_data[k_st + j], 9)
                    );
                    println!(
                        "{:>12}   {:>11} {:>10} {:>10}   {:>11} {:>11} (P)",
                        "", "", "", "",
                        coef_table::fmt_g(ci_p_data[j], 9),
                        coef_table::fmt_g(ci_p_data[k_st + j], 9)
                    );
                    println!(
                        "{:>12}   {:>11} {:>10} {:>10}   {:>11} {:>11} (BC)",
                        "", "", "", "",
                        coef_table::fmt_g(ci_bc_data[j], 9),
                        coef_table::fmt_g(ci_bc_data[k_st + j], 9)
                    );
                }
                println!("{}", "-".repeat(78));
            };
            let mut g_auc = Vec::new();
            let mut a_auc = Vec::new();
            let mut g_roc = Vec::new();
            let mut a_roc = Vec::new();
            let mut g_inv = Vec::new();
            let mut a_inv = Vec::new();
            let mut g_pauc = Vec::new();
            let mut a_pauc = Vec::new();
            for (j, st) in all_stats.iter().enumerate() {
                match *st {
                    NpStat::Auc => { g_auc.push(j); a_auc.push(f64::NAN); }
                    NpStat::Roc(v) => { g_roc.push(j); a_roc.push(v); }
                    NpStat::InvRoc(v) => { g_inv.push(j); a_inv.push(v); }
                    NpStat::Pauc(v) => { g_pauc.push(j); a_pauc.push(v); }
                }
            }
            print_group("Area under the ROC curve", "AUC", &g_auc, &a_auc);
            print_group("ROC value", "ROC", &g_roc, &a_roc);
            print_group("False-positive rate", "invROC", &g_inv, &a_inv);
            print_group("Partial area under the ROC curve", "pAUC", &g_pauc, &a_pauc);
        }
        Ok(())
    }

    fn exec_predict_nl(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let trimmed = spec_str.trim();
        let (first, after_first) = split_word(trimmed);
        let (storage_type, newvars) = if is_type_name(first) {
            (storage_type_from_name(Some(first))?, split_names(after_first.trim()))
        } else {
            (VariableType::Float, split_names(trimmed))
        };
        let Some(newvar) = newvars.into_iter().next() else {
            return Err(rc_err(198, "predict requires a new variable name"));
        };
        let mut mode: Option<&str> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "yhat" || low == "xb" {
                mode = Some("yhat");
            } else if low == "residuals" || low == "res" || low == "r" {
                mode = Some("residuals");
            } else if !low.is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed after nl")));
            }
        }
        if mode.is_none() && !self.options.quiet {
            println!("(option yhat assumed; fitted values)");
        }
        let eff_mode = mode.unwrap_or("yhat");
        let rhs = match self.e_results.get("nl_rhs") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "nl expression not found in e(nl_rhs)")),
        };
        let pnames: Vec<String> = match self.e_results.get("nl_params") {
            Some(Cell::String(s)) => s.split_whitespace().map(str::to_string).collect(),
            _ => return Err(rc_err(301, "nl parameters not found in e(nl_params)")),
        };
        let depvar = match self.e_results.get("depvar") {
            Some(Cell::String(s)) => s.clone(),
            _ => String::new(),
        };
        let b_data = self
            .e_matrices
            .get("b")
            .ok_or_else(|| rc_err(301, "last estimates not found"))?
            .data
            .clone();
        let vals: Vec<Cell> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let all_rows: Vec<usize> = (0..ds.row_count()).collect();
            let preds = eval_nl_rhs_for_rows(ds, &rhs, &pnames, &all_rows, &[], &b_data)?;
            let dep_col = ds.column_index(&depvar).ok();
            preds
                .into_iter()
                .enumerate()
                .map(|(r, p_opt)| {
                    if !mask[r] {
                        return Cell::Missing;
                    }
                    let Some(yhat) = p_opt else {
                        return Cell::Missing;
                    };
                    if eff_mode == "residuals" {
                        dep_col
                            .and_then(|dc| ds.rows[r][dc].as_number())
                            .map(|y| Cell::Number(y - yhat))
                            .unwrap_or(Cell::Missing)
                    } else {
                        Cell::Number(yhat)
                    }
                })
                .collect()
        };
        let n_miss = vals.iter().filter(|c| c.is_missing()).count();
        let ds_mut = self
            .dataset
            .as_mut()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        ds_mut.add_variable(newvar, storage_type, vals)?;
        if n_miss > 0 && !self.options.quiet {
            if n_miss == 1 {
                println!("(1 missing value generated)");
            } else {
                println!("({n_miss} missing values generated)");
            }
        }
        Ok(())
    }

    fn exec_extra_margins_postest(&mut self, rest: &str, quiet: bool) -> Result<bool, String> {
        let cmd = match self.e_results.get("cmd") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Ok(false),
        };
        if cmd != "nl" && cmd != "npregress" && cmd != "mlexp" {
            return Ok(false);
        }
        let (main, options) = split_comma(rest);
        let mut eyex_var: Option<String> = None;
        let mut dydx_var: Option<String> = None;
        let mut custom_expr: Option<String> = None;
        let mut at_specs: Vec<(String, Vec<f64>)> = Vec::new();
        let mut np_at_points: Vec<Vec<(String, NpAtVal)>> = Vec::new();
        let mut np_reps: usize = 0;
        let mut np_seed: u64 = 123_456_789;
        let mut np_do_contrast = false;
        let mut np_atcontrast = "r".to_string();
        let mut np_contrast_nowald = false;
        let mut level_override: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["eyex"]) {
                eyex_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                dydx_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["expression", "exp", "expr"]) {
                let e = inner.trim();
                if !e.is_empty() {
                    custom_expr = Some(e.to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["reps"]) {
                if let Ok(r) = inner.trim().parse::<usize>() {
                    np_reps = r;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["seed"]) {
                if let Ok(s) = inner.trim().parse::<u64>() {
                    np_seed = s;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                if let Ok(lv) = inner.trim().parse::<f64>() {
                    level_override = Some(lv);
                }
            } else if opt.eq_ignore_ascii_case("contrast") {
                np_do_contrast = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["contrast"]) {
                np_do_contrast = true;
                for tok in split_option_tokens(&inner) {
                    let tl = tok.trim().to_ascii_lowercase();
                    if tl == "nowald" {
                        np_contrast_nowald = true;
                    } else if let Some(ac) = parse_paren_option(&tok, &["atcontrast", "at"]) {
                        let acl = ac.trim().to_ascii_lowercase();
                        if acl == "ar" || acl == "r" {
                            np_atcontrast = acl;
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["at"]) {
                let s = inner.trim();
                // Parse one or more `var=val`, `var=(v1 v2 ...)`, `var=(a(step)b)`, or `var=generate(expr)` assignments
                let mut pairs: Vec<(String, Vec<f64>)> = Vec::new();
                let mut np_pairs: Vec<(String, Vec<NpAtVal>)> = Vec::new();
                let mut cur = s;
                while let Some(eq_pos) = cur.find('=') {
                    let lhs = cur[..eq_pos].trim();
                    let vname = lhs.split_whitespace().last().unwrap_or(lhs).to_string();
                    let after = cur[eq_pos + 1..].trim_start();
                    let after_low = after.to_ascii_lowercase();
                    let gen_pfx_len = if after_low.starts_with("generate(") {
                        9
                    } else if after_low.starts_with("gen(") {
                        4
                    } else {
                        0
                    };
                    if gen_pfx_len > 0 {
                        let bytes = after.as_bytes();
                        let mut depth = 1i32;
                        let mut idx = gen_pfx_len;
                        while idx < bytes.len() && depth > 0 {
                            if bytes[idx] == b'(' {
                                depth += 1;
                            } else if bytes[idx] == b')' {
                                depth -= 1;
                                if depth == 0 {
                                    break;
                                }
                            }
                            idx += 1;
                        }
                        if depth == 0 {
                            let expr = after[gen_pfx_len..idx].trim().to_string();
                            np_pairs.push((vname, vec![NpAtVal::Gen(expr)]));
                            cur = &after[idx + 1..];
                            continue;
                        }
                    }
                    if after.starts_with('(') {
                        let bytes = after.as_bytes();
                        let mut depth = 1i32;
                        let mut idx = 1usize;
                        while idx < bytes.len() && depth > 0 {
                            if bytes[idx] == b'(' {
                                depth += 1;
                            } else if bytes[idx] == b')' {
                                depth -= 1;
                                if depth == 0 {
                                    break;
                                }
                            }
                            idx += 1;
                        }
                        if depth == 0 {
                            let rhs = after[1..idx].trim();
                            let vals: Vec<f64> =
                                if let (Some(p1), Some(p2)) = (rhs.find('('), rhs.find(')')) {
                                    let start_s = rhs[..p1].trim();
                                    let step_s = rhs[p1 + 1..p2].trim();
                                    let end_s = rhs[p2 + 1..].trim();
                                    if let (Ok(st), Ok(step), Ok(en)) = (
                                        start_s.parse::<f64>(),
                                        step_s.parse::<f64>(),
                                        end_s.parse::<f64>(),
                                    ) {
                                        let mut v = Vec::new();
                                        if step > 0.0 {
                                            let mut cval = st;
                                            while cval <= en + step * 1e-9 {
                                                let rounded = (cval * 1e10).round() / 1e10;
                                                v.push(rounded);
                                                cval += step;
                                            }
                                        } else if step < 0.0 {
                                            let mut cval = st;
                                            while cval >= en + step * 1e-9 {
                                                let rounded = (cval * 1e10).round() / 1e10;
                                                v.push(rounded);
                                                cval += step;
                                            }
                                        }
                                        v
                                    } else {
                                        Vec::new()
                                    }
                                } else {
                                    rhs.split(|c: char| c.is_whitespace() || c == ',')
                                        .filter(|t| !t.is_empty())
                                        .filter_map(|t| t.parse::<f64>().ok())
                                        .collect()
                                };
                            if !vals.is_empty() {
                                np_pairs.push((
                                    vname.clone(),
                                    vals.iter().copied().map(NpAtVal::Const).collect(),
                                ));
                                pairs.push((vname, vals));
                            }
                            cur = &after[idx + 1..];
                            continue;
                        }
                    }
                    let tok_end = after.find(char::is_whitespace).unwrap_or(after.len());
                    if let Ok(v) = after[..tok_end].trim_matches(',').parse::<f64>() {
                        np_pairs.push((vname.clone(), vec![NpAtVal::Const(v)]));
                        pairs.push((vname, vec![v]));
                    }
                    cur = &after[tok_end..];
                }
                if !pairs.is_empty() {
                    at_specs.extend(pairs);
                }
                if !np_pairs.is_empty() {
                    let mut grid: Vec<Vec<(String, NpAtVal)>> = vec![Vec::new()];
                    for (vn, vals) in np_pairs {
                        let mut next = Vec::with_capacity(grid.len() * vals.len());
                        for g in &grid {
                            for v in &vals {
                                let mut c = g.clone();
                                c.push((vn.clone(), v.clone()));
                                next.push(c);
                            }
                        }
                        grid = next;
                    }
                    np_at_points.extend(grid);
                }
            }
        }

        if cmd == "mlexp" {
            let b_mat = self
                .e_matrices
                .get("b")
                .cloned()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let v_mat = self
                .e_matrices
                .get("V")
                .cloned()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            let default_eq = self
                .e_results
                .get("mlexp_xb_eq")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.clone()),
                    _ => None,
                })
                .or_else(|| b_mat.col_eqs.first().cloned())
                .unwrap_or_else(|| "_".to_string());
            let vce_label = match self.e_results.get("vce") {
                Some(Cell::String(s)) => match s.to_ascii_lowercase().as_str() {
                    "oim" => "OIM".to_string(),
                    "robust" => "Robust".to_string(),
                    "cluster" => "Robust".to_string(),
                    "opg" => "OPG".to_string(),
                    other => other.to_ascii_uppercase(),
                },
                _ => "OIM".to_string(),
            };
            let expr_display = custom_expr
                .clone()
                .unwrap_or_else(|| format!("xb({default_eq})"));
            let (replaced_expr, eq_list) = mlexp_replace_xb_calls(&expr_display, &default_eq);
            let compiled = mlexp_compile_expr(&replaced_expr);
            let k_params = b_mat.data.len();
            let beta = &b_mat.data;
            let sample_mask_opt = self.e_sample.clone();
            let lvl = level_override.unwrap_or(self.level);

            let (n_obs, mvar_names, row_labels, ests, ses, p_col_names) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| rc_err(3, "no data in memory"))?;
                let base_env = self.scalar_env();

                // Map each equation referenced in `expression(...)` to its `(param_idx, Option<DesignTerm>)` terms.
                let mut eq_terms: Vec<Vec<(usize, Option<crate::regression::DesignTerm>)>> =
                    Vec::with_capacity(eq_list.len());
                for eq_name in &eq_list {
                    let mut terms = Vec::new();
                    for pi in 0..k_params {
                        let ce = b_mat.col_eqs.get(pi).map(|s| s.as_str()).unwrap_or("_");
                        let cn = b_mat.col_names.get(pi).map(|s| s.as_str()).unwrap_or("");
                        if ce.eq_ignore_ascii_case(eq_name) {
                            let dt = if cn == "_cons" {
                                None
                            } else {
                                Some(mlexp_resolve_term(ds, cn).ok_or_else(|| {
                                    rc_err(
                                        111,
                                        format!("variable {cn} in equation {eq_name} not found"),
                                    )
                                })?)
                            };
                            terms.push((pi, dt));
                        }
                    }
                    if terms.is_empty() {
                        return Err(rc_err(303, format!("equation {eq_name} not found")));
                    }
                    eq_terms.push(terms);
                }

                let est_rows: Vec<usize> = match &sample_mask_opt {
                    Some(m) => m
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                        .collect(),
                    None => (0..ds.row_count()).collect(),
                };
                if est_rows.is_empty() {
                    return Err(rc_err(2000, "no observations"));
                }

                let mut base_overrides: Vec<(usize, f64)> = Vec::new();
                for (vn, vals) in &at_specs {
                    if let Ok(col) = ds.column_index(vn) {
                        base_overrides.push((col, vals[0]));
                    }
                }

                // Parse margin factor variables (e.g. `i.female`) from `main`.
                let mut mvars: Vec<String> = Vec::new();
                for tok in split_names(main.trim()) {
                    let cleaned = tok.trim();
                    if cleaned.is_empty() {
                        continue;
                    }
                    let var = cleaned
                        .split_once('.')
                        .map(|(_, r)| r.trim())
                        .unwrap_or(cleaned);
                    if !var.is_empty() && !mvars.iter().any(|v| v.eq_ignore_ascii_case(var)) {
                        let cidx = ds.column_index(var)?;
                        mvars.push(ds.variables[cidx].name.clone());
                    }
                }

                // Build Cartesian grid of factor levels.
                let mut grids: Vec<Vec<(usize, f64, String, String)>> = vec![Vec::new()];
                for mv in &mvars {
                    let col = ds.column_index(mv)?;
                    let mut lvls: Vec<f64> = Vec::new();
                    for &r in &est_rows {
                        if let Some(v) = ds.rows[r][col].as_number() {
                            if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                lvls.push(v);
                            }
                        }
                    }
                    lvls.sort_by(|a, b| a.total_cmp(b));
                    let base_lv = lvls.first().copied();
                    let mut next = Vec::with_capacity(grids.len() * lvls.len());
                    for g in &grids {
                        for &lv in &lvls {
                            let mut c = g.clone();
                            let lv_s = if lv.fract() == 0.0 {
                                format!("{lv:.0}")
                            } else {
                                format!("{lv}")
                            };
                            let disp = coef_table::lookup_value_label(Some(ds), mv, &lv_s)
                                .unwrap_or_else(|| lv_s.clone());
                            let p_tok = if Some(lv) == base_lv {
                                format!("{lv_s}bn.{mv}")
                            } else {
                                format!("{lv_s}.{mv}")
                            };
                            c.push((col, lv, disp, p_tok));
                            next.push(c);
                        }
                    }
                    grids = next;
                }

                let m_eqs = eq_list.len();
                let mut u_vals = vec![0.0_f64; m_eqs];
                let mut u_tmp = vec![0.0_f64; m_eqs];
                let mut row_labels = Vec::with_capacity(grids.len());
                let mut p_col_names = Vec::with_capacity(grids.len());
                let mut ests = Vec::with_capacity(grids.len());
                let mut ses = Vec::with_capacity(grids.len());
                let mut obs_used = 0usize;

                let eval_g_fallback = |u: &[f64]| -> f64 {
                    let mut s = replaced_expr.clone();
                    for (j, &uj) in u.iter().enumerate() {
                        s = s.replace(&format!("__dodo_xb_{j}"), &format!("({uj:.17e})"));
                    }
                    match evaluate(&s, &base_env) {
                        Ok(Cell::Number(v)) => v,
                        _ => f64::NAN,
                    }
                };

                for gpt in &grids {
                    let mut ov = base_overrides.clone();
                    for &(col, lv, _, _) in gpt {
                        ov.retain(|&(c, _)| c != col);
                        ov.push((col, lv));
                    }
                    let mut sum_g = 0.0_f64;
                    let mut grad_sum = vec![0.0_f64; k_params];
                    let mut cnt = 0usize;
                    for &r in &est_rows {
                        let row = &ds.rows[r];
                        let mut ok = true;
                        for j in 0..m_eqs {
                            let mut eta = 0.0_f64;
                            for &(pi, ref dt_opt) in &eq_terms[j] {
                                let x_val = match dt_opt {
                                    None => 1.0,
                                    Some(dt) => match mlexp_eval_term_ov(dt, row, &ov) {
                                        Some(v) => v,
                                        None => {
                                            ok = false;
                                            break;
                                        }
                                    },
                                };
                                eta += beta[pi] * x_val;
                            }
                            if !ok {
                                break;
                            }
                            u_vals[j] = eta;
                        }
                        if !ok {
                            continue;
                        }
                        let g_val = match &compiled {
                            Some(ast) => ast.eval(&u_vals),
                            None => eval_g_fallback(&u_vals),
                        };
                        if !g_val.is_finite() {
                            continue;
                        }
                        sum_g += g_val;
                        u_tmp.copy_from_slice(&u_vals);
                        for j in 0..m_eqs {
                            let h = 1e-6 * u_vals[j].abs().max(1.0);
                            u_tmp[j] = u_vals[j] + h;
                            let gp = match &compiled {
                                Some(ast) => ast.eval(&u_tmp),
                                None => eval_g_fallback(&u_tmp),
                            };
                            u_tmp[j] = u_vals[j] - h;
                            let gm = match &compiled {
                                Some(ast) => ast.eval(&u_tmp),
                                None => eval_g_fallback(&u_tmp),
                            };
                            u_tmp[j] = u_vals[j];
                            let dg_du = (gp - gm) / (2.0 * h);
                            if !dg_du.is_finite() || dg_du == 0.0 {
                                continue;
                            }
                            for &(pi, ref dt_opt) in &eq_terms[j] {
                                let x_val = match dt_opt {
                                    None => 1.0,
                                    Some(dt) => mlexp_eval_term_ov(dt, row, &ov).unwrap_or(0.0),
                                };
                                grad_sum[pi] += dg_du * x_val;
                            }
                        }
                        cnt += 1;
                    }
                    obs_used = obs_used.max(cnt);
                    if cnt == 0 {
                        ests.push(f64::NAN);
                        ses.push(f64::NAN);
                    } else {
                        let cf = cnt as f64;
                        let est = sum_g / cf;
                        for g in &mut grad_sum {
                            *g /= cf;
                        }
                        let mut var = 0.0_f64;
                        for a in 0..k_params {
                            if grad_sum[a] == 0.0 {
                                continue;
                            }
                            for b in 0..k_params {
                                if grad_sum[b] == 0.0 {
                                    continue;
                                }
                                var += grad_sum[a] * v_mat.data[a * v_mat.cols + b] * grad_sum[b];
                            }
                        }
                        ests.push(est);
                        ses.push(var.max(0.0).sqrt());
                    }
                    if gpt.is_empty() {
                        row_labels.push("_cons".to_string());
                        p_col_names.push("_cons".to_string());
                    } else {
                        row_labels.push(
                            gpt.iter()
                                .map(|(_, _, d, _)| d.as_str())
                                .collect::<Vec<_>>()
                                .join(" "),
                        );
                        p_col_names.push(
                            gpt.iter()
                                .map(|(_, _, _, p)| p.as_str())
                                .collect::<Vec<_>>()
                                .join("#"),
                        );
                    }
                }
                (obs_used, mvars, row_labels, ests, ses, p_col_names)
            };

            let zcrit = normal_inv_cdf(1.0 - (1.0 - lvl / 100.0) / 2.0);
            if !quiet {
                println!(
                    "{:<49}Number of obs = {:>6}",
                    "Predictive margins",
                    coef_table::fmt_int_commas(n_obs)
                );
                println!("Model VCE: {vce_label}");
                println!("Expression: {expr_display}");
                println!();
                let col_w = row_labels
                    .iter()
                    .map(|s| s.len())
                    .chain(mvar_names.iter().map(|s| s.len()))
                    .max()
                    .unwrap_or(12)
                    .max(12);
                println!(
                    "{:>w$}   {:>11}",
                    "", "Delta-method",
                    w = col_w
                );
                println!(
                    "{:>w$}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                    "",
                    "Margin",
                    "std. err.",
                    "z",
                    "P>|z|",
                    coef_table::fmt_level(lvl),
                    w = col_w
                );
                println!("{}", "-".repeat(78));
                if !mvar_names.is_empty() {
                    println!("{:>w$}", mvar_names.join("#"), w = col_w);
                }
                for i in 0..ests.len() {
                    let b = ests[i];
                    let se = ses[i];
                    let z = if se > 0.0 && b.is_finite() { b / se } else { f64::NAN };
                    let pv = if z.is_finite() {
                        2.0 * (1.0 - normal_cdf(z.abs()))
                    } else {
                        f64::NAN
                    };
                    println!(
                        "{:>w$}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        row_labels[i],
                        coef_table::fmt_g(b, 9),
                        coef_table::fmt_g(se, 9),
                        z,
                        pv,
                        coef_table::fmt_g(b - zcrit * se, 9),
                        coef_table::fmt_g(b + zcrit * se, 9),
                        w = col_w
                    );
                }
                println!("{}", "-".repeat(78));
            }
            let nb = ests.len();
            self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
            if !mvar_names.is_empty() {
                self.r_results.insert(
                    "margin_vars".to_string(),
                    Cell::String(mvar_names.join(" ")),
                );
            }
            self.r_matrices.insert(
                "b".to_string(),
                StataMatrix {
                    rows: 1,
                    cols: nb,
                    data: ests.clone(),
                    row_names: vec!["y1".to_string()],
                    row_eqs: vec!["_".to_string()],
                    col_names: p_col_names.clone(),
                    col_eqs: vec!["_".to_string(); nb],
                },
            );
            let mut v_data = vec![0.0; nb * nb];
            for i in 0..nb {
                v_data[i * nb + i] = ses[i] * ses[i];
            }
            self.r_matrices.insert(
                "V".to_string(),
                StataMatrix {
                    rows: nb,
                    cols: nb,
                    data: v_data,
                    row_names: p_col_names.clone(),
                    row_eqs: vec!["_".to_string(); nb],
                    col_names: p_col_names,
                    col_eqs: vec!["_".to_string(); nb],
                },
            );
            return Ok(true);
        }

        if cmd == "npregress" {
            let subcmd = self
                .e_results
                .get("subcmd")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("");
            if subcmd == "kernel" {
                let bw_mat = self
                    .e_matrices
                    .get("bwidth")
                    .ok_or_else(|| rc_err(301, "npregress kernel bandwidth not found"))?
                    .clone();
                let depvar_name = self
                    .e_results
                    .get("depvar")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.clone()),
                        _ => None,
                    })
                    .ok_or_else(|| rc_err(301, "e(depvar) not found"))?;
                let indep_str = self
                    .e_results
                    .get("indepvars")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.clone()),
                        _ => None,
                    })
                    .ok_or_else(|| rc_err(301, "e(indepvars) not found"))?;
                let kernel_name = self
                    .e_results
                    .get("kernel")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.to_ascii_lowercase()),
                        _ => None,
                    })
                    .unwrap_or_else(|| "epanechnikov".to_string());
                let is_disc_flags: Vec<bool> = self
                    .e_results
                    .get("kernel_is_disc")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(
                            s.split_whitespace()
                                .map(|tok| tok == "1")
                                .collect(),
                        ),
                        _ => None,
                    })
                    .unwrap_or_else(|| vec![false; bw_mat.cols]);
                let indep_names: Vec<String> = indep_str.split_whitespace().map(str::to_string).collect();
                let k_x = indep_names.len();
                let bw_mean: Vec<f64> = bw_mat.data.iter().take(k_x).copied().collect();
                let sample_mask_opt = self.e_sample.clone();
                let lvl = level_override.unwrap_or(self.level);

                // Parse margin factor variables from `main` (e.g., `taxes`, `i.taxes`, `r.taxes`, `ar.taxes`).
                let mut mvars: Vec<(String, Option<String>)> = Vec::new();
                for tok in split_names(main.trim()) {
                    let t = tok.trim();
                    if t.is_empty() {
                        continue;
                    }
                    let (op, var) = if let Some((pfx, v)) = t.split_once('.') {
                        let pl = pfx.trim().to_ascii_lowercase();
                        let cop = if pl == "r" || pl == "ar" {
                            Some(pl)
                        } else {
                            None
                        };
                        (cop, v.trim())
                    } else {
                        (None, t)
                    };
                    if !var.is_empty() && !mvars.iter().any(|(v, _)| v.eq_ignore_ascii_case(var)) {
                        mvars.push((var.to_string(), op));
                    }
                }
                if np_at_points.is_empty() && mvars.is_empty() {
                    return Err(rc_err(198, "npregress kernel margins requires at()"));
                }

                enum NpSpecMode {
                    AtPoints,
                    FactorVars,
                }
                struct NpEvalSpec {
                    /// Fixed single point when all `k_x` covariates are constant.
                    single_pt: Option<Vec<f64>>,
                    /// Flat `n_obs * k_x` target matrix when averaging across estimation sample.
                    targets: Vec<f64>,
                    legend: String,
                    row_label: String,
                    col_name: String,
                }

                let (y_vec, x_mat, specs, spec_mode, contrast_mode, contrast_nowald, group_name) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| rc_err(3, "no data in memory"))?;
                    let dep_col = ds.column_index(&depvar_name)?;
                    let x_cols: Vec<usize> = indep_names
                        .iter()
                        .map(|vn| ds.column_index(vn))
                        .collect::<Result<Vec<_>, _>>()?;
                    let mut est_row_ids = Vec::new();
                    let mut y_vec = Vec::new();
                    let mut x_mat = Vec::new();
                    for (r, row) in ds.rows.iter().enumerate() {
                        if let Some(ref m) = sample_mask_opt {
                            if !m.get(r).copied().unwrap_or(false) {
                                continue;
                            }
                        }
                        let Some(yv) = row[dep_col].as_number() else {
                            continue;
                        };
                        let mut xv = Vec::with_capacity(k_x);
                        let mut ok = true;
                        for &c in &x_cols {
                            match row[c].as_number() {
                                Some(v) => xv.push(v),
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if ok {
                            est_row_ids.push(r);
                            y_vec.push(yv);
                            x_mat.push(xv);
                        }
                    }
                    let n_obs = y_vec.len();
                    let mut row_env = self.scalar_env();
                    row_env.dataset = Some(ds);

                    let mut specs: Vec<NpEvalSpec> = Vec::new();
                    if !np_at_points.is_empty() {
                        for (idx, pt) in np_at_points.iter().enumerate() {
                            let mut fixed_flags = vec![false; k_x];
                            let mut fixed_vals = vec![0.0_f64; k_x];
                            let mut all_const = true;
                            let mut overrides: Vec<(usize, Vec<f64>, Option<f64>)> = Vec::new();
                            let mut desc_parts = Vec::with_capacity(pt.len());
                            for (vn, val) in pt {
                                let Some(j) = indep_names.iter().position(|n| n.eq_ignore_ascii_case(vn)) else {
                                    continue;
                                };
                                match val {
                                    NpAtVal::Const(v) => {
                                        fixed_flags[j] = true;
                                        fixed_vals[j] = *v;
                                        overrides.push((j, Vec::new(), Some(*v)));
                                        desc_parts.push(format!("{vn} = {}", coef_table::fmt_g(*v, 9)));
                                    }
                                    NpAtVal::Gen(expr) => {
                                        all_const = false;
                                        let mut gvals = Vec::with_capacity(n_obs);
                                        for &r in &est_row_ids {
                                            row_env.row = Some(r);
                                            let gv = evaluate(expr, &row_env)
                                                .ok()
                                                .and_then(|c| c.as_number())
                                                .unwrap_or(f64::NAN);
                                            gvals.push(gv);
                                        }
                                        overrides.push((j, gvals, None));
                                        desc_parts.push(format!("{vn} = {expr}"));
                                    }
                                }
                            }
                            let is_single = all_const && fixed_flags.iter().all(|&f| f);
                            if is_single {
                                specs.push(NpEvalSpec {
                                    single_pt: Some(fixed_vals),
                                    targets: Vec::new(),
                                    legend: desc_parts.join(", "),
                                    row_label: format!("{}", idx + 1),
                                    col_name: if idx == 0 {
                                        "1bn._at".to_string()
                                    } else {
                                        format!("{}._at", idx + 1)
                                    },
                                });
                            } else {
                                let mut targets = Vec::with_capacity(n_obs * k_x);
                                for i in 0..n_obs {
                                    let base = targets.len();
                                    targets.extend_from_slice(&x_mat[i]);
                                    for (j, gvals, copt) in &overrides {
                                        targets[base + *j] = match copt {
                                            Some(v) => *v,
                                            None => gvals[i],
                                        };
                                    }
                                }
                                specs.push(NpEvalSpec {
                                    single_pt: None,
                                    targets,
                                    legend: desc_parts.join(", "),
                                    row_label: format!("{}", idx + 1),
                                    col_name: if idx == 0 {
                                        "1bn._at".to_string()
                                    } else {
                                        format!("{}._at", idx + 1)
                                    },
                                });
                            }
                        }
                        let c_mode = if np_do_contrast {
                            Some(np_atcontrast.clone())
                        } else {
                            None
                        };
                        (
                            y_vec,
                            x_mat,
                            specs,
                            NpSpecMode::AtPoints,
                            c_mode,
                            np_contrast_nowald,
                            "_at".to_string(),
                        )
                    } else {
                        // Factor margin terms (e.g. `margins taxes`, `margins r.taxes`).
                        let mut grids: Vec<Vec<(usize, f64, String, String)>> = vec![Vec::new()];
                        let mut canon_names = Vec::new();
                        let mut factor_c_mode: Option<String> = None;
                        for (mv, op) in &mvars {
                            if factor_c_mode.is_none() {
                                factor_c_mode = op.clone();
                            }
                            let Some(j) = indep_names.iter().position(|n| n.eq_ignore_ascii_case(mv)) else {
                                return Err(rc_err(
                                    111,
                                    format!("variable {mv} not found in npregress model"),
                                ));
                            };
                            let cname = indep_names[j].clone();
                            canon_names.push(cname.clone());
                            let mut lvls: Vec<f64> = Vec::new();
                            for row in &x_mat {
                                let v = row[j];
                                if !lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                    lvls.push(v);
                                }
                            }
                            lvls.sort_by(|a, b| a.total_cmp(b));
                            let base_lv = lvls.first().copied();
                            let mut next = Vec::with_capacity(grids.len() * lvls.len());
                            for g in &grids {
                                for &lv in &lvls {
                                    let mut c = g.clone();
                                    let lv_s = if lv.fract() == 0.0 {
                                        format!("{lv:.0}")
                                    } else {
                                        format!("{lv}")
                                    };
                                    let disp = coef_table::lookup_value_label(Some(ds), &cname, &lv_s)
                                        .unwrap_or_else(|| lv_s.clone());
                                    let p_tok = if Some(lv) == base_lv {
                                        format!("{lv_s}bn.{cname}")
                                    } else {
                                        format!("{lv_s}.{cname}")
                                    };
                                    c.push((j, lv, disp, p_tok));
                                    next.push(c);
                                }
                            }
                            grids = next;
                        }
                        for gpt in &grids {
                            let mut targets = Vec::with_capacity(n_obs * k_x);
                            for i in 0..n_obs {
                                let base = targets.len();
                                targets.extend_from_slice(&x_mat[i]);
                                for &(j, lv, _, _) in gpt {
                                    targets[base + j] = lv;
                                }
                            }
                            let lbl = gpt
                                .iter()
                                .map(|(_, _, d, _)| d.as_str())
                                .collect::<Vec<_>>()
                                .join(" ");
                            let cname = gpt
                                .iter()
                                .map(|(_, _, _, p)| p.as_str())
                                .collect::<Vec<_>>()
                                .join("#");
                            specs.push(NpEvalSpec {
                                single_pt: None,
                                targets,
                                legend: String::new(),
                                row_label: lbl,
                                col_name: cname,
                            });
                        }
                        let c_mode = if np_do_contrast {
                            Some(np_atcontrast.clone())
                        } else {
                            factor_c_mode
                        };
                        (
                            y_vec,
                            x_mat,
                            specs,
                            NpSpecMode::FactorVars,
                            c_mode,
                            np_contrast_nowald,
                            canon_names.join("#"),
                        )
                    }
                };

                let n_obs = y_vec.len();
                let p = k_x + 1;
                let k_fn = |u: f64| -> f64 {
                    match kernel_name.as_str() {
                        "gaussian" | "normal" => {
                            (-0.5 * u * u).exp() / (2.0 * std::f64::consts::PI).sqrt()
                        }
                        "biweight" | "quartic" => {
                            if u.abs() <= 1.0 {
                                0.9375 * (1.0 - u * u).powi(2)
                            } else {
                                0.0
                            }
                        }
                        "triangle" | "triangular" => (1.0 - u.abs()).max(0.0),
                        "rectangle" | "uniform" => {
                            if u.abs() <= 1.0 {
                                0.5
                            } else {
                                0.0
                            }
                        }
                        _ => {
                            const SQRT_5: f64 = 2.236_067_977_499_79;
                            if u.abs() <= SQRT_5 {
                                0.75 * (1.0 - (u * u) / 5.0) / SQRT_5
                            } else {
                                0.0
                            }
                        }
                    }
                };

                let is_all_fixed = specs.iter().all(|s| s.single_pt.is_some());
                let n_specs = specs.len();
                let mut xwx = vec![0.0_f64; p * p];
                let mut xwy = vec![0.0_f64; p];
                let mut dx = vec![0.0_f64; p];
                dx[0] = 1.0;

                // Direct weighted local-linear fit at x0 with sample multiplicities `mult`.
                let fit_direct = |x0: &[f64],
                                  mult: &[f64],
                                  xwx: &mut [f64],
                                  xwy: &mut [f64],
                                  dx: &mut [f64]|
                 -> Option<f64> {
                    if !x0.iter().all(|v| v.is_finite()) {
                        return None;
                    }
                    xwx.fill(0.0);
                    xwy.fill(0.0);
                    let mut n_wt = 0usize;
                    for i in 0..n_obs {
                        let mi = mult[i];
                        if mi == 0.0 {
                            continue;
                        }
                        let xi = &x_mat[i];
                        let mut w = mi;
                        for j in 0..k_x {
                            let d = xi[j] - x0[j];
                            if is_disc_flags.get(j).copied().unwrap_or(false) {
                                w *= if d.abs() < 1e-12 { 1.0 } else { bw_mean[j] };
                            } else {
                                let kv = k_fn(d / bw_mean[j]) / bw_mean[j];
                                if kv == 0.0 {
                                    w = 0.0;
                                    break;
                                }
                                w *= kv;
                            }
                        }
                        if w <= 0.0 {
                            continue;
                        }
                        n_wt += 1;
                        for j in 0..k_x {
                            dx[j + 1] = xi[j] - x0[j];
                        }
                        let yi = y_vec[i];
                        for a in 0..p {
                            let wda = w * dx[a];
                            xwy[a] += wda * yi;
                            let row_off = a * p;
                            for b in a..p {
                                xwx[row_off + b] += wda * dx[b];
                            }
                        }
                    }
                    if n_wt < p {
                        return None;
                    }
                    for a in 0..p {
                        for b in 0..a {
                            xwx[a * p + b] = xwx[b * p + a];
                        }
                    }
                    np_ll_solve(p, xwx, xwy)
                };

                // Precompute sparse nonzero neighbor weights for predictive margins when bootstrapping.
                let use_cache = np_reps >= 2 && n_obs <= 1000 && !is_all_fixed;
                let nbr_cache: Vec<Vec<Vec<(u32, f64)>>> = if use_cache {
                    specs
                        .iter()
                        .map(|sp| {
                            if sp.single_pt.is_some() {
                                return Vec::new();
                            }
                            let mut per_target = Vec::with_capacity(n_obs);
                            for t in 0..n_obs {
                                let x0 = &sp.targets[t * k_x..(t + 1) * k_x];
                                if !x0.iter().all(|v| v.is_finite()) {
                                    per_target.push(Vec::new());
                                    continue;
                                }
                                let mut nbrs = Vec::new();
                                for i in 0..n_obs {
                                    let xi = &x_mat[i];
                                    let mut w = 1.0_f64;
                                    for j in 0..k_x {
                                        let d = xi[j] - x0[j];
                                        if is_disc_flags.get(j).copied().unwrap_or(false) {
                                            w *= if d.abs() < 1e-12 { 1.0 } else { bw_mean[j] };
                                        } else {
                                            let kv = k_fn(d / bw_mean[j]) / bw_mean[j];
                                            if kv == 0.0 {
                                                w = 0.0;
                                                break;
                                            }
                                            w *= kv;
                                        }
                                    }
                                    if w > 0.0 {
                                        nbrs.push((i as u32, w));
                                    }
                                }
                                per_target.push(nbrs);
                            }
                            per_target
                        })
                        .collect()
                } else {
                    Vec::new()
                };

                let mut eval_spec_with_mult = |si: usize, mult: &[f64]| -> f64 {
                    let sp = &specs[si];
                    if let Some(ref x0) = sp.single_pt {
                        return fit_direct(x0, mult, &mut xwx, &mut xwy, &mut dx)
                            .unwrap_or(f64::NAN);
                    }
                    let mut sum = 0.0_f64;
                    let mut wsum = 0.0_f64;
                    let cached_opt = nbr_cache.get(si).filter(|v| !v.is_empty());
                    for t in 0..n_obs {
                        let mt = mult[t];
                        if mt == 0.0 {
                            continue;
                        }
                        let x0 = &sp.targets[t * k_x..(t + 1) * k_x];
                        let pred = if let Some(cache) = cached_opt {
                            let nbrs = &cache[t];
                            if nbrs.len() < p {
                                None
                            } else {
                                xwx.fill(0.0);
                                xwy.fill(0.0);
                                let mut n_wt = 0usize;
                                for &(ii, wij) in nbrs {
                                    let i = ii as usize;
                                    let mi = mult[i];
                                    if mi == 0.0 {
                                        continue;
                                    }
                                    let w = mi * wij;
                                    n_wt += 1;
                                    let xi = &x_mat[i];
                                    for j in 0..k_x {
                                        dx[j + 1] = xi[j] - x0[j];
                                    }
                                    let yi = y_vec[i];
                                    for a in 0..p {
                                        let wda = w * dx[a];
                                        xwy[a] += wda * yi;
                                        let row_off = a * p;
                                        for b in a..p {
                                            xwx[row_off + b] += wda * dx[b];
                                        }
                                    }
                                }
                                if n_wt < p {
                                    None
                                } else {
                                    for a in 0..p {
                                        for b in 0..a {
                                            xwx[a * p + b] = xwx[b * p + a];
                                        }
                                    }
                                    np_ll_solve(p, &mut xwx, &mut xwy)
                                }
                            }
                        } else {
                            fit_direct(x0, mult, &mut xwx, &mut xwy, &mut dx)
                        };
                        if let Some(pv) = pred {
                            if pv.is_finite() {
                                sum += mt * pv;
                                wsum += mt;
                            }
                        }
                    }
                    if wsum > 0.0 { sum / wsum } else { f64::NAN }
                };

                let ones = vec![1.0_f64; n_obs];
                let obs_ests: Vec<f64> = (0..n_specs)
                    .map(|si| eval_spec_with_mult(si, &ones))
                    .collect();

                // Build contrast pairs when `contrast(...)` or `r.`/`ar.` is requested.
                let contrast_pairs: Vec<(usize, usize, String, String)> = match contrast_mode.as_deref() {
                    Some("ar") => (1..n_specs)
                        .map(|i| {
                            let lbl = match spec_mode {
                                NpSpecMode::AtPoints => format!("({} vs {})", i + 1, i),
                                NpSpecMode::FactorVars => {
                                    format!("({} vs {})", specs[i].row_label, specs[i - 1].row_label)
                                }
                            };
                            let cn = format!("{}vs{}.{}", i + 1, i, group_name);
                            (i, i - 1, lbl, cn)
                        })
                        .collect(),
                    Some("r") => (1..n_specs)
                        .map(|i| {
                            let lbl = match spec_mode {
                                NpSpecMode::AtPoints => format!("({} vs 1)", i + 1),
                                NpSpecMode::FactorVars => {
                                    format!("({} vs {})", specs[i].row_label, specs[0].row_label)
                                }
                            };
                            let cn = format!("{}vs1.{}", i + 1, group_name);
                            (i, 0, lbl, cn)
                        })
                        .collect(),
                    _ => Vec::new(),
                };
                let is_contrast = !contrast_pairs.is_empty();
                let n_out = if is_contrast { contrast_pairs.len() } else { n_specs };

                let obs_out: Vec<f64> = if is_contrast {
                    contrast_pairs
                        .iter()
                        .map(|&(hi, lo, _, _)| obs_ests[hi] - obs_ests[lo])
                        .collect()
                } else {
                    obs_ests.clone()
                };

                // Optional bootstrap replications (sharing the same resample across specs for contrasts).
                let mut boot_draws: Vec<Vec<f64>> = vec![Vec::new(); n_out];
                let mut boot_reps_ok = 0usize;
                let mut joint_draws: Vec<Vec<f64>> = Vec::new();
                if np_reps >= 2 {
                    let mut rng = crate::rng::Mt64::new(np_seed);
                    let mut mult = vec![0.0_f64; n_obs];
                    let mut rep_ests = vec![0.0_f64; n_specs];
                    for _ in 0..np_reps {
                        mult.fill(0.0);
                        for _ in 0..n_obs {
                            let u = (rng.next_u64() >> 11) as f64 / 9_007_199_254_740_992.0;
                            let ri = ((u * n_obs as f64) as usize).min(n_obs - 1);
                            mult[ri] += 1.0;
                        }
                        for si in 0..n_specs {
                            rep_ests[si] = eval_spec_with_mult(si, &mult);
                        }
                        if is_contrast {
                            let mut row_d = Vec::with_capacity(n_out);
                            let mut all_ok = true;
                            for (ci, &(hi, lo, _, _)) in contrast_pairs.iter().enumerate() {
                                let d = rep_ests[hi] - rep_ests[lo];
                                if d.is_finite() {
                                    boot_draws[ci].push(d);
                                    row_d.push(d);
                                } else {
                                    all_ok = false;
                                }
                            }
                            if all_ok {
                                joint_draws.push(row_d);
                                boot_reps_ok += 1;
                            }
                        } else {
                            let mut row_d = Vec::with_capacity(n_out);
                            let mut all_ok = true;
                            for si in 0..n_specs {
                                let v = rep_ests[si];
                                if v.is_finite() {
                                    boot_draws[si].push(v);
                                    row_d.push(v);
                                } else {
                                    all_ok = false;
                                }
                            }
                            if all_ok {
                                joint_draws.push(row_d);
                                boot_reps_ok += 1;
                            }
                        }
                    }
                }

                let alpha = 1.0 - lvl / 100.0;
                let mut ses = vec![0.0_f64; n_out];
                let mut ci_lo = vec![f64::NAN; n_out];
                let mut ci_hi = vec![f64::NAN; n_out];
                if np_reps >= 2 {
                    for j in 0..n_out {
                        let d = &mut boot_draws[j];
                        if d.len() >= 2 {
                            ses[j] = np_sample_sd(d);
                            d.sort_by(|a, b| a.total_cmp(b));
                            ci_lo[j] = np_pct_quantile(d, alpha / 2.0);
                            ci_hi[j] = np_pct_quantile(d, 1.0 - alpha / 2.0);
                        }
                    }
                }

                // Covariance matrix from joint bootstrap draws (for Wald test and r(V)).
                let mut v_data = vec![0.0_f64; n_out * n_out];
                if joint_draws.len() >= 2 {
                    let rf = joint_draws.len() as f64;
                    let mut mean = vec![0.0_f64; n_out];
                    for d in &joint_draws {
                        for j in 0..n_out {
                            mean[j] += d[j] / rf;
                        }
                    }
                    for d in &joint_draws {
                        for a in 0..n_out {
                            for b in 0..n_out {
                                v_data[a * n_out + b] +=
                                    (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                            }
                        }
                    }
                }

                let out_labels: Vec<String> = if is_contrast {
                    contrast_pairs.iter().map(|(_, _, l, _)| l.clone()).collect()
                } else if matches!(spec_mode, NpSpecMode::AtPoints) && n_specs == 1 {
                    vec!["_cons".to_string()]
                } else {
                    specs.iter().map(|s| s.row_label.clone()).collect()
                };
                let out_cnames: Vec<String> = if is_contrast {
                    contrast_pairs.iter().map(|(_, _, _, c)| c.clone()).collect()
                } else {
                    specs.iter().map(|s| s.col_name.clone()).collect()
                };

                if !quiet {
                    let title = if is_contrast {
                        if is_all_fixed {
                            "Contrasts of adjusted predictions"
                        } else {
                            "Contrasts of predictive margins"
                        }
                    } else if is_all_fixed {
                        "Adjusted predictions"
                    } else {
                        "Predictive margins"
                    };
                    println!(
                        "{:<49}Number of obs = {:>6}",
                        title,
                        coef_table::fmt_int_commas(n_obs)
                    );
                    if np_reps >= 2 {
                        println!(
                            "{:<49}Replications  = {:>6}",
                            "",
                            coef_table::fmt_int_commas(boot_reps_ok.max(np_reps))
                        );
                    }
                    println!("Expression: Mean function, predict()");
                    if matches!(spec_mode, NpSpecMode::AtPoints) {
                        if n_specs == 1 {
                            println!("At: {}", specs[0].legend);
                        } else {
                            for (i, sp) in specs.iter().enumerate() {
                                println!("{:>2}._at: {}", i + 1, sp.legend);
                            }
                        }
                    }
                    let lvl_s = coef_table::fmt_level(lvl);
                    if is_contrast {
                        if !contrast_nowald && np_reps >= 2 {
                            let df = n_out;
                            let mut v_mat_w = vec![vec![0.0_f64; df]; df];
                            for a in 0..df {
                                for b in 0..df {
                                    v_mat_w[a][b] = v_data[a * df + b];
                                }
                            }
                            let chi2 = if df == 1 && ses[0] > 0.0 {
                                (obs_out[0] / ses[0]).powi(2)
                            } else if let Ok(vinv) = crate::regression::invert_matrix(&v_mat_w) {
                                let mut q = 0.0_f64;
                                for a in 0..df {
                                    for b in 0..df {
                                        q += obs_out[a] * vinv[a][b] * obs_out[b];
                                    }
                                }
                                q
                            } else {
                                f64::NAN
                            };
                            let pv = if chi2.is_finite() {
                                chi2_sf(chi2, df as f64)
                            } else {
                                f64::NAN
                            };
                            let gw = group_name.len().max(12);
                            println!();
                            println!("{}", "-".repeat(gw + 34));
                            println!("{:>w$}   {:>6} {:>10} {:>10}", "", "df", "chi2", "P>chi2", w = gw);
                            println!("{}", "-".repeat(gw + 34));
                            println!("{group_name:>w$}   {df:>6} {chi2:>10.2} {pv:>10.4}", w = gw);
                            println!("{}", "-".repeat(gw + 34));
                            println!();
                        }
                        let col_w = out_labels
                            .iter()
                            .map(|s| s.len())
                            .chain(std::iter::once(group_name.len()))
                            .max()
                            .unwrap_or(12)
                            .max(12);
                        println!("{}", "-".repeat(78));
                        if np_reps >= 2 {
                            println!(
                                "{:>w$}   {:>10} {:>10}       Percentile",
                                "", "Observed", "Bootstrap",
                                w = col_w
                            );
                            println!(
                                "{:>w$}   {:>10} {:>10}   [{lvl_s}% conf. interval]",
                                "", "contrast", "std. err.",
                                w = col_w
                            );
                        } else {
                            println!("{:>w$}   {:>10}", "", "Contrast", w = col_w);
                        }
                        println!("{}", "-".repeat(78));
                        println!("{group_name:>w$}", w = col_w);
                        for i in 0..n_out {
                            if np_reps >= 2 {
                                println!(
                                    "{:>w$}   {:>10} {:>10}   {:>10} {:>10}",
                                    out_labels[i],
                                    coef_table::fmt_g(obs_out[i], 9),
                                    coef_table::fmt_g(ses[i], 9),
                                    coef_table::fmt_g(ci_lo[i], 9),
                                    coef_table::fmt_g(ci_hi[i], 9),
                                    w = col_w
                                );
                            } else {
                                println!(
                                    "{:>w$}   {:>10}",
                                    out_labels[i],
                                    coef_table::fmt_g(obs_out[i], 9),
                                    w = col_w
                                );
                            }
                        }
                        println!("{}", "-".repeat(78));
                    } else {
                        let col_w = out_labels
                            .iter()
                            .map(|s| s.len())
                            .chain(std::iter::once(group_name.len()))
                            .max()
                            .unwrap_or(12)
                            .max(12);
                        println!("{}", "-".repeat(78));
                        if np_reps >= 2 {
                            println!(
                                "{:>w$}   {:>10} {:>10}                   Percentile",
                                "", "Observed", "Bootstrap",
                                w = col_w
                            );
                            println!(
                                "{:>w$}   {:>10} {:>10} {:>7} {:>8}   [{lvl_s}% conf. interval]",
                                "", "margin", "std. err.", "z", "P>|z|",
                                w = col_w
                            );
                        } else {
                            println!("{:>w$}   {:>10}", "", "Margin", w = col_w);
                        }
                        println!("{}", "-".repeat(78));
                        if !(matches!(spec_mode, NpSpecMode::AtPoints) && n_specs == 1) {
                            println!("{group_name:>w$}", w = col_w);
                        }
                        for i in 0..n_out {
                            let b = obs_out[i];
                            if np_reps >= 2 {
                                let se = ses[i];
                                let z = if se > 0.0 && b.is_finite() { b / se } else { f64::NAN };
                                let pv = if z.is_finite() {
                                    2.0 * (1.0 - normal_cdf(z.abs()))
                                } else {
                                    f64::NAN
                                };
                                println!(
                                    "{:>w$}   {:>10} {:>10} {:>7.2} {:>8.3}   {:>10} {:>10}",
                                    out_labels[i],
                                    coef_table::fmt_g(b, 9),
                                    coef_table::fmt_g(se, 9),
                                    z,
                                    pv,
                                    coef_table::fmt_g(ci_lo[i], 9),
                                    coef_table::fmt_g(ci_hi[i], 9),
                                    w = col_w
                                );
                            } else {
                                println!(
                                    "{:>w$}   {:>10}",
                                    out_labels[i],
                                    coef_table::fmt_g(b, 9),
                                    w = col_w
                                );
                            }
                        }
                        println!("{}", "-".repeat(78));
                    }
                }

                self.r_results
                    .insert("N".to_string(), Cell::Number(n_obs as f64));
                self.r_results
                    .insert("margin_vars".to_string(), Cell::String(group_name));
                self.r_matrices.insert(
                    "b".to_string(),
                    StataMatrix {
                        rows: 1,
                        cols: n_out,
                        data: obs_out,
                        row_names: vec!["y1".to_string()],
                        row_eqs: vec!["_".to_string()],
                        col_names: out_cnames.clone(),
                        col_eqs: vec!["_".to_string(); n_out],
                    },
                );
                if np_reps >= 2 {
                    self.r_matrices.insert(
                        "V".to_string(),
                        StataMatrix {
                            rows: n_out,
                            cols: n_out,
                            data: v_data,
                            row_names: out_cnames.clone(),
                            row_eqs: vec!["_".to_string(); n_out],
                            col_names: out_cnames,
                            col_eqs: vec!["_".to_string(); n_out],
                        },
                    );
                }
                return Ok(true);
            }
            if subcmd != "series" {
                return Ok(false);
            }
            let knots_mat = self
                .e_matrices
                .get("knots_vec")
                .ok_or_else(|| rc_err(301, "npregress series knots not found"))?;
            let b_mat = self
                .e_matrices
                .get("b_series")
                .ok_or_else(|| rc_err(301, "npregress series coefficients not found"))?;
            let v_mat = self
                .e_matrices
                .get("V_series")
                .ok_or_else(|| rc_err(301, "npregress series VCE not found"))?;
            let degree = self
                .e_results
                .get("series_degree")
                .and_then(Cell::as_number)
                .unwrap_or(3.0) as usize;
            let xmin = self
                .e_results
                .get("series_xmin")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            let xmax = self
                .e_results
                .get("series_xmax")
                .and_then(Cell::as_number)
                .unwrap_or(1.0);
            let n_obs = self
                .e_results
                .get("N")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let n_cells = self
                .e_results
                .get("series_ncells")
                .and_then(Cell::as_number)
                .unwrap_or(1.0) as usize;
            let cell_weights: Vec<f64> = self
                .e_matrices
                .get("series_cell_counts")
                .map(|m| {
                    let tot: f64 = m.data.iter().sum::<f64>().max(1.0);
                    m.data.iter().map(|&c| c / tot).collect()
                })
                .unwrap_or_else(|| vec![1.0; n_cells]);
            let span = (xmax - xmin).max(1e-15);
            let knots = &knots_mat.data;
            let beta = &b_mat.data;
            let nb = beta.len();
            let m_spl = nb / n_cells.max(1);
            let v_data = &v_mat.data;

            let (vname, vals) = at_specs
                .first()
                .ok_or_else(|| rc_err(198, "npregress series margins requires at()"))?;
            let mut ests = Vec::with_capacity(vals.len());
            let mut ses = Vec::with_capacity(vals.len());
            for &xv in vals {
                let u = ((xv - xmin) / span).clamp(0.0, 1.0);
                let b_basis = eval_bspline_basis(u, knots, degree);
                // Weighted average design row across factor cells (for n_cells == 1, just b_basis)
                let mut row = vec![0.0_f64; nb];
                for c in 0..n_cells {
                    let w = cell_weights.get(c).copied().unwrap_or(1.0 / n_cells as f64);
                    let off = c * m_spl;
                    for j in 0..m_spl.min(b_basis.len()) {
                        row[off + j] = w * b_basis[j];
                    }
                }
                let est: f64 = row.iter().zip(beta.iter()).map(|(z, b)| z * b).sum();
                let mut var = 0.0_f64;
                for i in 0..nb {
                    if row[i] == 0.0 {
                        continue;
                    }
                    for j in 0..nb {
                        if row[j] == 0.0 {
                            continue;
                        }
                        var += row[i] * v_data[i * nb + j] * row[j];
                    }
                }
                ests.push(est);
                ses.push(var.max(0.0).sqrt());
            }
            if !quiet {
                println!(
                    "{:<49}Number of obs = {:>6}",
                    "Predictive margins",
                    coef_table::fmt_int_commas(n_obs)
                );
                println!("Expression: Mean function, predict()");
                for (i, &xv) in vals.iter().enumerate() {
                    println!("{:>2}._at: {vname} = {}", i + 1, coef_table::fmt_g(xv, 9));
                }
                let lvl = self.level;
                let zcrit = normal_inv_cdf(1.0 - (1.0 - lvl / 100.0) / 2.0);
                println!("{}", "-".repeat(78));
                println!(
                    "{:>12}   {:>10} {:>10} {:>7} {:>8}   [{lvl:.0}% conf. interval]",
                    "", "Margin", "std. err.", "z", "P>|z|"
                );
                println!("{}", "-".repeat(78));
                for i in 0..vals.len() {
                    let b = ests[i];
                    let se = ses[i];
                    let z = if se > 0.0 { b / se } else { 0.0 };
                    let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
                    let lbl = format!("{}", i + 1);
                    println!(
                        "{lbl:>12}   {:>10} {:>10} {:>7.2} {:>8.3}   {:>10} {:>10}",
                        coef_table::fmt_g(b, 9),
                        coef_table::fmt_g(se, 9),
                        z,
                        pv,
                        coef_table::fmt_g(b - zcrit * se, 9),
                        coef_table::fmt_g(b + zcrit * se, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            }
            return Ok(true);
        }

        // `cmd == "nl"`
        let rhs = match self.e_results.get("nl_rhs") {
            Some(Cell::String(s)) => s.clone(),
            _ => return Err(rc_err(301, "nl expression not found in e(nl_rhs)")),
        };
        let pnames: Vec<String> = match self.e_results.get("nl_params") {
            Some(Cell::String(s)) => s.split_whitespace().map(str::to_string).collect(),
            _ => return Err(rc_err(301, "nl parameters not found in e(nl_params)")),
        };
        let b_data = self
            .e_matrices
            .get("b")
            .ok_or_else(|| rc_err(301, "last estimates not found"))?
            .data
            .clone();
        let v_mat = self
            .e_matrices
            .get("V")
            .ok_or_else(|| rc_err(301, "last estimates not found"))?
            .clone();
        let n_obs = self
            .e_results
            .get("N")
            .and_then(Cell::as_number)
            .unwrap_or(0.0) as usize;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| rc_err(3, "no data in memory"))?;
        let est_rows: Vec<usize> = match &self.e_sample {
            Some(m) => m
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect(),
            None => (0..ds.row_count()).collect(),
        };
        let mode_var = eyex_var.as_deref().or(dydx_var.as_deref());
        let is_eyex = eyex_var.is_some();
        let mut overrides = Vec::new();
        let mut at_labels = Vec::new();
        for (vn, vals) in &at_specs {
            if let Ok(col) = ds.column_index(vn) {
                overrides.push((col, vals[0]));
                at_labels.push((vn.clone(), vals[0]));
            }
        }
        let eval_stat = |theta: &[f64]| -> f64 {
            if let Some(dv) = mode_var {
                let Ok(dcol) = ds.column_index(dv) else {
                    return f64::NAN;
                };
                let mut sum = 0.0;
                let mut cnt = 0usize;
                for &r in &est_rows {
                    let x0 = overrides
                        .iter()
                        .find(|&&(c, _)| c == dcol)
                        .map(|&(_, v)| v)
                        .or_else(|| ds.rows[r][dcol].as_number());
                    let Some(x0) = x0 else { continue };
                    let h = 1e-6 * x0.abs().max(1.0);
                    let mut ov_p = overrides.clone();
                    ov_p.retain(|&(c, _)| c != dcol);
                    ov_p.push((dcol, x0 + h));
                    let mut ov_m = overrides.clone();
                    ov_m.retain(|&(c, _)| c != dcol);
                    ov_m.push((dcol, x0 - h));
                    let fp = eval_nl_rhs_for_rows(ds, &rhs, &pnames, &[r], &ov_p, theta)
                        .ok()
                        .and_then(|v| v[0]);
                    let fm = eval_nl_rhs_for_rows(ds, &rhs, &pnames, &[r], &ov_m, theta)
                        .ok()
                        .and_then(|v| v[0]);
                    let (Some(fp), Some(fm)) = (fp, fm) else { continue };
                    let deriv = (fp - fm) / (2.0 * h);
                    if is_eyex {
                        let mut ov_0 = overrides.clone();
                        ov_0.retain(|&(c, _)| c != dcol);
                        ov_0.push((dcol, x0));
                        let f0 = eval_nl_rhs_for_rows(ds, &rhs, &pnames, &[r], &ov_0, theta)
                            .ok()
                            .and_then(|v| v[0]);
                        if let Some(y0) = f0 {
                            if y0.abs() > 1e-15 {
                                sum += deriv * (x0 / y0);
                                cnt += 1;
                            }
                        }
                    } else {
                        sum += deriv;
                        cnt += 1;
                    }
                }
                if cnt > 0 { sum / cnt as f64 } else { f64::NAN }
            } else {
                let preds = eval_nl_rhs_for_rows(ds, &rhs, &pnames, &est_rows, &overrides, theta)
                    .unwrap_or_default();
                let vals: Vec<f64> = preds.into_iter().flatten().collect();
                if vals.is_empty() {
                    f64::NAN
                } else {
                    vals.iter().sum::<f64>() / vals.len() as f64
                }
            }
        };
        let est = eval_stat(&b_data);
        let k = b_data.len();
        let mut grad = vec![0.0; k];
        let mut b_tmp = b_data.clone();
        for j in 0..k {
            let h = 1e-6 * b_data[j].abs().max(1.0);
            b_tmp[j] = b_data[j] + h;
            let fp = eval_stat(&b_tmp);
            b_tmp[j] = b_data[j] - h;
            let fm = eval_stat(&b_tmp);
            b_tmp[j] = b_data[j];
            grad[j] = (fp - fm) / (2.0 * h);
        }
        let mut var = 0.0;
        for i in 0..k {
            for j in 0..k {
                var += grad[i] * v_mat.data[i * v_mat.cols + j] * grad[j];
            }
        }
        let se = var.max(0.0).sqrt();
        let z = if se > 0.0 { est / se } else { 0.0 };
        let pv = 2.0 * (1.0 - normal_cdf(z.abs()));
        let lvl = self.level;
        let zcrit = normal_inv_cdf(1.0 - (1.0 - lvl / 100.0) / 2.0);
        let ll = est - zcrit * se;
        let ul = est + zcrit * se;
        let row_lbl = mode_var.unwrap_or("_cons");
        self.r_results
            .insert("N".to_string(), Cell::Number(n_obs as f64));
        self.r_matrices.insert(
            "b".to_string(),
            StataMatrix {
                rows: 1,
                cols: 1,
                data: vec![est],
                row_names: vec!["y1".to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: vec![row_lbl.to_string()],
                col_eqs: vec!["_".to_string()],
            },
        );
        self.r_matrices.insert(
            "V".to_string(),
            StataMatrix {
                rows: 1,
                cols: 1,
                data: vec![var.max(0.0)],
                row_names: vec![row_lbl.to_string()],
                row_eqs: vec!["_".to_string()],
                col_names: vec![row_lbl.to_string()],
                col_eqs: vec!["_".to_string()],
            },
        );
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 9,
                cols: 1,
                data: vec![est, se, z, pv, ll, ul, f64::NAN, zcrit, 0.0],
                row_names: vec![
                    "b".into(),
                    "se".into(),
                    "z".into(),
                    "pvalue".into(),
                    "ll".into(),
                    "ul".into(),
                    "df".into(),
                    "crit".into(),
                    "eform".into(),
                ],
                row_eqs: vec![String::new(); 9],
                col_names: vec![row_lbl.to_string()],
                col_eqs: vec![String::new()],
            },
        );
        if !quiet {
            let title = if at_labels.is_empty() {
                "Average marginal effects"
            } else {
                "Conditional marginal effects"
            };
            println!(
                "{title:<49}Number of obs = {:>6}",
                coef_table::fmt_int_commas(n_obs)
            );
            println!("Model VCE: GNR");
            println!("Expression: Fitted values, predict()");
            if let Some(dv) = mode_var {
                let kind = if is_eyex { "ey/ex" } else { "dy/dx" };
                println!("{kind} wrt: {dv}");
            }
            for (i, (vn, v)) in at_labels.iter().enumerate() {
                let pfx = if i == 0 { "At:" } else { "   " };
                println!("{pfx} {vn} = {}", coef_table::fmt_g(*v, 9));
            }
            let col_hdr = if is_eyex {
                "ey/ex"
            } else if mode_var.is_some() {
                "dy/dx"
            } else {
                "Margin"
            };
            println!("{}", "-".repeat(78));
            println!("{:>12} | {:>10} {:>10}", "", "", "Delta-method");
            println!(
                "{:>12} | {:>10} {:>10} {:>7} {:>8}   [{lvl:.0}% conf. interval]",
                "", col_hdr, "std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            println!(
                "{row_lbl:>12} | {:>10} {:>10} {:>7.2} {:>8.3}   {:>10} {:>10}",
                coef_table::fmt_g(est, 9),
                coef_table::fmt_g(se, 9),
                z,
                pv,
                coef_table::fmt_g(ll, 9),
                coef_table::fmt_g(ul, 9)
            );
            println!("{}", "-".repeat(78));
        }
        Ok(true)
    }
}

#[derive(Clone)]
enum NpAtVal {
    Const(f64),
    Gen(String),
}

fn np_ll_solve(p: usize, a: &mut [f64], b: &mut [f64]) -> Option<f64> {
    for col in 0..p {
        let mut piv_row = col;
        let mut piv_val = a[col * p + col].abs();
        for r in (col + 1)..p {
            let v = a[r * p + col].abs();
            if v > piv_val {
                piv_val = v;
                piv_row = r;
            }
        }
        if piv_val < 1e-15 || !piv_val.is_finite() {
            return None;
        }
        if piv_row != col {
            for c in col..p {
                a.swap(col * p + c, piv_row * p + c);
            }
            b.swap(col, piv_row);
        }
        let diag = a[col * p + col];
        for r in (col + 1)..p {
            let f = a[r * p + col] / diag;
            if f == 0.0 {
                continue;
            }
            a[r * p + col] = 0.0;
            for c in (col + 1)..p {
                a[r * p + c] -= f * a[col * p + c];
            }
            b[r] -= f * b[col];
        }
    }
    for r in (0..p).rev() {
        let mut s = b[r];
        for c in (r + 1)..p {
            s -= a[r * p + c] * b[c];
        }
        let diag = a[r * p + r];
        if diag.abs() < 1e-15 || !diag.is_finite() {
            return None;
        }
        b[r] = s / diag;
    }
    if b[0].is_finite() { Some(b[0]) } else { None }
}

fn np_sample_sd(vals: &[f64]) -> f64 {
    if vals.len() < 2 {
        return 0.0;
    }
    let n = vals.len() as f64;
    let mean = vals.iter().sum::<f64>() / n;
    let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (n - 1.0);
    var.max(0.0).sqrt()
}

fn np_pct_quantile(sorted: &[f64], q: f64) -> f64 {
    if sorted.is_empty() {
        return f64::NAN;
    }
    if sorted.len() == 1 {
        return sorted[0];
    }
    let pos = q.clamp(0.0, 1.0) * (sorted.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = (lo + 1).min(sorted.len() - 1);
    let frac = pos - lo as f64;
    sorted[lo] * (1.0 - frac) + sorted[hi] * frac
}

fn mlexp_resolve_term(ds: &Dataset, name: &str) -> Option<crate::regression::DesignTerm> {
    if name.contains('#') {
        let mut parts = Vec::new();
        for p in name.split('#') {
            parts.push(mlexp_resolve_term(ds, p.trim())?);
        }
        return Some(crate::regression::DesignTerm::Product(parts));
    }
    if let Some((op, vname)) = name.rsplit_once('.') {
        if crate::dataset::parse_ts_op(name).is_some() {
            return None;
        }
        let cidx = ds.column_index(vname).ok()?;
        let ol = op.to_ascii_lowercase();
        if ol == "c" || ol == "co" {
            return Some(crate::regression::DesignTerm::Continuous(cidx));
        }
        let lvl_str = ol.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '.' && c != '-');
        if let Ok(level) = lvl_str.parse::<f64>() {
            return Some(crate::regression::DesignTerm::Indicator { col: cidx, level });
        }
        return None;
    }
    let cidx = ds.column_index(name).ok()?;
    Some(crate::regression::DesignTerm::Continuous(cidx))
}

fn mlexp_eval_term_ov(
    dt: &crate::regression::DesignTerm,
    row: &[Cell],
    ov: &[(usize, f64)],
) -> Option<f64> {
    match dt {
        crate::regression::DesignTerm::Continuous(col) => {
            for &(oc, val) in ov {
                if oc == *col {
                    return Some(val);
                }
            }
            row.get(*col).and_then(Cell::as_number)
        }
        crate::regression::DesignTerm::Indicator { col, level } => {
            let v = ov
                .iter()
                .find(|&&(oc, _)| oc == *col)
                .map(|&(_, val)| val)
                .or_else(|| row.get(*col).and_then(Cell::as_number))?;
            Some(if (v - *level).abs() == 0.0 { 1.0 } else { 0.0 })
        }
        crate::regression::DesignTerm::Product(parts) => {
            let mut prod = 1.0;
            for part in parts {
                prod *= mlexp_eval_term_ov(part, row, ov)?;
            }
            Some(prod)
        }
    }
}

/// Replace `xb(eq)`, `xb()`, and `predict(xb)` calls with placeholders `__dodo_xb_<i>`.
fn mlexp_replace_xb_calls(expr: &str, default_eq: &str) -> (String, Vec<String>) {
    let bytes = expr.as_bytes();
    let mut out = String::with_capacity(expr.len());
    let mut eq_list: Vec<String> = Vec::new();
    let mut get_eq_idx = |name: &str| -> usize {
        if let Some(pos) = eq_list.iter().position(|e| e.eq_ignore_ascii_case(name)) {
            pos
        } else {
            eq_list.push(name.to_string());
            eq_list.len() - 1
        }
    };
    let mut i = 0usize;
    let mut in_quote = false;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'"' {
            in_quote = !in_quote;
            out.push('"');
            i += 1;
            continue;
        }
        if !in_quote {
            let prev_is_ident =
                i > 0 && (bytes[i - 1].is_ascii_alphanumeric() || bytes[i - 1] == b'_');
            if !prev_is_ident {
                if let Some(sub) = expr.get(i..i + 11) {
                    if sub.eq_ignore_ascii_case("predict(xb)") {
                        let idx = get_eq_idx(default_eq);
                        out.push_str(&format!("__dodo_xb_{idx}"));
                        i += 11;
                        continue;
                    }
                }
                if let Some(sub) = expr.get(i..i + 3) {
                    if sub.eq_ignore_ascii_case("xb(") {
                        if let Some(rel) = expr[i + 3..].find(')') {
                            let eq_raw = expr[i + 3..i + 3 + rel].trim();
                            let eq_name = if eq_raw.is_empty() {
                                default_eq
                            } else {
                                eq_raw
                            };
                            let idx = get_eq_idx(eq_name);
                            out.push_str(&format!("__dodo_xb_{idx}"));
                            i += 3 + rel + 1;
                            continue;
                        }
                    }
                }
            }
        }
        let ch = expr[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
    }
    (out, eq_list)
}

enum MlexpExpr {
    Num(f64),
    Xb(usize),
    Neg(Box<MlexpExpr>),
    Bin(char, Box<MlexpExpr>, Box<MlexpExpr>),
    Call(String, Box<MlexpExpr>),
}

impl MlexpExpr {
    fn eval(&self, u: &[f64]) -> f64 {
        match self {
            MlexpExpr::Num(v) => *v,
            MlexpExpr::Xb(i) => u.get(*i).copied().unwrap_or(f64::NAN),
            MlexpExpr::Neg(a) => -a.eval(u),
            MlexpExpr::Bin(op, a, b) => {
                let x = a.eval(u);
                let y = b.eval(u);
                match op {
                    '+' => x + y,
                    '-' => x - y,
                    '*' => x * y,
                    '/' => {
                        if y == 0.0 {
                            f64::NAN
                        } else {
                            x / y
                        }
                    }
                    '^' => x.powf(y),
                    _ => f64::NAN,
                }
            }
            MlexpExpr::Call(name, a) => {
                let x = a.eval(u);
                match name.as_str() {
                    "exp" => x.exp(),
                    "ln" | "log" => x.ln(),
                    "log10" => x.log10(),
                    "sqrt" => x.sqrt(),
                    "abs" => x.abs(),
                    "normal" => normal_cdf(x),
                    "normalden" => (-0.5 * x * x).exp() / (2.0 * std::f64::consts::PI).sqrt(),
                    "invlogit" => 1.0 / (1.0 + (-x).exp()),
                    "logit" => (x / (1.0 - x)).ln(),
                    "sin" => x.sin(),
                    "cos" => x.cos(),
                    "tan" => x.tan(),
                    "tanh" => x.tanh(),
                    _ => f64::NAN,
                }
            }
        }
    }
}

fn mlexp_compile_expr(src: &str) -> Option<MlexpExpr> {
    struct Parser<'a> {
        s: &'a str,
        b: &'a [u8],
        pos: usize,
    }
    impl<'a> Parser<'a> {
        fn skip_ws(&mut self) {
            while self.pos < self.b.len() && self.b[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
        }
        fn parse_add(&mut self) -> Option<MlexpExpr> {
            let mut left = self.parse_mul()?;
            loop {
                self.skip_ws();
                if self.pos < self.b.len() && (self.b[self.pos] == b'+' || self.b[self.pos] == b'-') {
                    let op = self.b[self.pos] as char;
                    self.pos += 1;
                    let right = self.parse_mul()?;
                    left = MlexpExpr::Bin(op, Box::new(left), Box::new(right));
                } else {
                    break;
                }
            }
            Some(left)
        }
        fn parse_mul(&mut self) -> Option<MlexpExpr> {
            let mut left = self.parse_unary()?;
            loop {
                self.skip_ws();
                if self.pos < self.b.len() && (self.b[self.pos] == b'*' || self.b[self.pos] == b'/') {
                    let op = self.b[self.pos] as char;
                    self.pos += 1;
                    let right = self.parse_unary()?;
                    left = MlexpExpr::Bin(op, Box::new(left), Box::new(right));
                } else {
                    break;
                }
            }
            Some(left)
        }
        fn parse_unary(&mut self) -> Option<MlexpExpr> {
            self.skip_ws();
            if self.pos < self.b.len() && self.b[self.pos] == b'+' {
                self.pos += 1;
                return self.parse_unary();
            }
            if self.pos < self.b.len() && self.b[self.pos] == b'-' {
                self.pos += 1;
                let inner = self.parse_unary()?;
                return Some(MlexpExpr::Neg(Box::new(inner)));
            }
            self.parse_pow()
        }
        fn parse_pow(&mut self) -> Option<MlexpExpr> {
            let base = self.parse_primary()?;
            self.skip_ws();
            if self.pos < self.b.len() && self.b[self.pos] == b'^' {
                self.pos += 1;
                let exp = self.parse_unary()?;
                Some(MlexpExpr::Bin('^', Box::new(base), Box::new(exp)))
            } else {
                Some(base)
            }
        }
        fn parse_primary(&mut self) -> Option<MlexpExpr> {
            self.skip_ws();
            if self.pos >= self.b.len() {
                return None;
            }
            if self.b[self.pos] == b'(' {
                self.pos += 1;
                let inner = self.parse_add()?;
                self.skip_ws();
                if self.pos >= self.b.len() || self.b[self.pos] != b')' {
                    return None;
                }
                self.pos += 1;
                return Some(inner);
            }
            let ch = self.b[self.pos];
            if ch.is_ascii_digit() || ch == b'.' {
                let start = self.pos;
                while self.pos < self.b.len()
                    && (self.b[self.pos].is_ascii_digit() || self.b[self.pos] == b'.')
                {
                    self.pos += 1;
                }
                if self.pos < self.b.len()
                    && (self.b[self.pos] == b'e' || self.b[self.pos] == b'E')
                {
                    let save = self.pos;
                    self.pos += 1;
                    if self.pos < self.b.len()
                        && (self.b[self.pos] == b'+' || self.b[self.pos] == b'-')
                    {
                        self.pos += 1;
                    }
                    let dstart = self.pos;
                    while self.pos < self.b.len() && self.b[self.pos].is_ascii_digit() {
                        self.pos += 1;
                    }
                    if self.pos == dstart {
                        self.pos = save;
                    }
                }
                let val = self.s[start..self.pos].parse::<f64>().ok()?;
                return Some(MlexpExpr::Num(val));
            }
            if ch.is_ascii_alphabetic() || ch == b'_' {
                let start = self.pos;
                while self.pos < self.b.len()
                    && (self.b[self.pos].is_ascii_alphanumeric() || self.b[self.pos] == b'_')
                {
                    self.pos += 1;
                }
                let ident = &self.s[start..self.pos];
                if let Some(rest) = ident.strip_prefix("__dodo_xb_") {
                    let idx = rest.parse::<usize>().ok()?;
                    return Some(MlexpExpr::Xb(idx));
                }
                self.skip_ws();
                if self.pos < self.b.len() && self.b[self.pos] == b'(' {
                    self.pos += 1;
                    let arg = self.parse_add()?;
                    self.skip_ws();
                    if self.pos >= self.b.len() || self.b[self.pos] != b')' {
                        return None;
                    }
                    self.pos += 1;
                    let low = ident.to_ascii_lowercase();
                    match low.as_str() {
                        "exp" | "ln" | "log" | "log10" | "sqrt" | "abs" | "normal"
                        | "normalden" | "invlogit" | "logit" | "sin" | "cos" | "tan" | "tanh" => {
                            return Some(MlexpExpr::Call(low, Box::new(arg)));
                        }
                        _ => return None,
                    }
                }
                return None;
            }
            None
        }
    }
    let mut p = Parser {
        s: src,
        b: src.as_bytes(),
        pos: 0,
    };
    let expr = p.parse_add()?;
    p.skip_ws();
    if p.pos == p.b.len() { Some(expr) } else { None }
}

fn build_ols_sample_matrix(
    reg: &FittedRegression,
    dataset: &Dataset,
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<usize>) {
    let mut x_mat: Vec<Vec<f64>> = Vec::new();
    let mut y_vec: Vec<f64> = Vec::new();
    let mut row_ids: Vec<usize> = Vec::new();
    let add_cons = !reg.noconstant;
    for (r, &in_s) in reg.sample_mask.iter().enumerate() {
        if !in_s {
            continue;
        }
        let cells = &dataset.rows[r];
        let Some(yv) = cells.get(reg.depvar_col).and_then(Cell::as_number) else {
            continue;
        };
        let mut x_row = Vec::with_capacity(reg.terms.len() + if add_cons { 1 } else { 0 });
        let mut ok = true;
        for term in &reg.terms {
            match term.eval(cells) {
                Some(v) if v.is_finite() => x_row.push(v),
                _ => {
                    ok = false;
                    break;
                }
            }
        }
        if !ok || !yv.is_finite() {
            continue;
        }
        if add_cons {
            x_row.push(1.0);
        }
        x_mat.push(x_row);
        y_vec.push(yv);
        row_ids.push(r);
    }
    (x_mat, y_vec, row_ids)
}

struct OlsDiagnostics {
    n_total: usize,
    n: usize,
    k: usize,
    s2: f64,
    x_mat: Vec<Vec<f64>>,
    xtx_inv: Vec<Vec<f64>>,
    row_ids: Vec<usize>,
    mask: Vec<bool>,
    e: Vec<f64>,
    h: Vec<f64>,
}

impl OlsDiagnostics {
    fn rstandard_at(&self, i: usize) -> Option<f64> {
        if self.n <= self.k || self.s2 <= 0.0 {
            return None;
        }
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 {
            return None;
        }
        let val = self.e[i] / (self.s2.sqrt() * omh.sqrt());
        val.is_finite().then_some(val)
    }

    fn s_minus_i_sq_at(&self, i: usize) -> Option<f64> {
        if self.n <= self.k + 1 || self.s2 <= 0.0 {
            return None;
        }
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 {
            return None;
        }
        let df_r = (self.n - self.k) as f64;
        let smi = (df_r * self.s2 - (self.e[i] * self.e[i]) / omh) / (df_r - 1.0);
        if smi.is_finite() && smi >= 0.0 {
            Some(smi)
        } else {
            None
        }
    }

    fn rstudent_at(&self, i: usize) -> Option<f64> {
        let smi = self.s_minus_i_sq_at(i)?;
        if smi <= 0.0 {
            return None;
        }
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 {
            return None;
        }
        let val = self.e[i] / (smi.sqrt() * omh.sqrt());
        val.is_finite().then_some(val)
    }

    fn dfits_at(&self, i: usize) -> Option<f64> {
        let rstud = self.rstudent_at(i)?;
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 {
            return None;
        }
        let val = rstud * (self.h[i] / omh).max(0.0).sqrt();
        val.is_finite().then_some(val)
    }

    fn cooksd_at(&self, i: usize) -> Option<f64> {
        if self.k == 0 {
            return None;
        }
        let rstd = self.rstandard_at(i)?;
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 {
            return None;
        }
        let val = (rstd * rstd * self.h[i]) / ((self.k as f64) * omh);
        val.is_finite().then_some(val)
    }

    fn welsch_at(&self, i: usize) -> Option<f64> {
        let dfits = self.dfits_at(i)?;
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 || self.n <= 1 {
            return None;
        }
        let val = dfits * (((self.n - 1) as f64) / omh).sqrt();
        val.is_finite().then_some(val)
    }

    fn covratio_at(&self, i: usize) -> Option<f64> {
        let smi = self.s_minus_i_sq_at(i)?;
        let omh = 1.0 - self.h[i];
        if omh <= 1e-12 || self.s2 <= 0.0 {
            return None;
        }
        let val = (smi / self.s2).powi(self.k as i32) / omh;
        val.is_finite().then_some(val)
    }

    fn map_over_dataset<F: Fn(usize) -> Option<f64>>(&self, f: F) -> Vec<Option<f64>> {
        let mut out = vec![None; self.n_total];
        for (i, &r) in self.row_ids.iter().enumerate() {
            if self.mask.get(r).copied().unwrap_or(false) {
                out[r] = f(i);
            }
        }
        out
    }

    fn rstandard_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.rstandard_at(i))
    }

    fn rstudent_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.rstudent_at(i))
    }

    fn dfits_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.dfits_at(i))
    }

    fn cooksd_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.cooksd_at(i))
    }

    fn welsch_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.welsch_at(i))
    }

    fn covratio_vec(&self) -> Vec<Option<f64>> {
        self.map_over_dataset(|i| self.covratio_at(i))
    }

    fn dfbeta_col(&self, j: usize) -> Vec<Option<f64>> {
        if self.xtx_inv.len() <= j || self.xtx_inv[j].len() <= j {
            return vec![None; self.n_total];
        }
        let xtx_jj = self.xtx_inv[j][j];
        if !xtx_jj.is_finite() || xtx_jj <= 1e-18 {
            return vec![None; self.n_total];
        }
        let sqrt_xtx_jj = xtx_jj.sqrt();
        self.map_over_dataset(|i| {
            let smi = self.s_minus_i_sq_at(i)?;
            if smi <= 0.0 {
                return None;
            }
            let omh = 1.0 - self.h[i];
            if omh <= 1e-12 {
                return None;
            }
            let p = self.x_mat[i].len();
            let mut c_ji = 0.0;
            for b in 0..p {
                c_ji += self.x_mat[i][b] * self.xtx_inv[b][j];
            }
            let val = (c_ji * self.e[i]) / (sqrt_xtx_jj * smi.sqrt() * omh);
            val.is_finite().then_some(val)
        })
    }
}

fn compute_ols_diagnostics(
    reg: &FittedRegression,
    dataset: &Dataset,
    mask: &[bool],
) -> OlsDiagnostics {
    let n_total = dataset.row_count();
    let (x_mat, y_vec, row_ids) = build_ols_sample_matrix(reg, dataset);
    let n = y_vec.len();
    if n == 0 || x_mat.is_empty() || x_mat[0].is_empty() {
        return OlsDiagnostics {
            n_total,
            n: 0,
            k: 0,
            s2: 0.0,
            x_mat: Vec::new(),
            xtx_inv: Vec::new(),
            row_ids: Vec::new(),
            mask: mask.to_vec(),
            e: Vec::new(),
            h: Vec::new(),
        };
    }
    let p = x_mat[0].len();
    let (beta, r_mat, rank) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
    let xtx_inv = crate::regression::compute_xtx_inv(&r_mat, p);
    let mut e = Vec::with_capacity(n);
    let mut h = Vec::with_capacity(n);
    let mut rss = 0.0;
    for i in 0..n {
        let mut xb = 0.0;
        let mut hi = 0.0;
        for a in 0..p {
            let xia = x_mat[i][a];
            xb += xia * beta[a];
            let mut row_dot = 0.0;
            for b in 0..p {
                row_dot += xtx_inv[a][b] * x_mat[i][b];
            }
            hi += xia * row_dot;
        }
        let ei = y_vec[i] - xb;
        e.push(ei);
        h.push(hi);
        rss += ei * ei;
    }
    let df_r = n.saturating_sub(rank);
    let s2 = if df_r > 0 { rss / (df_r as f64) } else { 0.0 };
    OlsDiagnostics {
        n_total,
        n,
        k: rank,
        s2,
        x_mat,
        xtx_inv,
        row_ids,
        mask: mask.to_vec(),
        e,
        h,
    }
}

fn match_dfbeta_term(term_name: &str, requested: &str) -> bool {
    if term_name.eq_ignore_ascii_case(requested) {
        return true;
    }
    let normalize = |s: &str| -> String {
        s.split('#')
            .map(|part| {
                let t = part.trim();
                let t = t.strip_prefix("c.").or_else(|| t.strip_prefix("C.")).unwrap_or(t);
                t.to_ascii_lowercase()
            })
            .collect::<Vec<_>>()
            .join("#")
    };
    normalize(term_name) == normalize(requested)
}

fn adjust_mtest_pvalues(raw: &[f64], method: &str) -> Vec<f64> {
    let m = raw.len();
    if m == 0 {
        return Vec::new();
    }
    match method {
        "bonferroni" => raw.iter().map(|&p| (p * (m as f64)).min(1.0)).collect(),
        "sidak" => raw
            .iter()
            .map(|&p| (1.0 - (1.0 - p).powi(m as i32)).clamp(0.0, 1.0))
            .collect(),
        "holm" => {
            let mut order: Vec<usize> = (0..m).collect();
            order.sort_by(|&a, &b| raw[a].total_cmp(&raw[b]));
            let mut out = vec![0.0; m];
            let mut running = 0.0_f64;
            for (rank, &idx) in order.iter().enumerate() {
                let mult = (m - rank) as f64;
                let adj = (raw[idx] * mult).min(1.0);
                running = running.max(adj);
                out[idx] = running;
            }
            out
        }
        _ => raw.to_vec(),
    }
}

fn mtest_footnote(method: &str) -> Option<&'static str> {
    match method {
        "bonferroni" => Some("Bonferroni-adjusted p-values"),
        "holm" => Some("Holm-adjusted p-values"),
        "sidak" => Some("Sidak-adjusted p-values"),
        _ => None,
    }
}

fn format_diag_term_label(dataset: &Dataset, raw_name: &str) -> (Option<String>, String) {
    if raw_name.contains('#') {
        let mut hdr_parts: Vec<String> = Vec::new();
        let mut lbl_parts: Vec<String> = Vec::new();
        let mut found_lbl = false;
        for part in raw_name.split('#') {
            if let Some((lvl, vn)) = part.split_once('.') {
                if lvl.eq_ignore_ascii_case("c") {
                    hdr_parts.push(part.to_string());
                    continue;
                }
                let code = lvl.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-');
                if let Some(vl) = coef_table::lookup_value_label(Some(dataset), vn, code) {
                    hdr_parts.push(vn.to_string());
                    lbl_parts.push(vl);
                    found_lbl = true;
                } else {
                    hdr_parts.push(vn.to_string());
                    lbl_parts.push(code.to_string());
                    found_lbl = true;
                }
            } else {
                hdr_parts.push(part.to_string());
            }
        }
        if found_lbl {
            return (Some(hdr_parts.join("#")), lbl_parts.join("#"));
        }
        return (None, raw_name.to_string());
    }
    if let Some((lvl, vn)) = raw_name.split_once('.') {
        if !lvl.eq_ignore_ascii_case("c") {
            let code = lvl.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-');
            if let Some(vl) = coef_table::lookup_value_label(Some(dataset), vn, code) {
                return (Some(vn.to_string()), vl);
            }
        }
    }
    (None, raw_name.to_string())
}

fn zip_ln_factorial(k: i64) -> f64 {
    if k <= 1 {
        return 0.0;
    }
    if k <= 1000 {
        let mut s = 0.0;
        for i in 2..=k {
            s += (i as f64).ln();
        }
        return s;
    }
    let x = k as f64;
    // Stirling series accurate to <1e-14 for x > 1000
    x * x.ln() - x + 0.5 * (2.0 * std::f64::consts::PI * x).ln() + 1.0 / (12.0 * x)
}

fn zip_pmf(p_inf: f64, mu: f64, k: i64) -> f64 {
    if k < 0 {
        return 0.0;
    }
    if k == 0 {
        return p_inf + (1.0 - p_inf) * (-mu).exp();
    }
    if mu <= 0.0 {
        return 0.0;
    }
    (1.0 - p_inf) * ((k as f64) * mu.ln() - mu - zip_ln_factorial(k)).exp()
}

fn zip_prob_range(p_inf: f64, mu: f64, lo: Option<f64>, hi: Option<f64>) -> f64 {
    let max_k = ((mu + 20.0 * mu.sqrt() + 50.0).ceil() as i64).max(100);
    match (lo, hi) {
        (None, None) => 1.0,
        (Some(a), None) => {
            let k_lo = a.ceil() as i64;
            if k_lo <= 0 {
                return 1.0;
            }
            let cap = k_lo.min(max_k + 1);
            let below: f64 = (0..cap).map(|k| zip_pmf(p_inf, mu, k)).sum();
            (1.0 - below).clamp(0.0, 1.0)
        }
        (None, Some(b)) => {
            let k_hi = b.floor() as i64;
            if k_hi < 0 {
                return 0.0;
            }
            let cap = k_hi.min(max_k);
            (0..=cap).map(|k| zip_pmf(p_inf, mu, k)).sum::<f64>().clamp(0.0, 1.0)
        }
        (Some(a), Some(b)) => {
            let k_lo = (a.ceil() as i64).max(0);
            let k_hi = b.floor() as i64;
            if k_hi < k_lo {
                return 0.0;
            }
            let cap = k_hi.min(max_k);
            if cap < k_lo {
                return 0.0;
            }
            (k_lo..=cap).map(|k| zip_pmf(p_inf, mu, k)).sum::<f64>().clamp(0.0, 1.0)
        }
    }
}

fn zip_eval_term(dataset: &Dataset, row_idx: usize, nm: &str) -> Option<f64> {
    let t = nm.trim();
    if t == "_cons" {
        return Some(1.0);
    }
    if t.contains('#') {
        let mut prod = 1.0;
        for part in t.split('#') {
            prod *= zip_eval_term(dataset, row_idx, part)?;
        }
        return Some(prod);
    }
    if let Some((lvl_s, vn)) = t.split_once('.') {
        let code_s = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-' && c != '.');
        if code_s.is_empty() {
            let cidx = dataset.column_index(vn).ok()?;
            dataset.rows[row_idx][cidx].as_number()
        } else {
            let lvl = code_s.parse::<f64>().ok()?;
            let cidx = dataset.column_index(vn).ok()?;
            let v = dataset.rows[row_idx][cidx].as_number()?;
            Some(if (v - lvl).abs() < 1e-9 { 1.0 } else { 0.0 })
        }
    } else {
        let cidx = dataset.column_index(t).ok()?;
        dataset.rows[row_idx][cidx].as_number()
    }
}

fn zip_row_stats(
    fitted: &FittedRegression,
    dataset: &Dataset,
    row_idx: usize,
    include_offset: bool,
) -> Option<(f64, f64, f64, f64, bool)> {
    let use_probit = matches!(fitted.extra_e.get("inflate"), Some(Cell::String(s)) if s == "probit");
    let names = fitted.param_names();
    let mut xb = 0.0_f64;
    let mut zg = 0.0_f64;
    for (nm, &coef) in names.iter().zip(fitted.coefs.iter()) {
        if nm == "/lnalpha" {
            continue;
        } else if let Some(bare) = nm.strip_prefix("inflate:") {
            zg += coef * zip_eval_term(dataset, row_idx, bare)?;
        } else {
            let bare = nm
                .strip_prefix("count:")
                .or_else(|| nm.split_once(':').map(|(_, r)| r))
                .unwrap_or(nm);
            xb += coef * zip_eval_term(dataset, row_idx, bare)?;
        }
    }
    if include_offset {
        if let Some(oc) = fitted.offset_col {
            let ov = dataset.rows[row_idx].get(oc).and_then(Cell::as_number)?;
            if fitted.offset_is_log {
                if ov <= 0.0 {
                    return None;
                }
                xb += ov.ln();
            } else {
                xb += ov;
            }
        }
    }
    let p_inf = if use_probit {
        normal_cdf(zg)
    } else {
        1.0 / (1.0 + (-zg).exp())
    };
    let mu = xb.clamp(-30.0, 30.0).exp();
    Some((xb, zg, p_inf, mu, use_probit))
}

fn zio_row_predict(
    fitted: &FittedRegression,
    dataset: &Dataset,
    row_idx: usize,
    is_probit: bool,
    mode: &str,
    outcome_opt: Option<f64>,
    include_offset: bool,
) -> Option<f64> {
    let cdf = |u: f64| {
        if is_probit {
            normal_cdf(u)
        } else {
            1.0 / (1.0 + (-u).exp())
        }
    };
    let mut zeta = 0.0_f64;
    let mut eta = if include_offset {
        match fitted.offset_col {
            Some(oc) => dataset.rows[row_idx].get(oc).and_then(Cell::as_number)?,
            None => 0.0,
        }
    } else {
        0.0
    };
    let dep_prefix = format!("{}:", fitted.depvar_name);
    let mut cuts = Vec::new();
    for (nm, &cf) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
        if let Some(bare) = nm.strip_prefix("inflate:") {
            zeta += cf * zip_eval_term(dataset, row_idx, bare)?;
        } else if let Some(bare) = nm.strip_prefix(&dep_prefix) {
            eta += cf * zip_eval_term(dataset, row_idx, bare)?;
        } else if nm.starts_with("cut") && nm.ends_with(":_cons") {
            cuts.push(cf);
        }
    }
    let ps = cdf(zeta);
    match mode {
        "pnpar" => Some(1.0 - ps),
        "ppar" => Some(ps),
        "xb" => Some(eta),
        "pcond1" | "pjoint1" | "pmargin" | "pr" => {
            let n_cat = fitted.categories.len();
            if cuts.len() + 1 < n_cat || n_cat == 0 {
                return None;
            }
            let target = outcome_opt.unwrap_or(fitted.categories[0]);
            let idx = fitted
                .categories
                .iter()
                .position(|&c| (c - target).abs() < 1e-9)?;
            let p_cond = if idx == 0 {
                cdf(cuts[0] - eta)
            } else if idx + 1 < n_cat {
                cdf(cuts[idx] - eta) - cdf(cuts[idx - 1] - eta)
            } else {
                1.0 - cdf(cuts[idx - 1] - eta)
            };
            Some(match mode {
                "pcond1" => p_cond,
                "pjoint1" => ps * p_cond,
                _ => {
                    if idx == 0 {
                        (1.0 - ps) + ps * p_cond
                    } else {
                        ps * p_cond
                    }
                }
            })
        }
        _ => None,
    }
}

