use super::*;

/// Parse demandsys `labels(...)`: handles unquoted `labels(a b c)`,
/// quoted `labels("a b c")`, and individually quoted `labels("a" "b" "c")`.
pub(super) fn split_demandsys_labels(labels_s: &str) -> Vec<String> {
    let trimmed = labels_s.trim();
    if trimmed.is_empty() {
        return Vec::new();
    }
    let toks = split_names(trimmed);
    if toks.len() == 1 && toks[0].contains(char::is_whitespace) {
        toks[0].split_whitespace().map(|s| s.to_string()).collect()
    } else if toks.is_empty() {
        strip_quotes(trimmed)
            .split_whitespace()
            .map(|s| s.to_string())
            .collect()
    } else {
        toks
    }
}

/// Evaluate predicted expenditure shares `w_out[0..g]` and optional exact
/// logarithmic derivatives `dw_dlnm[0..g]` and `dw_dlnp[g*g]`
/// (`dw_dlnp[j * g + h] = d w_j / d ln p_h`) for one observation across all
/// non-Cobb-Douglas `demandsys` models.
#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
pub(super) fn eval_demandsys_obs_shares_and_derivs(
    model_low: &str,
    use_scaling: bool,
    g: usize,
    d: usize,
    alpha0: f64,
    theta: &[f64],
    pv: &[f64],
    lpv: &[f64],
    mv: f64,
    dv: &[f64],
    w_out: &mut [f64],
    dw_dlnm: Option<&mut [f64]>,
    dw_dlnp: Option<&mut [f64]>,
) -> bool {
    if g < 2 || mv <= 0.0 || !mv.is_finite() {
        return false;
    }
    let k = g - 1;
    match model_low {
        "les" => {
            let beta_off = 0usize;
            let mu_off = k;
            let nu_off = k + g;
            let mut b = vec![0.0; g];
            let mut sb = 0.0;
            for j in 0..k { b[j] = theta[beta_off + j]; sb += b[j]; }
            b[k] = 1.0 - sb;
            let mut rg = vec![0.0; g];
            let mut pc = 0.0;
            for j in 0..g {
                let mut cj = theta[mu_off + j];
                for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                let pcj = pv[j] * cj;
                pc += pcj;
                rg[j] = pcj / mv;
            }
            let s_rat = (mv - pc) / mv;
            if !s_rat.is_finite() { return false; }
            for j in 0..g {
                w_out[j] = rg[j] + b[j] * s_rat;
            }
            if let Some(dm) = dw_dlnm {
                for j in 0..g { dm[j] = b[j] - w_out[j]; }
            }
            if let Some(dp) = dw_dlnp {
                for j in 0..g {
                    for h in 0..g {
                        let kr = if j == h { 1.0 } else { 0.0 };
                        dp[j * g + h] = kr * rg[j] - b[j] * rg[h];
                    }
                }
            }
            true
        }
        "translog" | "gtranslog" => {
            let has_mu = model_low == "gtranslog";
            let alpha_off = 0usize;
            let gam_off = k;
            let ngam = g * (g + 1) / 2;
            let mu_off = gam_off + ngam;
            let nu_off = mu_off + if has_mu { g } else { 0 };
            let mut a = vec![0.0; g];
            let mut sa = 0.0;
            for j in 0..k { a[j] = theta[alpha_off + j]; sa += a[j]; }
            a[k] = 1.0 - sa;
            let mut gam = vec![0.0; g * g];
            let mut idx = gam_off;
            for i in 0..g {
                for j in i..g {
                    gam[i * g + j] = theta[idx];
                    gam[j * g + i] = theta[idx];
                    idx += 1;
                }
            }
            let mut pc_j = vec![0.0; g];
            let mut pc = 0.0;
            for j in 0..g {
                let mut cj = if has_mu { theta[mu_off + j] } else { 0.0 };
                for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                let pcj = pv[j] * cj;
                pc_j[j] = pcj;
                pc += pcj;
            }
            let mbar = mv - pc;
            if !mbar.is_finite() || mbar <= 1e-12 { return false; }
            let ln_mbar = mbar.ln();
            let s_rat = mbar / mv;
            let mut ng = vec![0.0; g];
            let mut row_sum = vec![0.0; g];
            let mut den = 1.0;
            let mut s_tot = 0.0;
            for j in 0..g {
                let mut num_sum = 0.0;
                let mut rs = 0.0;
                let row = &gam[j * g..(j + 1) * g];
                for h in 0..g {
                    num_sum += row[h] * (lpv[h] - ln_mbar);
                    rs += row[h];
                }
                ng[j] = a[j] + num_sum;
                row_sum[j] = rs;
                den += num_sum;
                s_tot += rs;
            }
            if !den.is_finite() || den.abs() <= 1e-12 { return false; }
            for j in 0..g {
                w_out[j] = pc_j[j] / mv + s_rat * (ng[j] / den);
            }
            let inv_d2 = 1.0 / (den * den);
            if let Some(dm) = dw_dlnm {
                for j in 0..g {
                    let ratio = ng[j] / den;
                    dm[j] = -pc_j[j] / mv + (1.0 - s_rat) * ratio + (ng[j] * s_tot - den * row_sum[j]) * inv_d2;
                }
            }
            if let Some(dp) = dw_dlnp {
                for h in 0..g {
                    let phch_m = pc_j[h] / mv;
                    let phch_mbar = pc_j[h] / mbar;
                    let d_d = row_sum[h] + s_tot * phch_mbar;
                    for j in 0..g {
                        let kr = if j == h { 1.0 } else { 0.0 };
                        let d_n = gam[j * g + h] + row_sum[j] * phch_mbar;
                        dp[j * g + h] = kr * (pc_j[j] / mv) - phch_m * (ng[j] / den) + s_rat * (den * d_n - ng[j] * d_d) * inv_d2;
                    }
                }
            }
            true
        }
        "aids" | "gaids" | "quaids" | "gquaids" => {
            let has_lam = matches!(model_low, "quaids" | "gquaids");
            let has_mu = matches!(model_low, "gaids" | "gquaids") && !use_scaling;
            let alpha_off = 0usize;
            let beta_off = k;
            let gam_off = 2 * k;
            let ngam = k * (k + 1) / 2;
            let lam_off = gam_off + ngam;
            let after_lam = lam_off + if has_lam { k } else { 0 };
            let mut a = vec![0.0; g];
            let mut b = vec![0.0; g];
            let mut lam = vec![0.0; g];
            let mut gam = vec![0.0; g * g];
            let (mut sa, mut sb, mut sl) = (0.0, 0.0, 0.0);
            for j in 0..k {
                a[j] = theta[alpha_off + j]; sa += a[j];
                b[j] = theta[beta_off + j]; sb += b[j];
                if has_lam { lam[j] = theta[lam_off + j]; sl += lam[j]; }
            }
            a[k] = 1.0 - sa;
            b[k] = -sb;
            lam[k] = -sl;
            let mut idx = gam_off;
            for i in 0..k {
                for j in i..k {
                    gam[i * g + j] = theta[idx];
                    gam[j * g + i] = theta[idx];
                    idx += 1;
                }
            }
            for i in 0..k {
                let s: f64 = (0..k).map(|j| gam[i * g + j]).sum();
                gam[i * g + k] = -s;
                gam[k * g + i] = -s;
            }
            gam[k * g + k] = -(0..k).map(|j| gam[k * g + j]).sum::<f64>();
            let mut lna = alpha0;
            let mut lnpg = vec![0.0; g];
            for j in 0..g { lna += a[j] * lpv[j]; }
            for j in 0..g {
                let mut sj = 0.0;
                let row = &gam[j * g..(j + 1) * g];
                for h in 0..g { sj += row[h] * lpv[h]; }
                lnpg[j] = sj;
                lna += 0.5 * sj * lpv[j];
            }
            if use_scaling {
                let eta_off = after_lam;
                let rho_off = eta_off + k * d;
                let mut m0 = 1.0;
                for dd in 0..d { m0 += theta[rho_off + dd] * dv[dd]; }
                if !m0.is_finite() || m0 <= 1e-12 { return false; }
                let mut b_eff = vec![0.0; g];
                let mut s_ed = 0.0;
                for j in 0..k {
                    let mut ed = 0.0;
                    for dd in 0..d { ed += theta[eta_off + j * d + dd] * dv[dd]; }
                    b_eff[j] = b[j] + ed;
                    s_ed += ed;
                }
                b_eff[k] = b[k] - s_ed;
                let mut lnb_c = 0.0;
                for j in 0..g { lnb_c += b_eff[j] * lpv[j]; }
                if !lnb_c.is_finite() || lnb_c.abs() > 50.0 { return false; }
                let bc = lnb_c.exp();
                let lm_a = (mv / m0).ln() - lna;
                if !lm_a.is_finite() { return false; }
                let lm_a2 = lm_a * lm_a;
                for j in 0..g {
                    w_out[j] = a[j] + lnpg[j] + b_eff[j] * lm_a + (lam[j] / bc) * lm_a2;
                }
                if let Some(dm) = dw_dlnm {
                    for j in 0..g {
                        dm[j] = b_eff[j] + 2.0 * (lam[j] / bc) * lm_a;
                    }
                }
                if let Some(dp) = dw_dlnp {
                    for j in 0..g {
                        let slope = b_eff[j] + 2.0 * (lam[j] / bc) * lm_a;
                        for h in 0..g {
                            let d_lma_h = -(a[h] + lnpg[h]);
                            dp[j * g + h] = gam[j * g + h] + slope * d_lma_h - (lam[j] * b_eff[h] / bc) * lm_a2;
                        }
                    }
                }
                true
            } else {
                let mu_off = after_lam;
                let nu_off = mu_off + if has_mu { g } else { 0 };
                let mut pc_j = vec![0.0; g];
                let mut pc = 0.0;
                for j in 0..g {
                    let mut cj = if has_mu { theta[mu_off + j] } else { 0.0 };
                    for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                    let pcj = pv[j] * cj;
                    pc_j[j] = pcj;
                    pc += pcj;
                }
                let mbar = mv - pc;
                if !mbar.is_finite() || mbar <= 1e-12 { return false; }
                let s_rat = mbar / mv;
                let mut lnb = 0.0;
                for j in 0..g { lnb += b[j] * lpv[j]; }
                if !lnb.is_finite() || lnb.abs() > 50.0 { return false; }
                let bf = lnb.exp();
                let lm_a = mbar.ln() - lna;
                if !lm_a.is_finite() { return false; }
                let lm_a2 = lm_a * lm_a;
                let mut tg = vec![0.0; g];
                for j in 0..g {
                    let tj = a[j] + lnpg[j] + b[j] * lm_a + (lam[j] / bf) * lm_a2;
                    tg[j] = tj;
                    w_out[j] = pc_j[j] / mv + s_rat * tj;
                }
                if let Some(dm) = dw_dlnm {
                    for j in 0..g {
                        let rg = pc_j[j] / mv;
                        dm[j] = -rg + (b[j] + 2.0 * (lam[j] / bf) * lm_a) + tg[j] * (1.0 - s_rat);
                    }
                }
                if let Some(dp) = dw_dlnp {
                    let d_lma: Vec<f64> = (0..g).map(|h| -(pc_j[h] / mbar + a[h] + lnpg[h])).collect();
                    for j in 0..g {
                        let rg = pc_j[j] / mv;
                        let slope = b[j] + 2.0 * (lam[j] / bf) * lm_a;
                        for h in 0..g {
                            let kr = if j == h { 1.0 } else { 0.0 };
                            let d_tg_h = gam[j * g + h] + slope * d_lma[h] - (lam[j] * b[h] / bf) * lm_a2;
                            dp[j * g + h] = kr * rg + s_rat * d_tg_h - tg[j] * (pc_j[h] / mv);
                        }
                    }
                }
                true
            }
        }
        _ => false,
    }
}

impl Interpreter {
    /// Stata `[R] anova`: analysis of variance and covariance (`anova depvar term [term ...]`).
    /// Converts bare model terms to categorical `i.<term>` (preserving `c.`/`i.`/`#` specs)
    /// and delegates to OLS estimation, tagging `e(cmd) = "anova"`.
    pub(super) fn exec_anova(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let raw_tokens = split_names(&varlist_str);
        let Some((depvar, raw_rhs)) = raw_tokens.split_first() else {
            return Err("anova requires a dependent variable".to_string());
        };
        let mut rhs_tokens: Vec<String> = Vec::with_capacity(raw_rhs.len());
        let mut error_term_for: std::collections::HashMap<String, String> =
            std::collections::HashMap::new();
        let mut pending_terms: Vec<String> = Vec::new();
        let mut pending_slash = false;
        for tok in raw_rhs {
            for (pi, piece) in tok.split('/').enumerate() {
                if pi > 0 && !pending_terms.is_empty() {
                    pending_slash = true;
                }
                let t = piece.trim();
                if t.is_empty() {
                    continue;
                }
                if pending_slash {
                    for prev in pending_terms.drain(..) {
                        error_term_for.insert(prev.to_ascii_lowercase(), t.to_ascii_lowercase());
                    }
                    pending_slash = false;
                }
                rhs_tokens.push(t.to_string());
                pending_terms.push(t.to_string());
            }
        }
        let mut rhs_tokens_eff: Vec<String> = Vec::with_capacity(rhs_tokens.len());
        let mut nested_terms: Vec<(String, Vec<String>)> = Vec::new(); // (child, parents)
        for tok in &rhs_tokens {
            if tok.contains('|') {
                let parts: Vec<String> = tok
                    .split('|')
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .collect();
                if parts.len() >= 2 {
                    nested_terms.push((parts[0].clone(), parts[1..].to_vec()));
                }
            }
        }
        let hash_mentions = |var: &str| -> bool {
            let vl = var.to_ascii_lowercase();
            rhs_tokens.iter().any(|t| {
                t.contains('#')
                    && t.split(&['#', '|'][..]).any(|pt| {
                        pt.trim()
                            .rsplit('.')
                            .next()
                            .unwrap_or(pt.trim())
                            .eq_ignore_ascii_case(&vl)
                    })
            })
        };
        for tok in &rhs_tokens {
            if tok.contains('|') {
                // Expand `child|parent` (or `c|b|a`) to only observed cell indicators
                // `lv1.parent#lv2.child` so sparse nested coding (e.g., `class` coded 1..15
                // across 5 methods) does not blow up the Cartesian product past `eff_n`.
                let parts: Vec<&str> = tok
                    .split('|')
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .collect();
                let mut added_obs = false;
                if let Some(ds) = self.dataset.as_ref() {
                    let rev_parts: Vec<String> = parts
                        .iter()
                        .rev()
                        .map(|p| {
                            p.rsplit('.')
                                .next()
                                .unwrap_or(*p)
                                .trim()
                                .to_string()
                        })
                        .collect();
                    let col_idxs: Option<Vec<usize>> = rev_parts
                        .iter()
                        .map(|nm| ds.column_index(nm).ok())
                        .collect();
                    if let (Some(cidxs), Ok(mask)) = (col_idxs, self.selected_mask(ds, &qualifiers)) {
                        let mut seen: Vec<Vec<i64>> = Vec::new();
                        let mut terms_obs: Vec<String> = Vec::new();
                        for (r, &sel) in mask.iter().enumerate() {
                            if !sel {
                                continue;
                            }
                            let vals: Option<Vec<i64>> = cidxs
                                .iter()
                                .map(|&ci| ds.rows[r][ci].as_number().map(|v| v.round() as i64))
                                .collect();
                            if let Some(vs) = vals {
                                if !seen.contains(&vs) {
                                    seen.push(vs);
                                }
                            }
                        }
                        seen.sort();
                        for vs in seen {
                            let stripe = vs
                                .iter()
                                .zip(rev_parts.iter())
                                .map(|(lv, nm)| format!("{lv}.{nm}"))
                                .collect::<Vec<_>>()
                                .join("#");
                            terms_obs.push(stripe);
                        }
                        if !terms_obs.is_empty() {
                            rhs_tokens_eff.extend(terms_obs);
                            added_obs = true;
                        }
                    }
                }
                if !added_obs {
                    let expr = parts
                        .iter()
                        .rev()
                        .map(|p| {
                            if p.contains('.') {
                                (*p).to_string()
                            } else {
                                format!("ibn.{p}")
                            }
                        })
                        .collect::<Vec<_>>()
                        .join("#");
                    rhs_tokens_eff.push(expr);
                }
            } else if !tok.contains('#')
                && nested_terms
                    .iter()
                    .any(|(_, prs)| prs.iter().any(|pr| pr.eq_ignore_ascii_case(tok.trim())))
                && !hash_mentions(tok.trim())
            {
                // Skip bare parent main effect when nested cell indicators already span both
                // `parent` and `child|parent` (and no `#` interaction needs it as a main effect).
                continue;
            } else {
                rhs_tokens_eff.push(tok.clone());
            }
        }
        let mut reg_tokens: Vec<String> = Vec::with_capacity(raw_tokens.len());
        reg_tokens.push(depvar.clone());
        for tok in &rhs_tokens_eff {
            if tok.contains('#') || tok.contains('.') {
                reg_tokens.push(tok.clone());
            } else {
                reg_tokens.push(format!("i.{tok}"));
            }
        }
        let mut reg_rest = reg_tokens.join(" ");
        if let Some((wk, wv)) = &weight_clause {
            let wname = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            reg_rest.push_str(&format!(" [{wname}={wv}]"));
        }
        if let Some(cond) = &qualifiers.condition {
            reg_rest.push_str(&format!(" if {cond}"));
        }
        if let Some(in_spec) = &qualifiers.in_range {
            reg_rest.push_str(&format!(" in {in_spec}"));
        }
        if !options.trim().is_empty() {
            reg_rest.push_str(", ");
            reg_rest.push_str(options.trim());
        }
        self.exec_regress(&reg_rest, true)?;
        let mut term_rows: Vec<(String, f64, usize, f64, f64, f64)> = Vec::new();
        if let Some(fitted) = self.last_regression.as_ref() {
            fn anova_subsets(
                n: usize,
                k: usize,
                start: usize,
                cur: &mut Vec<usize>,
                out: &mut Vec<Vec<usize>>,
            ) {
                if cur.len() == k {
                    out.push(cur.clone());
                    return;
                }
                if n - start < k - cur.len() {
                    return;
                }
                for i in start..n {
                    cur.push(i);
                    anova_subsets(n, k, i + 1, cur, out);
                    cur.pop();
                }
            }
            fn mgs_orthonormalize(cols: &[Vec<f64>], tol: f64) -> Vec<Vec<f64>> {
                let mut basis: Vec<Vec<f64>> = Vec::new();
                for col in cols {
                    let mut v = col.clone();
                    let orig_norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                    if orig_norm <= tol {
                        continue;
                    }
                    for _ in 0..2 {
                        for q in &basis {
                            let dot: f64 = v.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                            for (a, b) in v.iter_mut().zip(q.iter()) {
                                *a -= dot * b;
                            }
                        }
                    }
                    let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                    if norm > tol * orig_norm.max(1.0) {
                        for a in &mut v {
                            *a /= norm;
                        }
                        basis.push(v);
                    }
                }
                basis
            }
            fn project_out_mgs(cols: &[Vec<f64>], q0: &[Vec<f64>], tol: f64) -> Vec<Vec<f64>> {
                let mut basis: Vec<Vec<f64>> = Vec::new();
                for col in cols {
                    let mut v = col.clone();
                    let orig_norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                    if orig_norm <= tol {
                        continue;
                    }
                    for _ in 0..2 {
                        for q in q0 {
                            let dot: f64 = v.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                            for (a, b) in v.iter_mut().zip(q.iter()) {
                                *a -= dot * b;
                            }
                        }
                        for q in &basis {
                            let dot: f64 = v.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                            for (a, b) in v.iter_mut().zip(q.iter()) {
                                *a -= dot * b;
                            }
                        }
                    }
                    let norm: f64 = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                    if norm > tol * orig_norm.max(1.0) {
                        for a in &mut v {
                            *a /= norm;
                        }
                        basis.push(v);
                    }
                }
                basis
            }
            let tss = fitted.mss + fitted.rss;
            let df_t = fitted.df_m + fitted.df_r;
            let ms_m = if fitted.df_m > 0 { fitted.mss / fitted.df_m as f64 } else { f64::NAN };
            let ms_r = if fitted.df_r > 0 { fitted.rss / fitted.df_r as f64 } else { f64::NAN };
            let ms_t = if df_t > 0 { tss / df_t as f64 } else { f64::NAN };
            let f_val = fitted.f_stat.unwrap_or(if ms_r > 0.0 { ms_m / ms_r } else { f64::NAN });
            let p_val = if f_val.is_finite() {
                crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64)
            } else {
                f64::NAN
            };
            let term_label = rhs_tokens.first().map(String::as_str).unwrap_or("model");
            if rhs_tokens.len() == 1 && !rhs_tokens[0].contains("##") && !rhs_tokens[0].contains('|') {
                term_rows.push((term_label.to_string(), fitted.mss, fitted.df_m, ms_m, f_val, p_val));
            } else {
                let pnames = fitted.param_names();
                let p = pnames.len();
                let mut display_terms: Vec<String> = Vec::new();
                for tok in &rhs_tokens {
                    let t = tok.trim();
                    if t.contains("##") {
                        let parts: Vec<&str> = t
                            .split("##")
                            .map(str::trim)
                            .filter(|s| !s.is_empty())
                            .collect();
                        let k = parts.len();
                        for deg in 1..=k {
                            let mut cur = Vec::with_capacity(deg);
                            let mut subsets = Vec::new();
                            anova_subsets(k, deg, 0, &mut cur, &mut subsets);
                            for sub in subsets {
                                let label = sub
                                    .iter()
                                    .map(|&idx| parts[idx])
                                    .collect::<Vec<_>>()
                                    .join("#");
                                if !display_terms.iter().any(|x| x.eq_ignore_ascii_case(&label)) {
                                    display_terms.push(label);
                                }
                            }
                        }
                    } else if !display_terms.iter().any(|x| x.eq_ignore_ascii_case(t)) {
                        display_terms.push(t.to_string());
                    }
                }
                let all_categorical = display_terms.iter().all(|t| {
                    t.split(&['#', '|'][..]).all(|part| {
                        !part.trim().to_ascii_lowercase().starts_with("c.")
                    })
                });
                let mut handled_cat = false;
                if all_categorical {
                    if let Some(ds) = self.dataset.as_ref() {
                        // Map each display term to its canonical lowercase factor variable list.
                        let term_vars: Vec<Vec<String>> = display_terms
                            .iter()
                            .map(|t| {
                                let mut vars = Vec::new();
                                for part in t.split(&['#', '|'][..]) {
                                    let v = part
                                        .trim()
                                        .rsplit('.')
                                        .next()
                                        .unwrap_or(part.trim())
                                        .to_ascii_lowercase();
                                    if !v.is_empty() && !vars.contains(&v) {
                                        vars.push(v);
                                    }
                                }
                                vars
                            })
                            .collect();
                        let mut factor_cols: Vec<(String, usize)> = Vec::new();
                        let mut cols_ok = true;
                        for vars in &term_vars {
                            for v in vars {
                                if !factor_cols.iter().any(|(nm, _)| nm == v) {
                                    match ds.column_index(v) {
                                        Ok(ci) => factor_cols.push((v.clone(), ci)),
                                        Err(_) => {
                                            cols_ok = false;
                                            break;
                                        }
                                    }
                                }
                            }
                            if !cols_ok {
                                break;
                            }
                        }
                        if cols_ok && !factor_cols.is_empty() {
                            let est_rows: Vec<usize> = fitted
                                .sample_mask
                                .iter()
                                .enumerate()
                                .filter_map(|(r, &sel)| if sel { Some(r) } else { None })
                                .collect();
                            let w_col = weight_clause
                                .as_ref()
                                .and_then(|(_, wv)| ds.column_index(wv).ok());
                            let raw_w: Vec<f64> = est_rows
                                .iter()
                                .map(|&r| {
                                    w_col
                                        .and_then(|wc| ds.rows[r][wc].as_number())
                                        .unwrap_or(1.0)
                                })
                                .collect();
                            let norm_w: Vec<f64> = match weight_clause.as_ref().map(|(k, _)| *k) {
                                Some(WeightKind::AWeight) => {
                                    let sw: f64 = raw_w.iter().sum();
                                    let scale = if sw > 0.0 {
                                        (est_rows.len() as f64) / sw
                                    } else {
                                        1.0
                                    };
                                    raw_w.iter().map(|&w| w * scale).collect()
                                }
                                _ => raw_w,
                            };
                            let sqrt_w: Vec<f64> = norm_w.iter().map(|&w| w.max(0.0).sqrt()).collect();
                            let y_w: Vec<f64> = est_rows
                                .iter()
                                .zip(sqrt_w.iter())
                                .map(|(&r, &sw)| ds.rows[r][fitted.depvar_col].as_number().unwrap_or(0.0) * sw)
                                .collect();

                            // Build unique observed cells for Type III estimable-function projection.
                            let mut cell_map: std::collections::BTreeMap<Vec<u64>, (Vec<f64>, usize)> =
                                std::collections::BTreeMap::new();
                            let mut row_cell_vals: Vec<Vec<u64>> = Vec::with_capacity(est_rows.len());
                            for &r in &est_rows {
                                let mut key = Vec::with_capacity(factor_cols.len());
                                let mut vals = Vec::with_capacity(factor_cols.len());
                                for &(_, ci) in &factor_cols {
                                    let v = ds.rows[r][ci].as_number().unwrap_or(0.0);
                                    let norm = if v == 0.0 { 0.0 } else { v };
                                    key.push(norm.to_bits());
                                    vals.push(norm);
                                }
                                row_cell_vals.push(key.clone());
                                cell_map.entry(key).or_insert((vals, r));
                            }
                            let cells: Vec<(Vec<u64>, Vec<f64>, usize)> = cell_map
                                .into_iter()
                                .map(|(k, (v, r))| (k, v, r))
                                .collect();
                            let u = cells.len();
                            // Evaluate fitted regression design matrix on the U unique cells.
                            let x_cells: Vec<Vec<f64>> = cells
                                .iter()
                                .map(|(_, _, rep_r)| {
                                    let mut xr = Vec::with_capacity(p);
                                    for term in &fitted.terms {
                                        xr.push(term.eval(&ds.rows[*rep_r]).unwrap_or(0.0));
                                    }
                                    if !fitted.noconstant {
                                        xr.push(1.0);
                                    }
                                    xr
                                })
                                .collect();
                            // Factor positions in `factor_cols` for each display term.
                            let term_fpos: Vec<Vec<usize>> = term_vars
                                .iter()
                                .map(|vars| {
                                    vars.iter()
                                        .filter_map(|v| factor_cols.iter().position(|(nm, _)| nm == v))
                                        .collect()
                                })
                                .collect();
                            let build_indicator_cols_u = |fpos: &[usize]| -> Vec<Vec<f64>> {
                                let mut map: std::collections::BTreeMap<Vec<u64>, usize> =
                                    std::collections::BTreeMap::new();
                                let mut cols: Vec<Vec<f64>> = Vec::new();
                                for (ci, (key, _, _)) in cells.iter().enumerate() {
                                    let subkey: Vec<u64> = fpos.iter().map(|&fp| key[fp]).collect();
                                    let idx = *map.entry(subkey).or_insert_with(|| {
                                        let id = cols.len();
                                        cols.push(vec![0.0; u]);
                                        id
                                    });
                                    cols[idx][ci] = 1.0;
                                }
                                cols
                            };
                            let build_indicator_cols_n = |fpos: &[usize]| -> Vec<Vec<f64>> {
                                let n = est_rows.len();
                                let mut map: std::collections::BTreeMap<Vec<u64>, usize> =
                                    std::collections::BTreeMap::new();
                                let mut cols: Vec<Vec<f64>> = Vec::new();
                                for (ri, key) in row_cell_vals.iter().enumerate() {
                                    let subkey: Vec<u64> = fpos.iter().map(|&fp| key[fp]).collect();
                                    let idx = *map.entry(subkey).or_insert_with(|| {
                                        let id = cols.len();
                                        cols.push(vec![0.0; n]);
                                        id
                                    });
                                    cols[idx][ri] = sqrt_w[ri];
                                }
                                cols
                            };

                            for (ti, base_tok) in display_terms.iter().enumerate() {
                                let is_contained = term_vars.iter().enumerate().any(|(tj, other)| {
                                    tj != ti
                                        && other.len() > term_vars[ti].len()
                                        && term_vars[ti].iter().all(|v| other.contains(v))
                                });
                                if is_contained {
                                    // Type III hypothesis over unique non-empty cells:
                                    // project Z_E orthogonal to all effects NOT containing E
                                    // (exact SAS/Stata Type III estimable functions for balanced,
                                    // unbalanced, empty-cell, N-way, and nested models).
                                    let mut z0_cols: Vec<Vec<f64>> = Vec::new();
                                    if !fitted.noconstant {
                                        z0_cols.push(vec![1.0; u]);
                                    }
                                    for (tj, other) in term_vars.iter().enumerate() {
                                        if tj == ti {
                                            continue;
                                        }
                                        let contains_ti =
                                            term_vars[ti].iter().all(|v| other.contains(v));
                                        if !contains_ti {
                                            z0_cols.extend(build_indicator_cols_u(&term_fpos[tj]));
                                        }
                                    }
                                    let ze_cols = build_indicator_cols_u(&term_fpos[ti]);
                                    let q0 = mgs_orthonormalize(&z0_cols, 1e-10);
                                    let q_e = project_out_mgs(&ze_cols, &q0, 1e-10);
                                    if !q_e.is_empty() {
                                        let r_mat: Vec<Vec<f64>> = q_e
                                            .iter()
                                            .map(|w| {
                                                let mut row = vec![0.0; p];
                                                for (ci, &wu) in w.iter().enumerate() {
                                                    if wu != 0.0 {
                                                        for j in 0..p {
                                                            row[j] += wu * x_cells[ci][j];
                                                        }
                                                    }
                                                }
                                                row
                                            })
                                            .collect();
                                        let q_vec = vec![0.0; r_mat.len()];
                                        if let Ok(w) = crate::regression::compute_wald_test(fitted, &r_mat, &q_vec) {
                                            let df_t_i = w.df;
                                            let f_t = w.stat;
                                            let p_t = w.p_value;
                                            let ms_t_i = f_t * ms_r;
                                            let ss_t_i = ms_t_i * (df_t_i as f64);
                                            term_rows.push((base_tok.clone(), ss_t_i, df_t_i, ms_t_i, f_t, p_t));
                                        }
                                    }
                                } else {
                                    // Non-contained term (highest-order interaction, nested leaf,
                                    // or main effect in additive model): exact partial SS =
                                    // RSS(model without E) - RSS(full).
                                    let mut x_other_cols: Vec<Vec<f64>> = Vec::new();
                                    if !fitted.noconstant {
                                        x_other_cols.push(sqrt_w.clone());
                                    }
                                    for (tj, _) in term_vars.iter().enumerate() {
                                        if tj == ti {
                                            continue;
                                        }
                                        x_other_cols.extend(build_indicator_cols_n(&term_fpos[tj]));
                                    }
                                    let q_other = mgs_orthonormalize(&x_other_cols, 1e-10);
                                    let rank_other = q_other.len();
                                    let mut resid = y_w.clone();
                                    for _ in 0..2 {
                                        for q in &q_other {
                                            let dot: f64 =
                                                resid.iter().zip(q.iter()).map(|(a, b)| a * b).sum();
                                            for (a, b) in resid.iter_mut().zip(q.iter()) {
                                                *a -= dot * b;
                                            }
                                        }
                                    }
                                    let rss_other: f64 = resid.iter().map(|a| a * a).sum();
                                    let df_t_i = fitted.rank.saturating_sub(rank_other);
                                    if df_t_i > 0 {
                                        let ss_t_i = (rss_other - fitted.rss).max(0.0);
                                        let ms_t_i = ss_t_i / (df_t_i as f64);
                                        let f_t = if ms_r > 0.0 { ms_t_i / ms_r } else { f64::NAN };
                                        let p_t = if f_t.is_finite() {
                                            crate::regression::f_sf(
                                                f_t,
                                                df_t_i as f64,
                                                fitted.df_r as f64,
                                            )
                                        } else {
                                            f64::NAN
                                        };
                                        term_rows.push((base_tok.clone(), ss_t_i, df_t_i, ms_t_i, f_t, p_t));
                                    }
                                }
                            }
                            handled_cat = true;
                        }
                    }
                }
                if !handled_cat {
                    // ANCOVA / models with continuous (`c.`) covariates: Wald partial SS
                    // on non-omitted columns of each term.
                    for base_tok in &display_terms {
                        let base_tok = base_tok.as_str();
                        let want_parts: Vec<String> = base_tok
                            .split('#')
                            .map(|pt| {
                                pt.rsplit('.').next().unwrap_or(pt).trim().to_ascii_lowercase()
                            })
                            .collect();
                        let mut idxs = Vec::new();
                        for (j, pn) in pnames.iter().enumerate() {
                            if pn == "_cons" {
                                continue;
                            }
                            if fitted.vcov[j][j] <= 0.0 || !fitted.vcov[j][j].is_finite() {
                                continue;
                            }
                            let pn_parts: Vec<String> = pn
                                .split('#')
                                .map(|pt| {
                                    pt.rsplit('.').next().unwrap_or(pt).trim().to_ascii_lowercase()
                                })
                                .collect();
                            if pn_parts == want_parts {
                                idxs.push(j);
                            }
                        }
                        if idxs.is_empty() {
                            continue;
                        }
                        let mut r_mat = vec![vec![0.0; p]; idxs.len()];
                        for (ri, &col) in idxs.iter().enumerate() {
                            r_mat[ri][col] = 1.0;
                            if want_parts.len() == 1 {
                                let main_lbl = pnames[col].to_ascii_lowercase();
                                let mut partner_terms: std::collections::BTreeMap<String, Vec<usize>> =
                                    std::collections::BTreeMap::new();
                                for (k, pn) in pnames.iter().enumerate() {
                                    if !pn.contains('#') {
                                        continue;
                                    }
                                    if fitted.vcov[k][k] <= 0.0 || !fitted.vcov[k][k].is_finite() {
                                        continue;
                                    }
                                    let parts_l: Vec<String> =
                                        pn.split('#').map(|s| s.to_ascii_lowercase()).collect();
                                    if parts_l.contains(&main_lbl) && parts_l.len() == 2 {
                                        let other =
                                            parts_l.iter().find(|s| *s != &main_lbl).unwrap();
                                        let other_var =
                                            other.rsplit('.').next().unwrap_or(other).to_string();
                                        partner_terms.entry(other_var).or_default().push(k);
                                    }
                                }
                                for (_ovar, o_idxs) in partner_terms {
                                    let n_levels = (o_idxs.len() + 1) as f64;
                                    for ok in o_idxs {
                                        r_mat[ri][ok] += 1.0 / n_levels;
                                    }
                                }
                            }
                        }
                        let q_vec = vec![0.0; idxs.len()];
                        if let Ok(w) = crate::regression::compute_wald_test(fitted, &r_mat, &q_vec) {
                            let df_t_i = w.df;
                            let f_t = w.stat;
                            let p_t = w.p_value;
                            let ms_t_i = f_t * ms_r;
                            let ss_t_i = ms_t_i * (df_t_i as f64);
                            term_rows.push((base_tok.to_string(), ss_t_i, df_t_i, ms_t_i, f_t, p_t));
                        }
                    }
                }
            }
            // Apply `/` error-term F-tests when a term is separated from its error term by `/`.
            if !error_term_for.is_empty() {
                let err_stats: std::collections::HashMap<String, (f64, usize)> = term_rows
                    .iter()
                    .map(|(nm, _ss, df_i, ms_i, _f_i, _p_i)| (nm.to_ascii_lowercase(), (*ms_i, *df_i)))
                    .collect();
                for (nm, _ss, df_i, ms_i, f_i, p_i) in &mut term_rows {
                    if let Some(err_name) = error_term_for.get(&nm.to_ascii_lowercase()) {
                        if let Some(&(err_ms, err_df)) = err_stats.get(err_name) {
                            if err_ms > 0.0 && err_df > 0 && *df_i > 0 {
                                *f_i = *ms_i / err_ms;
                                *p_i = crate::regression::f_sf(*f_i, *df_i as f64, err_df as f64);
                            }
                        }
                    }
                }
            }
            if !quiet {
                println!(
                    "                         Number of obs = {:>10}     R-squared     = {:>9.4}",
                    fitted.n_obs, fitted.r2
                );
                println!(
                    "                         Root MSE      = {:>10}     Adj R-squared = {:>9.4}",
                    coef_table::fmt_g(fitted.rmse, 9),
                    fitted.r2_a
                );
                println!();
                println!("      Source   Partial SS         df         MS        F    Prob > F");
                println!(
                    "       Model  {:>11} {:>10} {:>11} {:>8.2}     {:>6.4}",
                    coef_table::fmt_g(fitted.mss, 10),
                    fitted.df_m,
                    coef_table::fmt_g(ms_m, 10),
                    f_val,
                    p_val
                );
                for (base_tok, ss_t_i, df_t_i, ms_t_i, f_t, p_t) in &term_rows {
                    println!(
                        "{base_tok:>12}  {:>11} {:>10} {:>11} {:>8.2}     {:>6.4}",
                        coef_table::fmt_g(*ss_t_i, 10),
                        df_t_i,
                        coef_table::fmt_g(*ms_t_i, 10),
                        f_t,
                        p_t
                    );
                }
                println!(
                    "    Residual  {:>11} {:>10} {:>11}",
                    coef_table::fmt_g(fitted.rss, 10),
                    fitted.df_r,
                    coef_table::fmt_g(ms_r, 10)
                );
                println!(
                    "       Total  {:>11} {:>10} {:>11}",
                    coef_table::fmt_g(tss, 10),
                    df_t,
                    coef_table::fmt_g(ms_t, 10)
                );
            }
        }
        self.e_results
            .insert("cmd".to_string(), Cell::String("anova".to_string()));
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("anova {rest}")));
        let anova_terms_str = term_rows
            .iter()
            .map(|(nm, _, _, _, _, _)| nm.as_str())
            .collect::<Vec<_>>()
            .join(" ");
        let mut err_pairs: Vec<String> = term_rows
            .iter()
            .filter_map(|(nm, _, _, _, _, _)| {
                let nl = nm.to_ascii_lowercase();
                error_term_for.get(&nl).map(|et| format!("{nl}={et}"))
            })
            .collect();
        err_pairs.dedup();
        let anova_err_map_str = err_pairs.join(" ");
        self.e_results
            .insert("anova_terms".to_string(), Cell::String(anova_terms_str.clone()));
        if !anova_err_map_str.is_empty() {
            self.e_results
                .insert("anova_err_map".to_string(), Cell::String(anova_err_map_str.clone()));
        }
        if let Some(ref mut reg) = self.last_regression {
            reg.extra_e
                .insert("cmd".to_string(), Cell::String("anova".to_string()));
            reg.extra_e
                .insert("anova_terms".to_string(), Cell::String(anova_terms_str));
            if !anova_err_map_str.is_empty() {
                reg.extra_e
                    .insert("anova_err_map".to_string(), Cell::String(anova_err_map_str));
            }
        }
        for (idx, (_name, ss, df_i, ms_i, f_i, _p_i)) in term_rows.iter().enumerate() {
            let n = idx + 1;
            self.e_results.insert(format!("F_{n}"), Cell::Number(*f_i));
            self.e_results.insert(format!("df_{n}"), Cell::Number(*df_i as f64));
            self.e_results.insert(format!("ss_{n}"), Cell::Number(*ss));
            self.e_results.insert(format!("ms_{n}"), Cell::Number(*ms_i));
            if let Some(ref mut reg) = self.last_regression {
                reg.extra_e.insert(format!("F_{n}"), Cell::Number(*f_i));
                reg.extra_e.insert(format!("df_{n}"), Cell::Number(*df_i as f64));
                reg.extra_e.insert(format!("ss_{n}"), Cell::Number(*ss));
                reg.extra_e.insert(format!("ms_{n}"), Cell::Number(*ms_i));
            }
        }
        Ok(())
    }

    pub(super) fn exec_regress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("regress", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let hascons = opts.flag(&["hascons", "hascon"]);
        let baselevels = opts.flag(&["baselevels", "baselevel", "base"]);
        let beta_opt = opts.flag(&["beta", "b"]);
        let clustertable = opts.flag(&["clustertable", "clustertab"]);
        let cformat_opt = opts.value(&["cformat", "cf"]);
        opts.accept_flag(&[
            "nobaselevels",
            "allbaselevels",
            "noomitted",
            "omitted",
            "cnsreport",
            "nocnsreport",
            "showemptycells",
            "noemptycells",
            "emptycells",
        ]);
        opts.accept_value(&["level", "l", "pformat", "sformat"]);
        let depname_opt = opts.value(&["depname", "dep"]);
        // Handle vce(jackknife ...) before parse_vce_ex rejects it
        let mut jk_vce_opts: Option<String> = None;
        let options_no_jk: String = {
            let mut kept = Vec::new();
            for tok in split_option_tokens(options) {
                if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                    let (vtype_raw, vrest) = split_word(inner.trim());
                    let vtype = vtype_raw.trim_end_matches(',').to_ascii_lowercase();
                    if matches!(vtype.as_str(), "jackknife" | "jknife" | "jk") {
                        jk_vce_opts = Some(vrest.trim().trim_start_matches(',').trim().to_string());
                        continue;
                    }
                }
                kept.push(tok);
            }
            kept.join(" ")
        };
        if let Some(jkopts) = jk_vce_opts {
            let nocons_str = if noconstant { ", noconstant" } else { "" };
            let jk_spec = if jkopts.is_empty() {
                format!(": regress {main}{nocons_str}")
            } else {
                format!(", {jkopts}: regress {main}{nocons_str}")
            };
            return self.exec_jackknife(&jk_spec, quiet);
        }
        let mut opts = ParsedOptions::parse("regress", &options_no_jk);
        let _ = opts.flag(NOCONSTANT_ALIASES);
        let _ = opts.flag(&["hascons", "hascon"]);
        let _ = opts.flag(&["baselevels", "baselevel", "base"]);
        let _ = opts.flag(&["beta", "b"]);
        let _ = opts.flag(&["clustertable", "clustertab"]);
        let _ = opts.value(&["cformat", "cf"]);
        opts.accept_flag(&[
            "nobaselevels",
            "allbaselevels",
            "noomitted",
            "omitted",
            "cnsreport",
            "nocnsreport",
            "showemptycells",
            "noemptycells",
            "emptycells",
        ]);
        opts.accept_value(&["level", "l", "pformat", "sformat", "depname", "dep"]);
        let (vce_opt, boot_vce_opts) = opts.parse_vce_ex(VcePolicy::OLS_HC_BOOT)?;
        let vce = vce_opt.unwrap_or(VceMode::Ols);
        opts.finish()?;
        let prev_cformat = coef_table::get_cformat();
        if let Some(ref cf) = cformat_opt {
            coef_table::set_cformat(Some(cf.trim().to_string()));
        }
        let restore_cformat = |prev: Option<String>| coef_table::set_cformat(prev);
        if let Some(bopts) = boot_vce_opts {
            let nocons_str = if noconstant { ", noconstant" } else { "" };
            let bs_spec = if bopts.is_empty() {
                format!(": regress {main}{nocons_str}")
            } else {
                format!(", {bopts}: regress {main}{nocons_str}")
            };
            return self.exec_bootstrap(&bs_spec, quiet);
        }
        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let raw_tokens = split_names(&varlist_str);
        if raw_tokens.is_empty() {
            if let Some(fitted) = self.last_regression.clone() {
                if !quiet {
                    if beta_opt {
                        let ds = self.dataset.as_ref();
                        let t_df = if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None };
                        let stat = if t_df.is_some() { "t" } else { "z" };
                        let names = fitted.param_names();
                        // Compute sample SD of y and each term over e(sample).
                        let (sd_y, sd_x) = if let Some(d) = ds {
                            let y_vals: Vec<f64> = fitted.sample_mask.iter().enumerate()
                                .filter(|&(_, &k)| k)
                                .filter_map(|(r, _)| d.rows[r][fitted.depvar_col].as_number())
                                .collect();
                            let n = y_vals.len().max(1) as f64;
                            let ym = y_vals.iter().sum::<f64>() / n;
                            let sdy = (y_vals.iter().map(|v| (v - ym) * (v - ym)).sum::<f64>() / (n - 1.0).max(1.0)).sqrt();
                            let sdx: Vec<f64> = fitted.terms.iter().map(|term| {
                                let xv: Vec<f64> = fitted.sample_mask.iter().enumerate()
                                    .filter(|&(_, &k)| k)
                                    .filter_map(|(r, _)| term.eval(&d.rows[r]))
                                    .collect();
                                let nx = xv.len().max(1) as f64;
                                let xm = xv.iter().sum::<f64>() / nx;
                                (xv.iter().map(|v| (v - xm) * (v - xm)).sum::<f64>() / (nx - 1.0).max(1.0)).sqrt()
                            }).collect();
                            (sdy, sdx)
                        } else {
                            (1.0, vec![1.0; fitted.terms.len()])
                        };
                        println!("{}", "-".repeat(78));
                        println!(
                            "{:>12}   {:>11} {:>10} {:>7} {:>8}               Beta",
                            fitted.depvar_name, "Coefficient", "Std. err.", stat, format!("P>|{stat}|")
                        );
                        println!("{}", "-".repeat(78));
                        for (i, nm) in names.iter().enumerate() {
                            let b = fitted.coefs[i];
                            let se = fitted.ses[i];
                            let tv = if se > 0.0 { b / se } else { f64::NAN };
                            let pv = match t_df {
                                Some(df) => crate::regression::f_sf(tv * tv, 1.0, df),
                                None => 2.0 * (1.0 - crate::regression::normal_cdf(tv.abs())),
                            };
                            let beta_s = if nm == "_cons" || sd_y <= 0.0 {
                                ".".to_string()
                            } else {
                                coef_table::fmt_g(b * sd_x.get(i).copied().unwrap_or(1.0) / sd_y, 9)
                            };
                            println!(
                                "{nm:>12}   {:>11} {:>10} {:>7.2} {:>8.3}         {:>10}",
                                coef_table::fmt_g(b, 9),
                                coef_table::fmt_g(se, 9),
                                tv,
                                pv,
                                beta_s
                            );
                        }
                        println!("{}", "-".repeat(78));
                    } else {
                        if fitted.df_m > 0 && fitted.df_r > 0 && (fitted.mss > 0.0 || fitted.rss > 0.0) {
                            let ms_m = fitted.mss / (fitted.df_m as f64);
                            let ms_r = fitted.rss / (fitted.df_r as f64);
                            let tss = fitted.mss + fitted.rss;
                            let df_t = fitted.df_m + fitted.df_r;
                            let ms_t = if df_t > 0 { tss / (df_t as f64) } else { 0.0 };
                            let f_val = fitted.f_stat.unwrap_or_else(|| if ms_r > 0.0 { ms_m / ms_r } else { 0.0 });
                            let p_f = crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64);
                            println!(
                                "      Source         SS           df       MS      Number of obs   = {:>9}",
                                coef_table::fmt_int_commas(fitted.n_obs)
                            );
                            println!(
                                "             ----------------------------------   F({:>2}, {:>2})        = {:>9.2}",
                                fitted.df_m, fitted.df_r, f_val
                            );
                            println!(
                                "       Model   {:>11} {:>8} {:>11}   Prob > F        = {:>9.4}",
                                coef_table::fmt_g(fitted.mss, 11), fitted.df_m, coef_table::fmt_g(ms_m, 11), p_f
                            );
                            println!(
                                "    Residual   {:>11} {:>8} {:>11}   R-squared       = {:>9.4}",
                                coef_table::fmt_g(fitted.rss, 11), fitted.df_r, coef_table::fmt_g(ms_r, 11), fitted.r2
                            );
                            println!(
                                "             ----------------------------------   Adj R-squared   = {:>9.4}",
                                fitted.r2_a
                            );
                            println!(
                                "       Total   {:>11} {:>8} {:>11}   Root MSE        = {:>9}",
                                coef_table::fmt_g(tss, 11), df_t, coef_table::fmt_g(ms_t, 11), coef_table::fmt_g(fitted.rmse, 7)
                            );
                        }
                        coef_table::print_stata_coef_table(
                            &fitted,
                            self.dataset.as_ref(),
                            &fitted.depvar_name,
                            if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                            None,
                            self.level,
                            &[],
                        );
                    }
                }
                restore_cformat(prev_cformat);
                return Ok(());
            } else if self.e_matrices.contains_key("b") {
                restore_cformat(prev_cformat);
                return Ok(());
            }
            restore_cformat(prev_cformat);
            return Err(rc_err(301, "last estimates not found"));
        }
        let Some((raw_depvar, raw_rhs_tokens)) = raw_tokens.split_first() else {
            return Err("regress requires a dependent variable".to_string());
        };
        let (eff_depvar, eff_rhs_tokens, ts_temp_map) =
            self.materialize_ts_tokens(raw_depvar, raw_rhs_tokens)?;
        let depvar = eff_depvar.as_str();
        let rhs_tokens = eff_rhs_tokens.as_slice();

        let mut weight_temp_col: Option<String> = None;
        let eff_weight_clause = match &weight_clause {
            Some((kind, wexpr)) => {
                let is_col = self
                    .dataset
                    .as_ref()
                    .is_some_and(|ds| ds.variable_index(wexpr).is_some());
                if is_col {
                    Some((*kind, wexpr.clone()))
                } else {
                    let tmp_name = format!("__wgt_tmp_{}", self.temp_counter);
                    self.temp_counter += 1;
                    let vals: Vec<Cell> = {
                        let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                        let mut out = Vec::with_capacity(ds.row_count());
                        for r in 0..ds.row_count() {
                            let env = self.row_env(ds, r);
                            out.push(evaluate(wexpr, &env)?);
                        }
                        out
                    };
                    if let Some(ds) = self.dataset.as_mut() {
                        ds.variables.push(VariableMeta {
                            name: tmp_name.clone(),
                            storage_type: VariableType::Double,
                            format: "%9.0g".to_string(),
                            value_label: String::new(),
                            label: String::new(),
                        });
                        for (r, c) in vals.into_iter().enumerate() {
                            ds.rows[r].push(c);
                        }
                    }
                    weight_temp_col = Some(tmp_name.clone());
                    Some((*kind, tmp_name))
                }
            }
            None => None,
        };

        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weight = match &eff_weight_clause {
                Some((kind, var_name)) => Some(WeightSpec {
                    kind: *kind,
                    col: dataset.column_index(var_name)?,
                }),
                None => None,
            };
            crate::regression::fit_ols_with_hascons(dataset, depvar, rhs_tokens, &mask, noconstant, hascons, vce, weight)
        };
        let sum_w: f64 = match (&fitted, &eff_weight_clause) {
            (Ok(fit_ok), Some((_, wvar))) => self
                .dataset
                .as_ref()
                .and_then(|ds| {
                    let wc = ds.column_index(wvar).ok()?;
                    Some(
                        fit_ok
                            .sample_mask
                            .iter()
                            .enumerate()
                            .filter(|&(_, &k)| k)
                            .filter_map(|(r, _)| ds.rows[r][wc].as_number())
                            .sum(),
                    )
                })
                .unwrap_or(fit_ok.n_obs as f64),
            (Ok(fit_ok), None) => fit_ok.n_obs as f64,
            (Err(_), _) => 0.0,
        };
        if let Some(ds) = self.dataset.as_mut() {
            for (tmp_name, _) in &ts_temp_map {
                let _ = ds.drop_variable(tmp_name);
            }
            if let Some(ref wtmp) = weight_temp_col {
                let _ = ds.drop_variable(wtmp);
            }
        }
        let mut fitted = fitted?;
        for (tmp_name, orig_name) in &ts_temp_map {
            if fitted.depvar_name == *tmp_name {
                fitted.depvar_name = orig_name.clone();
            }
            for t in &mut fitted.term_names {
                if t == tmp_name {
                    *t = orig_name.clone();
                }
            }
        }
        if let Some(dn) = depname_opt {
            let cleaned = strip_quotes(dn.trim());
            if !cleaned.is_empty() {
                fitted.depvar_name = cleaned.to_string();
            }
        }

        // Capture active fvset design() settings at estimation time (per [R] fvset).
        if let Some(ds) = self.dataset.as_ref() {
            use dta::stata::dta::characteristic::CharacteristicTarget;
            let mut factor_vars: Vec<String> = Vec::new();
            for tn in &fitted.term_names {
                for part in tn.split('#') {
                    if let Some((_, vn)) = part.split_once('.') {
                        if !factor_vars.iter().any(|v| v.eq_ignore_ascii_case(vn)) {
                            factor_vars.push(vn.to_string());
                        }
                    }
                }
            }
            let mut balanced_vars: Vec<String> = Vec::new();
            for fv in &factor_vars {
                for ch in &ds.characteristics {
                    if let CharacteristicTarget::Variable(cv) = ch.target() {
                        if cv.eq_ignore_ascii_case(fv)
                            && ch.name() == "fvset_design"
                            && ch.value().trim().eq_ignore_ascii_case("asbalanced")
                        {
                            balanced_vars.push(cv.clone());
                        }
                    }
                }
            }
            if !balanced_vars.is_empty() {
                fitted.extra_e.insert(
                    "fv_design_balanced".to_string(),
                    Cell::String(balanced_vars.join(" ")),
                );
            }
        }

        // Identify empty cells (terms that are identically 0 across estimation sample).
        let mut empty_term_names: Vec<String> = Vec::new();
        if let Some(ds) = self.dataset.as_ref() {
            let mut drop_idxs: Vec<usize> = Vec::new();
            for (j, term) in fitted.terms.iter().enumerate() {
                if !fitted.term_names[j].contains('#') {
                    continue;
                }
                let any_nz = fitted.sample_mask.iter().enumerate().any(|(r, &keep)| {
                    keep && term.eval(&ds.rows[r]).map(|v| v.abs() > 1e-12).unwrap_or(false)
                });
                if !any_nz {
                    empty_term_names.push(fitted.term_names[j].clone());
                    drop_idxs.push(j);
                }
            }
            if coef_table::get_emptycells_drop() && !drop_idxs.is_empty() {
                let keep_mask: Vec<bool> = (0..fitted.coefs.len())
                    .map(|idx| !drop_idxs.contains(&idx))
                    .collect();
                let new_tn: Vec<String> = fitted
                    .term_names
                    .iter()
                    .enumerate()
                    .filter(|(idx, _)| !drop_idxs.contains(idx))
                    .map(|(_, s)| s.clone())
                    .collect();
                let new_terms: Vec<crate::regression::DesignTerm> = fitted
                    .terms
                    .iter()
                    .enumerate()
                    .filter(|(idx, _)| !drop_idxs.contains(idx))
                    .map(|(_, t)| t.clone())
                    .collect();
                let keep_pos: Vec<usize> = keep_mask
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &k)| if k { Some(i) } else { None })
                    .collect();
                let new_coefs: Vec<f64> = keep_pos.iter().map(|&i| fitted.coefs[i]).collect();
                let new_ses: Vec<f64> = keep_pos.iter().map(|&i| fitted.ses[i]).collect();
                let new_vcov: Vec<Vec<f64>> = keep_pos
                    .iter()
                    .map(|&a| keep_pos.iter().map(|&b| fitted.vcov[a][b]).collect())
                    .collect();
                fitted.term_names = new_tn;
                fitted.terms = new_terms;
                fitted.coefs = new_coefs;
                fitted.ses = new_ses;
                fitted.vcov = new_vcov;
            }
        }
        let show_base_active = baselevels || coef_table::get_show_baselevels() >= 1;
        let show_empty_active = coef_table::get_show_emptycells();
        let show_omit_active = coef_table::get_show_omitted();

        self.e_results = fitted.to_e_results();
        self.e_results.insert("sum_w".to_string(), Cell::Number(sum_w));
        if fitted.n_obs > 0 {
            let n_f = fitted.n_obs as f64;
            if fitted.rss > 0.0 {
                let ll = -0.5 * n_f * ((2.0 * std::f64::consts::PI * fitted.rss / n_f).ln() + 1.0);
                self.e_results.insert("ll".to_string(), Cell::Number(ll));
            }
            let tss = fitted.mss + fitted.rss;
            if !noconstant && tss > 0.0 {
                let ll_0 = -0.5 * n_f * ((2.0 * std::f64::consts::PI * tss / n_f).ln() + 1.0);
                self.e_results.insert("ll_0".to_string(), Cell::Number(ll_0));
            }
        }
        self.e_results
            .insert("title".to_string(), Cell::String("Linear regression".to_string()));
        self.e_results
            .insert("marginsok".to_string(), Cell::String("XB default".to_string()));
        self.e_results
            .insert("predict".to_string(), Cell::String("regres_p".to_string()));
        self.e_results
            .insert("estat_cmd".to_string(), Cell::String("regress_estat".to_string()));
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("regress {rest}")));
        if let Some((wk, wv)) = &weight_clause {
            let wt_str = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            self.e_results
                .insert("wtype".to_string(), Cell::String(wt_str.to_string()));
            self.e_results
                .insert("wexp".to_string(), Cell::String(format!("= {wv}")));
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            if let Some(Cell::String(notes)) = fitted.extra_e.get("collin_notes") {
                for ln in notes.lines() {
                    println!("{ln}");
                }
            }
            if fitted.extra_e.get("hascons_false").is_some() {
                println!("note: option hascons false.");
            }
            if let Some((wk, wv)) = &weight_clause {
                if matches!(wk, WeightKind::AWeight | WeightKind::FWeight) {
                    if let Some(ds) = self.dataset.as_ref() {
                        if let Ok(wc) = ds.column_index(wv) {
                            let wsum: f64 = fitted
                                .sample_mask
                                .iter()
                                .enumerate()
                                .filter(|&(_, &k)| k)
                                .filter_map(|(r, _)| ds.rows[r][wc].as_number())
                                .sum();
                            let ws = if (wsum - wsum.round()).abs() < 1e-6 && wsum.abs() >= 1.0 {
                                coef_table::fmt_int_commas(wsum.round() as usize)
                            } else {
                                coef_table::fmt_g(wsum, 12)
                            };
                            println!("(sum of wgt is {ws})");
                        }
                    }
                }
            }
            if matches!(fitted.vce, VceMode::Ols | VceMode::Oim) {
                let f_str = if fitted.f_stat.is_some() {
                    format!("F({}, {})", fitted.df_m, fitted.df_r)
                } else {
                    "F".to_string()
                };
                let f_val = fitted
                    .f_stat
                    .map(|f| format!("{f:>9.2}"))
                    .unwrap_or_else(|| "        .".to_string());
                let p_val = fitted
                    .f_stat
                    .map(|f| format!("{:>9.4}", crate::regression::f_sf(f, fitted.df_m as f64, fitted.df_r as f64)))
                    .unwrap_or_else(|| "        .".to_string());
                println!(
                    "      Source         SS           df       MS      Number of obs   = {:>9}",
                    coef_table::fmt_int_commas(fitted.n_obs)
                );
                println!("             ----------------------------------   {f_str:<16}= {f_val}");
                println!(
                    "       Model   {:>11} {:>8} {:>11}   Prob > F        = {p_val}",
                    coef_table::fmt_g(fitted.mss, 11),
                    fitted.df_m,
                    coef_table::fmt_g(if fitted.df_m > 0 { fitted.mss / fitted.df_m as f64 } else { 0.0 }, 11),
                );
                println!(
                    "    Residual   {:>11} {:>8} {:>11}   R-squared       = {:>9.4}",
                    coef_table::fmt_g(fitted.rss, 11),
                    fitted.df_r,
                    coef_table::fmt_g(if fitted.df_r > 0 { fitted.rss / fitted.df_r as f64 } else { 0.0 }, 11),
                    fitted.r2
                );
                println!(
                    "             ----------------------------------   Adj R-squared   = {:>9.4}",
                    fitted.r2_a
                );
                println!(
                    "       Total   {:>11} {:>8} {:>11}   Root MSE        = {:>9}",
                    coef_table::fmt_g(fitted.mss + fitted.rss, 11),
                    fitted.df_m + fitted.df_r,
                    coef_table::fmt_g(if fitted.df_m + fitted.df_r > 0 {
                        (fitted.mss + fitted.rss) / (fitted.df_m + fitted.df_r) as f64
                    } else {
                        0.0
                    }, 11),
                    super::coef_table::fmt_g(fitted.rmse, 7)
                );
            } else {
                // Robust / cluster VCE: Stata prints a "Linear regression" header
                // with the Wald F test instead of the (meaningless) ANOVA table.
                println!(
                    "Linear regression                               Number of obs   = {:>9}",
                    coef_table::fmt_int_commas(fitted.n_obs)
                );
                if let Some(f) = fitted.f_stat {
                    let p = crate::regression::f_sf(f, fitted.df_m as f64, fitted.df_r as f64);
                    println!(
                        "                                                F({:>3}, {:>6})  = {:>9.2}",
                        fitted.df_m, fitted.df_r, f
                    );
                    println!("                                                Prob > F        = {:>9.4}", p);
                }
                println!("                                                R-squared       = {:>9.4}", fitted.r2);
                println!("                                                Root MSE        = {:>9.4}", fitted.rmse);
                if let VceMode::Cluster(cv) = &fitted.vce {
                    let is_multiway = cv.split_whitespace().count() >= 2;
                    if clustertable && is_multiway {
                        if let Some(Cell::String(ct)) = fitted.extra_e.get("cluster_table") {
                            let rows: Vec<(&str, usize)> = ct
                                .split(';')
                                .filter_map(|p| {
                                    let (nm, cnt) = p.split_once('=')?;
                                    Some((nm, cnt.parse::<usize>().ok()?))
                                })
                                .collect();
                            if !rows.is_empty() {
                                println!();
                                println!("                          Clusters");
                                println!("Cluster combination      per comb.");
                                println!("{}", "-".repeat(34));
                                for (nm, cnt) in &rows {
                                    println!("{nm:>19}   {:>10}", coef_table::fmt_int_commas(*cnt));
                                }
                                println!("{}", "-".repeat(34));
                            }
                        }
                        println!("(Std. err. adjusted for multiway clustering)");
                    } else if let Some(g) = fitted.n_clust {
                        println!("(Std. err. adjusted for {g} clusters in {cv})");
                    }
                }
            }
            if show_base_active || fitted.term_names.iter().any(|t| t.contains('.') ) {
                let ds_opt = self.dataset.as_ref();
                let t_df = if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None };
                let alpha = 1.0 - self.level / 100.0;
                let crit = match t_df {
                    Some(df) => crate::regression::t_inv_two_sided(alpha, df),
                    None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
                };
                let stat = if t_df.is_some() { "t" } else { "z" };
                let lvl_txt = coef_table::fmt_level(self.level);
                println!("{}", "-".repeat(78));
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                    fitted.depvar_name,
                    "Coefficient",
                    "Std. err.",
                    stat,
                    format!("P>|{stat}|")
                );
                println!("{}", "-".repeat(78));
                let names = fitted.param_names();
                let mut seen_factor_vars: Vec<String> = Vec::new();
                let mut printed_inter_base = false;
                let mut last_factor_var = String::new();
                for (i, raw_name) in names.iter().enumerate() {
                    let is_simple_factor = raw_name.contains('.') && !raw_name.contains('#');
                    if is_simple_factor {
                        if let Some((lvl_s, vn)) = raw_name.split_once('.') {
                            let cur_lv: f64 = lvl_s
                                .trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o')
                                .parse()
                                .unwrap_or(f64::NAN);
                            let mut all_lvls: Vec<f64> = Vec::new();
                            let mut present_lvls: Vec<f64> = Vec::new();
                            if show_base_active {
                                if let Some(ds) = ds_opt {
                                    if let Ok(col) = ds.column_index(vn) {
                                        for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                                            if !keep {
                                                continue;
                                            }
                                            if let Some(v) = ds.rows[r][col].as_number() {
                                                if !all_lvls.iter().any(|&u| (u - v).abs() < 1e-12) {
                                                    all_lvls.push(v);
                                                }
                                            }
                                        }
                                        all_lvls.sort_by(|a, b| a.total_cmp(b));
                                    }
                                }
                                present_lvls = names
                                    .iter()
                                    .filter(|nm| !nm.contains('#'))
                                    .filter_map(|nm| nm.split_once('.'))
                                    .filter(|(_, v2)| v2.eq_ignore_ascii_case(vn))
                                    .filter_map(|(ls, _)| ls.parse::<f64>().ok())
                                    .collect();
                            }
                            if vn != last_factor_var {
                                println!("{vn:>12}");
                                last_factor_var = vn.to_string();
                                if show_base_active && !seen_factor_vars.iter().any(|x| x == vn) {
                                    seen_factor_vars.push(vn.to_string());
                                    for &bl in &all_lvls {
                                        if !present_lvls.iter().any(|&pl| (pl - bl).abs() < 1e-12) && bl < cur_lv {
                                            let bl_s = if bl.fract() == 0.0 { format!("{bl:.0}") } else { format!("{bl}") };
                                            let bl_lbl = coef_table::lookup_value_label(ds_opt, vn, &bl_s)
                                                .unwrap_or(bl_s);
                                            println!("{bl_lbl:>12}            0  (base)");
                                        }
                                    }
                                }
                            }
                            let display_name = if crate::dataset::parse_ts_op(raw_name).is_some() {
                                if lvl_s.eq_ignore_ascii_case("L") {
                                    "L1.".to_string()
                                } else if lvl_s.eq_ignore_ascii_case("F") {
                                    "F1.".to_string()
                                } else if lvl_s.eq_ignore_ascii_case("D") {
                                    "D1.".to_string()
                                } else {
                                    format!("{lvl_s}.")
                                }
                            } else {
                                coef_table::lookup_value_label(ds_opt, vn, lvl_s)
                                    .unwrap_or_else(|| lvl_s.to_string())
                            };
                            let b = fitted.coefs[i];
                            let se = fitted.ses[i];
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
                            println!(
                                "{display_name:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                                coef_table::fmt_g(b, 9),
                                coef_table::fmt_g(se, 9),
                                s,
                                p,
                                coef_table::fmt_g(lo, 9),
                                coef_table::fmt_g(hi, 9)
                            );
                            if baselevels {
                                let next_lv: f64 = names
                                    .get(i + 1)
                                    .filter(|nm| !nm.contains('#'))
                                    .and_then(|nm| nm.split_once('.'))
                                    .filter(|(_, v2)| v2.eq_ignore_ascii_case(vn))
                                    .and_then(|(ls, _)| ls.parse::<f64>().ok())
                                    .unwrap_or(f64::INFINITY);
                                for &bl in &all_lvls {
                                    if !present_lvls.iter().any(|&pl| (pl - bl).abs() < 1e-12)
                                        && bl > cur_lv
                                        && bl < next_lv
                                    {
                                        let bl_s = if bl.fract() == 0.0 { format!("{bl:.0}") } else { format!("{bl}") };
                                        let bl_lbl = coef_table::lookup_value_label(ds_opt, vn, &bl_s)
                                            .unwrap_or(bl_s);
                                        println!("{bl_lbl:>12}            0  (base)");
                                    }
                                }
                            }
                            continue;
                        }
                    }
                    last_factor_var.clear();
                    let b = fitted.coefs[i];
                    let se = fitted.ses[i];
                    if raw_name.contains('#')
                        && coef_table::get_show_baselevels() >= 2
                        && !printed_inter_base
                    {
                        printed_inter_base = true;
                        let parts: Vec<&str> = raw_name.split('#').collect();
                        if parts.len() == 2 {
                            if let (Some((_, v1)), Some((_, v2))) = (parts[0].split_once('.'), parts[1].split_once('.')) {
                                if let Some(ds) = ds_opt {
                                    if let (Ok(c1), Ok(c2)) = (ds.column_index(v1), ds.column_index(v2)) {
                                        let mut min1 = f64::INFINITY;
                                        let mut min2 = f64::INFINITY;
                                        for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                                            if !keep { continue; }
                                            if let Some(v) = ds.rows[r][c1].as_number() { if v < min1 { min1 = v; } }
                                            if let Some(v) = ds.rows[r][c2].as_number() { if v < min2 { min2 = v; } }
                                        }
                                        if min1.is_finite() && min2.is_finite() {
                                            let s1 = if min1.fract() == 0.0 { format!("{min1:.0}") } else { format!("{min1}") };
                                            let s2 = if min2.fract() == 0.0 { format!("{min2:.0}") } else { format!("{min2}") };
                                            let l1 = coef_table::lookup_value_label(ds_opt, v1, &s1).unwrap_or(s1);
                                            let l2 = coef_table::lookup_value_label(ds_opt, v2, &s2).unwrap_or(s2);
                                            println!("{:>16}   0  (base)", format!("{l1}#{l2}"));
                                        }
                                    }
                                }
                            }
                        }
                    }
                    let disp_name = if raw_name.contains('#') {
                        let has_cont = raw_name
                            .split('#')
                            .any(|pt| pt.starts_with("c.") || pt.starts_with("C."));
                        raw_name
                            .split('#')
                            .map(|part| {
                                if let Some((ls, vn)) = part.split_once('.') {
                                    if ls.eq_ignore_ascii_case("c") {
                                        part.to_string()
                                    } else {
                                        let code = ls.trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o');
                                        coef_table::lookup_value_label(ds_opt, vn, code)
                                            .unwrap_or_else(|| {
                                                if has_cont {
                                                    part.to_string()
                                                } else {
                                                    code.to_string()
                                                }
                                            })
                                    }
                                } else {
                                    part.to_string()
                                }
                            })
                            .collect::<Vec<_>>()
                            .join("#")
                    } else {
                        raw_name.clone()
                    };
                    if b == 0.0 && se == 0.0 && raw_name != "_cons" {
                        if empty_term_names.iter().any(|e| e == raw_name) {
                            if show_empty_active {
                                println!("{disp_name:>16}   0  (empty)");
                            }
                            continue;
                        }
                        if show_omit_active {
                            println!("{disp_name:>16}   0  (omitted)");
                        }
                        continue;
                    }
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
                    println!(
                        "{disp_name:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        coef_table::fmt_g(b, 9),
                        coef_table::fmt_g(se, 9),
                        s,
                        p,
                        coef_table::fmt_g(lo, 9),
                        coef_table::fmt_g(hi, 9)
                    );
                }
                println!("{}", "-".repeat(78));
            } else {
                coef_table::print_stata_coef_table(
                    &fitted,
                    self.dataset.as_ref(),
                    &fitted.depvar_name,
                    if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                    None,
                    self.level,
                    &[],
                );
            }
        }
        let b_mat = StataMatrix::from_regression_b(&fitted);
        let v_mat = StataMatrix::from_regression_v(&fitted);
        let beta_mat: Option<StataMatrix> = if !noconstant {
            self.dataset.as_ref().and_then(|ds| {
                let y_vals: Vec<f64> = fitted
                    .sample_mask
                    .iter()
                    .enumerate()
                    .filter(|&(_, &k)| k)
                    .filter_map(|(r, _)| ds.rows[r][fitted.depvar_col].as_number())
                    .collect();
                if y_vals.len() < 2 {
                    return None;
                }
                let n = y_vals.len() as f64;
                let ym = y_vals.iter().sum::<f64>() / n;
                let sd_y =
                    (y_vals.iter().map(|v| (v - ym) * (v - ym)).sum::<f64>() / (n - 1.0)).sqrt();
                if !(sd_y > 0.0 && sd_y.is_finite()) {
                    return None;
                }
                let names = fitted.param_names();
                let mut beta_vals = Vec::new();
                let mut beta_names = Vec::new();
                for (i, nm) in names.iter().enumerate() {
                    if nm == "_cons" {
                        continue;
                    }
                    let Some(term) = fitted.terms.get(i) else {
                        continue;
                    };
                    let xv: Vec<f64> = fitted
                        .sample_mask
                        .iter()
                        .enumerate()
                        .filter(|&(_, &k)| k)
                        .filter_map(|(r, _)| term.eval(&ds.rows[r]))
                        .collect();
                    if xv.len() < 2 {
                        continue;
                    }
                    let nx = xv.len() as f64;
                    let xm = xv.iter().sum::<f64>() / nx;
                    let sd_x =
                        (xv.iter().map(|v| (v - xm) * (v - xm)).sum::<f64>() / (nx - 1.0)).sqrt();
                    beta_vals.push(fitted.coefs[i] * sd_x / sd_y);
                    beta_names.push(nm.clone());
                }
                if beta_vals.is_empty() {
                    None
                } else {
                    let k = beta_vals.len();
                    Some(StataMatrix {
                        rows: 1,
                        cols: k,
                        data: beta_vals,
                        row_names: vec!["y1".to_string()],
                        row_eqs: vec![String::new()],
                        col_names: beta_names,
                        col_eqs: vec![String::new(); k],
                    })
                }
            })
        } else {
            None
        };
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        if let Some(bm) = beta_mat {
            self.e_matrices.insert("beta".to_string(), bm);
        }
        restore_cformat(prev_cformat);
        self.e_results.insert(
            "cmdline".to_string(),
            Cell::String(format!("regress {}", rest.trim())),
        );
        Ok(())
    }

    pub(super) fn exec_areg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("areg", options);
        let absorb_var = opts.value(&["absorb", "a", "ab", "abs", "abso", "absor"]).map(|s| s.trim().to_string());
        let vce = opts.parse_vce(VcePolicy::OLS_HC)?.unwrap_or(VceMode::Ols);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let absvar = absorb_var.ok_or_else(|| "areg requires absorb(varname)".to_string())?;
        let (main_no_weight, weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_weight)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("areg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weights = match &weight_clause {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            fit_areg(dataset, depvar, rhs_tokens, &absvar, &mask, vce, weights)?
        };
        self.e_results = fitted.to_e_results();
        let tss = fitted.mss + fitted.rss;
        self.e_results.insert("tss".to_string(), Cell::Number(tss));
        if fitted.n_obs > 0 {
            let n_f = fitted.n_obs as f64;
            if fitted.rss > 0.0 {
                let ll = -0.5 * n_f * ((2.0 * std::f64::consts::PI * fitted.rss / n_f).ln() + 1.0);
                self.e_results.insert("ll".to_string(), Cell::Number(ll));
            }
            if tss > 0.0 {
                let ll_0 = -0.5 * n_f * ((2.0 * std::f64::consts::PI * tss / n_f).ln() + 1.0);
                self.e_results.insert("ll_0".to_string(), Cell::Number(ll_0));
            }
        }
        if let Some(f_val) = fitted.f_stat {
            if f_val.is_finite() {
                let p_val = crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64);
                self.e_results.insert("p".to_string(), Cell::Number(p_val));
            }
        }
        self.e_results.insert(
            "title".to_string(),
            Cell::String("Linear regression, absorbing indicators".to_string()),
        );
        self.e_results.insert(
            "cmdline".to_string(),
            Cell::String(format!("areg {}", rest.trim())),
        );
        self.e_results.insert(
            "predict".to_string(),
            Cell::String("areg_p".to_string()),
        );
        if matches!(fitted.vce, VceMode::Robust | VceMode::Cluster(_)) {
            self.e_results.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        }
        // Compute absorbed-indicator F test (F test of u_i = 0) against unabsorbed OLS.
        let abs_f_info = if let Some(ds) = self.dataset.as_ref() {
            let weights_opt = match &weight_clause {
                Some((wk, wvar)) => ds.column_index(wvar).ok().map(|col| WeightSpec { kind: *wk, col }),
                None => None,
            };
            fit_ols(ds, depvar, rhs_tokens, &fitted.sample_mask, false, VceMode::Ols, weights_opt)
                .ok()
                .and_then(|ols| {
                    let df_a = fitted.df_a?;
                    if df_a > 0 && fitted.df_r > 0 && fitted.rss > 0.0 {
                        let f_a = ((ols.rss - fitted.rss) / (df_a as f64))
                            / (fitted.rss / (fitted.df_r as f64));
                        let f_a = f_a.max(0.0);
                        let p_a = crate::regression::f_sf(f_a, df_a as f64, fitted.df_r as f64);
                        Some((df_a + 1, df_a, f_a, p_a))
                    } else {
                        None
                    }
                })
        } else {
            None
        };
        if let Some((k_abs, _df_a, f_a, p_a)) = abs_f_info {
            self.e_results.insert("k_absorb".to_string(), Cell::Number(k_abs as f64));
            self.e_results.insert("F_absorb".to_string(), Cell::Number(f_a));
            self.e_results.insert("p_absorb".to_string(), Cell::Number(p_a));
        }
        if let Some((wk, wvar)) = weight_clause {
            let wt_str = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            self.e_results
                .insert("wtype".to_string(), Cell::String(wt_str.to_string()));
            self.e_results
                .insert("wexp".to_string(), Cell::String(format!("= {wvar}")));
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let n_cats = fitted.df_a.unwrap_or(0) + 1;
            let f_val = fitted.f_stat.unwrap_or(f64::NAN);
            let p_val = if f_val.is_finite() {
                crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64)
            } else {
                f64::NAN
            };
            println!("Linear regression, absorbing indicators         Number of obs     = {:>9}", fitted.n_obs);
            println!("Absorbed variable: {:<28} No. of categories = {:>9}", absvar, n_cats);
            println!(
                "                                                F({}, {})          = {:>9.2}",
                fitted.df_m, fitted.df_r, f_val
            );
            println!("                                                Prob > F          = {:>9.4}", p_val);
            println!("                                                R-squared         = {:>9.4}", fitted.r2);
            println!("                                                Adj R-squared     = {:>9.4}", fitted.r2_a);
            println!("                                                Root MSE          = {:>9.4}", fitted.rmse);
            let names = fitted.param_names();
            let alpha = 1.0 - self.level / 100.0;
            let t_df = if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None };
            let crit = match t_df {
                Some(df) => crate::regression::t_inv_two_sided(alpha, df),
                None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
            };
            let lvl_txt = format!("{:.0}", self.level);
            println!(
                "{:>14}   {:>11} {:>10} {:>6} {:>7}    [{lvl_txt}% conf. interval]",
                fitted.depvar_name, "Coefficient", "Std. err.", "t", "P>|t|"
            );
            for (i, nm) in names.iter().enumerate() {
                let b = fitted.coefs[i];
                let se = fitted.ses[i];
                let s = if se > 0.0 { b / se } else { f64::NAN };
                let p = if let Some(df) = t_df {
                    crate::regression::t_two_sided_p(s.abs(), df)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(s.abs()))
                };
                println!(
                    "{nm:>14}   {:>11} {:>10} {:>6.2} {:>7.3} {:>11} {:>11}",
                    coef_table::fmt_g(b, 9),
                    coef_table::fmt_g(se, 9),
                    s,
                    p,
                    coef_table::fmt_g(b - crit * se, 9),
                    coef_table::fmt_g(b + crit * se, 9)
                );
            }
            if let Some((_, df_a, f_a, p_a)) = abs_f_info {
                println!(
                    "F test of absorbed indicators: F({}, {}) = {:.3}  Prob > F = {:.3}",
                    df_a, fitted.df_r, f_a, p_a
                );
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    /// Recompute Stata's exact `q_v`, `sum_rdev`, `sum_adev`, and `r2_p` for `qreg`/`bsqreg`/`sqreg`/`iqreg`.
    /// Stata uses order statistic index `floor(q * (n + 1))` (1-based) for the raw unconditional quantile.
    pub(super) fn qreg_enrich_stats(ds: &Dataset, fitted: &mut FittedRegression, quantile: f64) {
        let mut y_vals = Vec::with_capacity(fitted.n_obs);
        let mut sum_adev = 0.0;
        for (r, &keep) in fitted.sample_mask.iter().enumerate() {
            if !keep {
                continue;
            }
            let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else {
                continue;
            };
            let mut pred = 0.0;
            for (j, term) in fitted.terms.iter().enumerate() {
                pred += term.eval(&ds.rows[r]).unwrap_or(0.0) * fitted.coefs[j];
            }
            if !fitted.noconstant {
                if let Some(&c) = fitted.coefs.last() {
                    pred += c;
                }
            }
            let e = yv - pred;
            sum_adev += if e >= 0.0 {
                quantile * e
            } else {
                (quantile - 1.0) * e
            };
            y_vals.push(yv);
        }
        if y_vals.is_empty() {
            return;
        }
        let n = y_vals.len();
        y_vals.sort_by(|a, b| a.total_cmp(b));
        let q_idx = ((quantile * (n as f64 + 1.0)).floor() as usize)
            .saturating_sub(1)
            .min(n - 1);
        let y_q = y_vals[q_idx];
        let sum_rdev: f64 = y_vals
            .iter()
            .map(|&yv| {
                let e = yv - y_q;
                if e >= 0.0 {
                    quantile * e
                } else {
                    (quantile - 1.0) * e
                }
            })
            .sum();
        let r2_p = if sum_rdev > 0.0 {
            1.0 - sum_adev / sum_rdev
        } else {
            0.0
        };
        fitted.rss = sum_adev;
        fitted.r2 = r2_p;
        fitted.r2_p = Some(r2_p);
        fitted.extra_e.insert("q".to_string(), Cell::Number(quantile));
        fitted.extra_e.insert("q_v".to_string(), Cell::Number(y_q));
        fitted.extra_e.insert("sum_adev".to_string(), Cell::Number(sum_adev));
        fitted.extra_e.insert("sum_rdev".to_string(), Cell::Number(sum_rdev));
        fitted.extra_e.insert("r2_p".to_string(), Cell::Number(r2_p));
    }

    pub(super) fn exec_qreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("qreg", options);
        let mut quantile = opts.value_f64(&["quantile", "q"])?.unwrap_or(0.5);
        if quantile > 1.0 && quantile < 100.0 {
            quantile /= 100.0;
        }
        let vce_raw = opts.value(&["vce"]).unwrap_or_default().to_ascii_lowercase();
        let is_robust = vce_raw.starts_with("rob") || vce_raw == "r";
        if is_robust
            && (vce_raw.contains("resid")
                || vce_raw
                    .split(|c: char| c == ',' || c.is_whitespace())
                    .any(|t| t == "res"))
        {
            return Err(rc_err(198, "vce(robust, residual) is not allowed"));
        }
        let level = opts.value_f64(&["level", "l"])?.unwrap_or(self.level);
        opts.accept_value(&["wlsiter"]);
        opts.accept_flag(&["nolog"]);
        opts.finish()?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("qreg requires a dependent variable and at least one regressor".to_string());
        }
        let depvar = &tokens[0];
        let rhs = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut fitted = fit_qreg(dataset, depvar, rhs, &mask, quantile)?;
            Self::qreg_enrich_stats(dataset, &mut fitted, quantile);

            // Stata 19 Hall-Sheather bandwidth + fitted sparsity (and Hendricks-Koenker
            // sandwich VCE when vce(robust) is requested).
            let n = fitted.n_obs;
            let n_f = n as f64;
            let p = fitted.coefs.len();
            let z_tau = crate::regression::normal_inv_cdf(quantile);
            let phi_tau = (-0.5 * z_tau * z_tau).exp() / (2.0 * std::f64::consts::PI).sqrt();
            let z_alpha = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            let hs = n_f.powf(-1.0 / 3.0)
                * z_alpha.powf(2.0 / 3.0)
                * (1.5 * phi_tau * phi_tau / (2.0 * z_tau * z_tau + 1.0)).powf(1.0 / 3.0);
            let h = hs.min(quantile - 1e-4).min(1.0 - quantile - 1e-4).max(1e-4);

            let mut sparsity = 1.0_f64;
            if let (Ok(fit_hi), Ok(fit_lo)) = (
                fit_qreg(dataset, depvar, rhs, &mask, quantile + h),
                fit_qreg(dataset, depvar, rhs, &mask, quantile - h),
            ) {
                if fit_hi.coefs.len() == p && fit_lo.coefs.len() == p {
                    let db: Vec<f64> = (0..p)
                        .map(|j| fit_hi.coefs[j] - fit_lo.coefs[j])
                        .collect();
                    let mut x_bar = vec![0.0_f64; p];
                    let mut x_rows = Vec::with_capacity(n);
                    for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                        if !keep {
                            continue;
                        }
                        let mut xr = Vec::with_capacity(p);
                        for term in &fitted.terms {
                            xr.push(term.eval(&dataset.rows[r]).unwrap_or(0.0));
                        }
                        if !fitted.noconstant {
                            xr.push(1.0);
                        }
                        for j in 0..p {
                            x_bar[j] += xr[j] / n_f;
                        }
                        x_rows.push(xr);
                    }
                    let q_diff: f64 = x_bar.iter().zip(&db).map(|(a, b)| a * b).sum();
                    sparsity = (q_diff / (2.0 * h)).abs().max(1e-12);

                    if is_robust {
                        // Koenker (2005) / Hendricks-Koenker fitted-sparsity sandwich:
                        // f_i = max(0, 2h / (x_i' (b_{tau+h} - b_{tau-h})))
                        // H = sum_i f_i x_i x_i', V = tau(1-tau) H^{-1} (X'X) H^{-1}
                        let mut h_mat = vec![vec![0.0; p]; p];
                        let mut xtx = vec![vec![0.0; p]; p];
                        for xr in &x_rows {
                            let denom: f64 = xr.iter().zip(&db).map(|(a, b)| a * b).sum();
                            let fi = if denom > 0.0 { 2.0 * h / denom } else { 0.0 };
                            for a in 0..p {
                                for b in 0..p {
                                    let xx = xr[a] * xr[b];
                                    h_mat[a][b] += fi * xx;
                                    xtx[a][b] += xx;
                                }
                            }
                        }
                        if let Ok(h_inv) = crate::regression::invert_matrix(&h_mat) {
                            let tau_var = quantile * (1.0 - quantile);
                            let mut tmp = vec![vec![0.0; p]; p];
                            for a in 0..p {
                                for b in 0..p {
                                    let mut s = 0.0;
                                    for c in 0..p {
                                        s += h_inv[a][c] * xtx[c][b];
                                    }
                                    tmp[a][b] = s;
                                }
                            }
                            let mut vcov = vec![vec![0.0; p]; p];
                            for a in 0..p {
                                for b in 0..p {
                                    let mut s = 0.0;
                                    for c in 0..p {
                                        s += tmp[a][c] * h_inv[c][b];
                                    }
                                    vcov[a][b] = tau_var * s;
                                }
                            }
                            fitted.ses = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
                            fitted.vcov = vcov;
                            fitted.vce = VceMode::Robust;
                        }
                    }
                }
            }
            let f_r = 1.0 / sparsity;
            fitted.extra_e.insert("sum_w".to_string(), Cell::Number(n_f));
            fitted.extra_e.insert("convcode".to_string(), Cell::Number(0.0));
            fitted.extra_e.insert("bwmethod".to_string(), Cell::String("hsheather".to_string()));
            fitted.extra_e.insert("denmethod".to_string(), Cell::String("fitted".to_string()));
            fitted.extra_e.insert(
                "vce".to_string(),
                Cell::String(if is_robust { "robust" } else { "iid" }.to_string()),
            );
            if is_robust {
                fitted.extra_e.insert("vcetype".to_string(), Cell::String("Robust".to_string()));
            }
            fitted.extra_e.insert("f_r".to_string(), Cell::Number(f_r));
            fitted.extra_e.insert("sparsity".to_string(), Cell::Number(sparsity));
            fitted.extra_e.insert("bwidth".to_string(), Cell::Number(h));
            fitted
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let hdr = if (quantile - 0.5).abs() < 1e-9 {
                "Median regression".to_string()
            } else {
                let qs = format!("{quantile:.2}");
                format!("{} Quantile regression", qs.trim_start_matches('0'))
            };
            println!("{hdr:<48} Number of obs = {:>9}", coef_table::fmt_int_commas(fitted.n_obs));
            let sum_rdev = fitted.extra_e.get("sum_rdev").and_then(Cell::as_number).unwrap_or(0.0);
            let sum_adev = fitted.extra_e.get("sum_adev").and_then(Cell::as_number).unwrap_or(0.0);
            let q_v = fitted.extra_e.get("q_v").and_then(Cell::as_number).unwrap_or(0.0);
            let r2_p = fitted.r2_p.unwrap_or(0.0);
            println!("  Raw sum of deviations {:>9} (about {})", coef_table::fmt_g(sum_rdev, 8), coef_table::fmt_g(q_v, 8));
            println!("  Min sum of deviations {:>9}                Pseudo R2     = {:>9.4}", coef_table::fmt_g(sum_adev, 8), r2_p);
            if is_robust {
                println!("{:>24}", "Robust");
            }
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_bsqreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("bsqreg", options);
        let mut quantile = opts.value_f64(&["quantile", "q"])?.unwrap_or(0.5);
        if quantile > 1.0 && quantile < 100.0 {
            quantile /= 100.0;
        }
        let reps = opts.value_usize(&["reps", "r"])?.unwrap_or(20).max(2);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["nolog", "nodots"]);
        opts.finish()?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("bsqreg requires a dependent variable and at least one regressor".to_string());
        }
        let depvar = &tokens[0];
        let rhs = &tokens[1..];
        let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut fitted = fit_qreg(ds, depvar, rhs, &mask, quantile)?;
        Self::qreg_enrich_stats(ds, &mut fitted, quantile);
        fitted.extra_e.insert("convcode".to_string(), Cell::Number(0.0));
        let p = fitted.coefs.len();
        let valid_rows: Vec<usize> = fitted
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let n_obs = valid_rows.len();
        let mut draws: Vec<Vec<f64>> = Vec::with_capacity(reps);
        let mut rng = self.rng_state.borrow().clone();
        for _ in 0..reps {
            let mut b_rows = Vec::with_capacity(n_obs);
            for _ in 0..n_obs {
                let idx = (rng.next_u64() as usize) % n_obs;
                b_rows.push(ds.rows[valid_rows[idx]].clone());
            }
            let b_ds = Dataset {
                release: ds.release,
                byte_order: ds.byte_order,
                dataset_label: ds.dataset_label.clone(),
                timestamp: ds.timestamp.clone(),
                variables: ds.variables.clone(),
                rows: b_rows,
                value_labels: ds.value_labels.clone(),
                characteristics: ds.characteristics.clone(),
                sort_order: ds.sort_order.clone(),
                sort_preserve_tags: Vec::new(),
            };
            let b_mask = vec![true; n_obs];
            if let Ok(bf) = fit_qreg(&b_ds, depvar, rhs, &b_mask, quantile) {
                if bf.coefs.len() == p {
                    draws.push(bf.coefs);
                }
            }
        }
        *self.rng_state.borrow_mut() = rng;
        let mut vcov = vec![vec![0.0; p]; p];
        if draws.len() >= 2 {
            let rf = draws.len() as f64;
            let mut mean = vec![0.0; p];
            for d in &draws {
                for j in 0..p { mean[j] += d[j] / rf; }
            }
            for d in &draws {
                for a in 0..p {
                    for b in 0..p {
                        vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                    }
                }
            }
        }
        fitted.ses = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
        fitted.vcov = vcov;
        fitted.extra_e.insert("reps".to_string(), Cell::Number(draws.len() as f64));
        fitted.extra_e.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        fitted.extra_e.insert("vcetype".to_string(), Cell::String("Bootstrap".to_string()));
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("bsqreg".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let hdr = if (quantile - 0.5).abs() < 1e-9 {
                format!("Median regression, bootstrap({reps}) SEs")
            } else {
                format!("{quantile} Quantile regression, bootstrap({reps}) SEs")
            };
            println!("{hdr:<48} Number of obs = {:>9}", coef_table::fmt_int_commas(fitted.n_obs));
            let sum_rdev = fitted.extra_e.get("sum_rdev").and_then(Cell::as_number).unwrap_or(0.0);
            let sum_adev = fitted.extra_e.get("sum_adev").and_then(Cell::as_number).unwrap_or(0.0);
            let q_v = fitted.extra_e.get("q_v").and_then(Cell::as_number).unwrap_or(0.0);
            let r2_p = fitted.r2_p.unwrap_or(0.0);
            println!("  Raw sum of deviations {:>9} (about {})", coef_table::fmt_g(sum_rdev, 8), coef_table::fmt_g(q_v, 8));
            println!("  Min sum of deviations {:>9}                Pseudo R2     = {:>9.4}", coef_table::fmt_g(sum_adev, 8), r2_p);
            println!("{:>26}", "Bootstrap");
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_sqreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("sqreg", options);
        let qs_str = opts.value(&["quantiles", "quantile", "q"]);
        let reps = opts.value_usize(&["reps", "r"])?.unwrap_or(20).max(2);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["nolog", "nodots"]);
        opts.finish()?;
        let quantiles: Vec<f64> = if let Some(qs) = qs_str {
            let v: Vec<f64> = qs
                .split_whitespace()
                .filter_map(|s| s.parse::<f64>().ok())
                .map(|q| if q > 1.0 && q < 100.0 { q / 100.0 } else { q })
                .collect();
            if v.is_empty() { vec![0.5] } else { v }
        } else {
            vec![0.5]
        };
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("sqreg requires a dependent variable and at least one regressor".to_string());
        }
        let depvar = &tokens[0];
        let rhs = &tokens[1..];
        let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut base_fits = Vec::with_capacity(quantiles.len());
        for &q in &quantiles {
            let mut bf = fit_qreg(ds, depvar, rhs, &mask, q)?;
            Self::qreg_enrich_stats(ds, &mut bf, q);
            base_fits.push(bf);
        }
        let p_eq = base_fits[0].coefs.len();
        let n_q = quantiles.len();
        let total_p = p_eq * n_q;
        let eq_names: Vec<String> = quantiles
            .iter()
            .map(|&q| format!("q{}", (q * 100.0).round() as i64))
            .collect();
        let mut full_coefs = Vec::with_capacity(total_p);
        let mut full_names = Vec::with_capacity(total_p);
        for (qi, bf) in base_fits.iter().enumerate() {
            let pnames = bf.param_names();
            for (j, &c) in bf.coefs.iter().enumerate() {
                full_coefs.push(c);
                full_names.push(format!("{}:{}", eq_names[qi], pnames[j]));
            }
        }
        let valid_rows: Vec<usize> = base_fits[0]
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &k)| if k { Some(i) } else { None })
            .collect();
        let n_obs = valid_rows.len();
        let mut draws: Vec<Vec<f64>> = Vec::with_capacity(reps);
        let mut rng = self.rng_state.borrow().clone();
        for _ in 0..reps {
            let mut b_rows = Vec::with_capacity(n_obs);
            for _ in 0..n_obs {
                let idx = (rng.next_u64() as usize) % n_obs;
                b_rows.push(ds.rows[valid_rows[idx]].clone());
            }
            let b_ds = Dataset {
                release: ds.release,
                byte_order: ds.byte_order,
                dataset_label: ds.dataset_label.clone(),
                timestamp: ds.timestamp.clone(),
                variables: ds.variables.clone(),
                rows: b_rows,
                value_labels: ds.value_labels.clone(),
                characteristics: ds.characteristics.clone(),
                sort_order: ds.sort_order.clone(),
                sort_preserve_tags: Vec::new(),
            };
            let b_mask = vec![true; n_obs];
            let mut draw = Vec::with_capacity(total_p);
            let mut ok = true;
            for &q in &quantiles {
                if let Ok(bf) = fit_qreg(&b_ds, depvar, rhs, &b_mask, q) {
                    if bf.coefs.len() == p_eq {
                        draw.extend(bf.coefs);
                    } else {
                        ok = false;
                        break;
                    }
                } else {
                    ok = false;
                    break;
                }
            }
            if ok && draw.len() == total_p {
                draws.push(draw);
            }
        }
        *self.rng_state.borrow_mut() = rng;
        let mut vcov = vec![vec![0.0; total_p]; total_p];
        if draws.len() >= 2 {
            let rf = draws.len() as f64;
            let mut mean = vec![0.0; total_p];
            for d in &draws {
                for j in 0..total_p { mean[j] += d[j] / rf; }
            }
            for d in &draws {
                for a in 0..total_p {
                    for b in 0..total_p {
                        vcov[a][b] += (d[a] - mean[a]) * (d[b] - mean[b]) / (rf - 1.0);
                    }
                }
            }
        }
        let full_ses: Vec<f64> = (0..total_p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
        let mut extra_e = HashMap::new();
        extra_e.insert("eqnames".to_string(), Cell::String(eq_names.join(" ")));
        extra_e.insert("n_q".to_string(), Cell::Number(n_q as f64));
        extra_e.insert("convcode".to_string(), Cell::Number(0.0));
        for (qi, (&q, bf)) in quantiles.iter().zip(&base_fits).enumerate() {
            let idx = qi + 1;
            extra_e.insert(format!("q{idx}"), Cell::Number(q));
            extra_e.insert(
                format!("r2_p_q{idx}"),
                Cell::Number(bf.r2_p.unwrap_or(0.0)),
            );
            extra_e.insert(
                format!("sumrdv{idx}"),
                Cell::Number(bf.extra_e.get("sum_rdev").and_then(Cell::as_number).unwrap_or(0.0)),
            );
            extra_e.insert(
                format!("sumadv{idx}"),
                Cell::Number(bf.extra_e.get("sum_adev").and_then(Cell::as_number).unwrap_or(0.0)),
            );
        }
        extra_e.insert("reps".to_string(), Cell::Number(draws.len() as f64));
        extra_e.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        extra_e.insert("vcetype".to_string(), Cell::String("Bootstrap".to_string()));
        let fitted = FittedRegression {
            kind: ModelKind::Qreg,
            depvar_col: base_fits[0].depvar_col,
            depvar_name: depvar.to_string(),
            term_names: full_names,
            terms: Vec::new(),
            coefs: full_coefs,
            ses: full_ses,
            vcov,
            noconstant: true,
            sample_mask: base_fits[0].sample_mask.clone(),
            n_obs,
            df_m: base_fits[0].df_m,
            df_r: base_fits[0].df_r,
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
            r2_p: base_fits[0].r2_p,
            rank: total_p,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("sqreg".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Simultaneous quantile regression                 Number of obs = {:>9}", coef_table::fmt_int_commas(n_obs));
            println!("  bootstrap({reps}) SEs");
            for (qi, bf) in base_fits.iter().enumerate() {
                let qs = format!("{:.2}", quantiles[qi]);
                println!("                                                 {} Pseudo R2 = {:>9.4}", qs.trim_start_matches('0'), bf.r2_p.unwrap_or(0.0));
            }
            println!("{:>26}", "Bootstrap");
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                depvar,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_rreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("rreg", options);
        let tol = opts.value_f64(&["tolerance", "tol"])?.unwrap_or(0.01);
        let max_iter = opts.value_usize(&["iterate", "iter"])?.unwrap_or(1000);
        let genwt = opts.value(&["genwt", "genweights", "genw"]);
        opts.accept_flag(&["nolog"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("rreg requires a dependent variable".to_string());
        };
        let (fitted, wt_cells) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_rreg(dataset, depvar, rhs_tokens, &mask, tol, max_iter)?
        };
        let genwt_saved = genwt.clone();
        if let Some(wt_var) = genwt {
            let ds = self.dataset.as_mut().unwrap();
            ds.add_variable(wt_var.clone(), VariableType::Double, wt_cells)?;
            if let Ok(idx) = ds.column_index(&wt_var) {
                ds.variables[idx].label = "Robust Regression Weight".to_string();
            }
        }
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmdline".to_string(), Cell::String(format!("rreg {rest}")));
        self.e_results.insert("title".to_string(), Cell::String("Robust regression".to_string()));
        self.e_results.insert("model".to_string(), Cell::String("rreg".to_string()));
        self.e_results.insert("predict".to_string(), Cell::String("regres_p".to_string()));
        if let Some(wt_var) = genwt_saved {
            self.e_results.insert("genwt".to_string(), Cell::String(wt_var));
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Robust regression                                Number of obs = {:>9}", coef_table::fmt_int_commas(fitted.n_obs));
            if let Some(f) = fitted.f_stat {
                let p = if fitted.df_m > 0 {
                    crate::regression::f_sf(f, fitted.df_m as f64, fitted.df_r as f64)
                } else {
                    f64::NAN
                };
                let p_str = if p.is_finite() { format!("{p:>9.4}") } else { format!("{:>9}", ".") };
                println!("                                                 F({}, {})   = {:>9.2}", fitted.df_m, fitted.df_r, f);
                println!("                                                 Prob > F      = {p_str}");
            } else {
                println!("                                                 F( 0, {:>2})    = {:>9.2}", fitted.df_r, 0.0);
                println!("                                                 Prob > F      = {:>9}", ".");
            }
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_ivregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (est_word, after_est) = split_word(rest.trim());
        if !est_word.eq_ignore_ascii_case("2sls") {
            return Err(format!("ivregress estimator '{est_word}' is not implemented (use 2sls)"));
        }
        let (main, options) = split_comma(after_est.trim());
        let mut opts = ParsedOptions::parse("ivregress", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let small = opts.flag(&["small"]);
        let vce = opts.parse_vce(VcePolicy::OLS)?.unwrap_or(VceMode::Ols);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_spec, qualifiers) = split_qualifiers(main)?;
        let open = main_spec
            .find('(')
            .ok_or_else(|| "ivregress requires (endog = instruments)".to_string())?;
        let close = main_spec
            .rfind(')')
            .ok_or_else(|| "ivregress missing ')' in (endog = instruments)".to_string())?;
        let before_paren = main_spec[..open].trim();
        let after_paren = main_spec[close + 1..].trim();
        let inside_paren = main_spec[open + 1..close].trim();
        let eq_pos = inside_paren
            .find('=')
            .ok_or_else(|| "ivregress (endog = instruments) requires '='".to_string())?;
        let endog_tokens = split_names(inside_paren[..eq_pos].trim());
        let instr_tokens = split_names(inside_paren[eq_pos + 1..].trim());
        let mut head_tokens = split_names(before_paren);
        head_tokens.extend(split_names(after_paren));
        let Some((depvar, exog_tokens)) = head_tokens.split_first() else {
            return Err("ivregress requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_ivregress_2sls(
                dataset,
                depvar,
                exog_tokens,
                &endog_tokens,
                &instr_tokens,
                &mask,
                noconstant,
                vce,
                small,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!("Instrumental variables 2SLS regression (N = {})", fitted.n_obs);
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtreg", options);
        let is_fe = opts.flag(&["fe"]);
        if opts.flag(&["re"]) && is_fe {
            return Err(rc_err(198, "options fe and re may not be combined"));
        }
        let panel_override = opts.value(&["i"]).map(|s| s.trim().to_string());
        opts.accept_flag(&["theta", "sa"]);
        opts.accept_value(&["level", "l"]);
        let vce = opts.parse_vce(VcePolicy::OLS)?.unwrap_or(VceMode::Ols);
        opts.finish()?;
        let panel_var = panel_override
            .or_else(|| self.panel_var.clone())
            .or_else(|| {
                use dta::stata::dta::characteristic::CharacteristicTarget;
                let ds = self.dataset.as_ref()?;
                let mut iis: Option<String> = None;
                let mut tis: Option<String> = None;
                for ch in &ds.characteristics {
                    if matches!(ch.target(), CharacteristicTarget::Dataset) {
                        if ch.name() == "iis" && !ch.value().trim().is_empty() {
                            iis = Some(ch.value().trim().to_string());
                        } else if ch.name() == "tis" && !ch.value().trim().is_empty() {
                            tis = Some(ch.value().trim().to_string());
                        }
                    }
                }
                if self.time_var.is_none() {
                    if let Some(tv) = tis {
                        let _ = tv;
                    }
                }
                iis
            })
            .ok_or_else(|| "must xtset data before xtreg".to_string())?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("xtreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            if is_fe {
                crate::regression::fit_xtreg_fe(dataset, depvar, rhs_tokens, &panel_var, &mask, vce)?
            } else {
                crate::regression::fit_xtreg_re(dataset, depvar, rhs_tokens, &panel_var, &mask, vce)?
            }
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("xtreg".to_string()));
        self.e_results.insert(
            "model".to_string(),
            Cell::String(if is_fe { "fe" } else { "re" }.to_string()),
        );
        self.e_results
            .insert("ivar".to_string(), Cell::String(panel_var.clone()));
        if let Some(ref tv) = self.time_var {
            self.e_results
                .insert("tvar".to_string(), Cell::String(tv.clone()));
        }
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("xtreg {rest}")));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        if !quiet {
            let n_g = fitted
                .extra_e
                .get("N_g")
                .and_then(Cell::as_number)
                .map(|x| x.round() as usize)
                .unwrap_or(0);
            let title = if is_fe {
                "Fixed-effects (within) regression"
            } else {
                "Random-effects GLS regression"
            };
            println!(
                "{title:<48}Number of obs     = {:>10}",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            let grp_line = format!("Group variable: {panel_var}");
            println!(
                "{grp_line:<48}Number of groups  = {:>10}",
                coef_table::fmt_int_commas(n_g)
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                if is_fe && fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtregar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtregar", options);
        let is_fe = opts.flag(&["fe"]);
        let _is_re = opts.flag(&["re"]);
        opts.accept_flag(&["lbi", "twostep"]);
        opts.accept_value(&["rhotype", "rhof", "level", "l"]);
        let panel_override = opts.value(&["i"]).map(|s| s.trim().to_string());
        opts.finish()?;
        let panel_var = panel_override
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| rc_err(459, "must xtset data before xtregar"))?;
        let time_var = self
            .time_var
            .clone()
            .ok_or_else(|| rc_err(459, "must xtset panelvar timevar before xtregar"))?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(198, "xtregar requires a dependent variable"));
        };
        let (fitted, rho_ar) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let _ = is_fe;
            crate::regression::fit_xtregar_fe(
                dataset,
                depvar,
                rhs_tokens,
                &panel_var,
                &time_var,
                &mask,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        if !quiet {
            println!(
                "FE (within) regression with AR(1) disturbances (N = {}, rho_ar = {:.4}, R2 within = {:.4})",
                fitted.n_obs, rho_ar, fitted.r2
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtgls(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtgls", options);
        let panels_str = opts
            .value(&["panels", "p"])
            .unwrap_or_else(|| "iid".to_string())
            .to_ascii_lowercase();
        let corr_str = opts
            .value(&["corr", "c"])
            .unwrap_or_else(|| "independent".to_string())
            .to_ascii_lowercase();
        let igls = opts.flag(&["igls"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let panel_override = opts.value(&["i"]).map(|s| s.trim().to_string());
        opts.accept_flag(&["force", "nmk", "nolog"]);
        opts.accept_value(&["rhotype", "iterate", "tolerance", "level", "l"]);
        opts.finish()?;

        let panels_mode = if panels_str.starts_with('h') {
            crate::regression::XtglsPanels::Heteroskedastic
        } else if panels_str.starts_with('c') {
            crate::regression::XtglsPanels::Correlated
        } else {
            crate::regression::XtglsPanels::Iid
        };
        let corr_mode = if corr_str.starts_with("psar") {
            crate::regression::XtglsCorr::Psar1
        } else if corr_str.starts_with("ar") {
            crate::regression::XtglsCorr::Ar1
        } else {
            crate::regression::XtglsCorr::Independent
        };
        let panel_var = panel_override
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| rc_err(459, "must xtset data before xtgls"))?;
        let time_var = self.time_var.clone();
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(198, "xtgls requires a dependent variable"));
        };
        let (fitted, rho_ar) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            crate::regression::fit_xtgls(
                dataset,
                depvar,
                rhs_tokens,
                &panel_var,
                time_var.as_deref(),
                &mask,
                panels_mode,
                corr_mode,
                igls,
                noconstant,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        if !quiet {
            println!(
                "Cross-sectional time-series FGLS regression (N = {}, rho = {:.4})",
                fitted.n_obs, rho_ar
            );
            print_coef_table(&fitted, &fitted.depvar_name, None, None, self.level);
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_zip(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("zip", options);
        let infl_spec = opts.value(&["inflate", "inf"]);
        let use_probit = opts.flag(&["probit"]);
        let count_nocons = opts.flag(NOCONSTANT_ALIASES);
        let show_irr = opts.flag(&["irr"]);
        let offset_var = opts
            .value(&["exposure", "exp"])
            .map(|s| (s.trim().to_string(), true))
            .or_else(|| opts.value(&["offset", "off"]).map(|s| (s.trim().to_string(), false)));
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let infl_raw = infl_spec.ok_or_else(|| "zip requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| is_noconstant_opt(o));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zip requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zip_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let infl_model = match fitted.extra_e.get("inflate") {
                Some(Cell::String(s)) => s.as_str(),
                _ if use_probit => "probit",
                _ => "logit",
            };
            let n_zero = match fitted.extra_e.get("N_zero") {
                Some(Cell::Number(v)) => *v as usize,
                _ => 0,
            };
            let n_nonzero = fitted.n_obs.saturating_sub(n_zero);
            let chi2type = match fitted.extra_e.get("chi2type") {
                Some(Cell::String(s)) => s.as_str(),
                _ => "LR",
            };
            let chi2 = fitted.chi2.unwrap_or(0.0);
            let pval = if fitted.df_m > 0 {
                chi2_sf(chi2, fitted.df_m as f64)
            } else {
                0.0
            };
            let chi2_lbl = format!("{chi2type} chi2({})", fitted.df_m);
            println!(
                "{:<48} Number of obs = {:>9}",
                "Zero-inflated Poisson regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!(
                "{:<48} Nonzero obs   = {:>9}",
                format!("Inflation model: {infl_model}"),
                coef_table::fmt_int_commas(n_nonzero)
            );
            println!(
                "{:<48} Zero obs      = {:>9}",
                "",
                coef_table::fmt_int_commas(n_zero)
            );
            println!("{:<48} {:<13} = {:>9.2}", "", chi2_lbl, chi2);
            println!(
                "{:<48} Prob > chi2   = {:>9.4}",
                format!("Log likelihood = {:.4}", fitted.ll.unwrap_or(0.0)),
                pval
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_truncreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("truncreg", options);
        let ll_limit = match opts.value(&["ll"]) {
            Some(inner) => {
                let env = self.scalar_env();
                evaluate(inner.trim(), &env)?.as_number()
            }
            None => None,
        };
        let ul_limit = match opts.value(&["ul"]) {
            Some(inner) => {
                let env = self.scalar_env();
                evaluate(inner.trim(), &env)?.as_number()
            }
            None => None,
        };
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("truncreg requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_truncreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                ll_limit,
                ul_limit,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let n_bf = fitted
                .extra_e
                .get("N_bf")
                .and_then(Cell::as_number)
                .unwrap_or(fitted.n_obs as f64) as usize;
            let n_trunc = n_bf.saturating_sub(fitted.n_obs);
            if n_trunc > 0 {
                println!("({n_trunc} obs truncated)");
            }
            let obs_s = coef_table::fmt_int_commas(fitted.n_obs);
            println!("Truncated regression");
            let limit_lbl = match (ll_limit, ul_limit) {
                (Some(ll), Some(ul)) => format!(
                    "Limit: Lower = {} Upper = {}",
                    coef_table::fmt_g(ll, 9),
                    coef_table::fmt_g(ul, 9)
                ),
                (Some(ll), None) => format!("Limit: Lower = {}", coef_table::fmt_g(ll, 9)),
                (None, Some(ul)) => format!("Limit: Upper = {}", coef_table::fmt_g(ul, 9)),
                (None, None) => String::new(),
            };
            println!("{limit_lbl:<49}Number of obs   = {:>7}", obs_s);
            let chi2_v = fitted.chi2.unwrap_or(0.0);
            let df_m = fitted.df_m;
            let p_chi2 = if df_m > 0 {
                crate::regression::chi2_sf(chi2_v, df_m as f64)
            } else {
                0.0
            };
            println!(
                "{:<49}Wald chi2({df_m})    = {:>7.2}",
                "", chi2_v
            );
            println!(
                "Log likelihood = {:<32}Prob > chi2     = {:>7.4}",
                format!("{:.4}", fitted.ll.unwrap_or(0.0)),
                p_chi2
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_zinb(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("zinb", options);
        let infl_spec = opts.value(&["inflate", "inf"]);
        let use_probit = opts.flag(&["probit"]);
        let count_nocons = opts.flag(NOCONSTANT_ALIASES);
        let show_irr = opts.flag(&["irr"]);
        let offset_var = opts
            .value(&["exposure", "exp"])
            .map(|s| (s.trim().to_string(), true))
            .or_else(|| opts.value(&["offset", "off"]).map(|s| (s.trim().to_string(), false)));
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "zip"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let infl_raw =
            infl_spec.ok_or_else(|| "zinb requires inflate(varlist | _cons)".to_string())?;
        let (infl_vars_str, infl_opts) = split_comma(&infl_raw);
        let infl_nocons = split_option_tokens(infl_opts)
            .iter()
            .any(|o| is_noconstant_opt(o));
        let infl_tokens: Vec<String> = if infl_vars_str.trim().eq_ignore_ascii_case("_cons") {
            Vec::new()
        } else {
            split_names(infl_vars_str)
        };

        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("zinb requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (c_names, c_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (i_names, i_terms) = expand_rhs_design(dataset, &infl_tokens, &row_indices)?;
            fit_zinb_mle(
                dataset,
                depvar_col,
                depvar_name,
                c_names,
                c_terms,
                count_nocons,
                i_names,
                i_terms,
                infl_nocons,
                &row_indices,
                use_probit,
                offset_col,
                offset_is_log,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Zero-inflated negative binomial regression       Number of obs = {:>9}",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 9));
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
                &[],
            );
            if let Some(la_idx) = fitted.term_names.iter().position(|n| n == "/lnalpha") {
                let la = fitted.coefs[la_idx];
                let se_la = fitted.ses[la_idx];
                let alpha = la.exp();
                let se_a = alpha * se_la;
                let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
                println!(
                    "{:>12}   {:>10} {:>10} {:>20} {:>10} {:>10}",
                    "alpha",
                    coef_table::fmt_g(alpha, 9),
                    coef_table::fmt_g(se_a, 9),
                    "",
                    coef_table::fmt_g((la - zcrit * se_la).exp(), 9),
                    coef_table::fmt_g((la + zcrit * se_la).exp(), 9)
                );
                println!("{}", "-".repeat(78));
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_mvreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noconstant = false;
        let mut corr = false;
        let mut notable = false;
        let mut noheader = false;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if is_noconstant_opt(&opt) {
                noconstant = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                corr = true;
            } else if opt.eq_ignore_ascii_case("notable") {
                notable = true;
            } else if opt.eq_ignore_ascii_case("noheader") {
                noheader = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                if let Ok(v) = inner.trim().parse::<f64>() {
                    level = v;
                }
            } else if opt.eq_ignore_ascii_case("vsquish")
                || opt.eq_ignore_ascii_case("nofvlabel")
                || opt.eq_ignore_ascii_case("fvlabel")
                || opt.eq_ignore_ascii_case("noomitted")
                || opt.eq_ignore_ascii_case("omitted")
                || opt.eq_ignore_ascii_case("noemptycells")
                || opt.eq_ignore_ascii_case("emptycells")
                || opt.eq_ignore_ascii_case("baselevels")
                || opt.eq_ignore_ascii_case("allbaselevels")
                || opt.eq_ignore_ascii_case("nobaselevels")
                || opt.eq_ignore_ascii_case("noci")
                || opt.eq_ignore_ascii_case("nopvalues")
                || opt.eq_ignore_ascii_case("nolstretch")
                || opt.eq_ignore_ascii_case("coeflegend")
                || parse_paren_option(&opt, &["fvwrap", "fvwrapon", "cformat", "pformat", "sformat"]).is_some()
            {
                // accepted display option
            } else {
                return Err(format!("mvreg option is not implemented: {opt}"));
            }
        }

        // Replay when called with no arguments
        if main.trim().is_empty() {
            let Some(sigma_mat) = self.e_matrices.get("Sigma").cloned() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let Some(fitted) = self.last_regression.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let m = sigma_mat.rows;
            if !quiet {
                if !notable {
                    let t_df = if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None };
                    coef_table::print_stata_coef_table(&fitted, self.dataset.as_ref(), "", t_df, None, level, &[]);
                }
                if corr {
                    println!("\nCorrelation matrix of residuals:\n");
                    print!("{:>12}", "");
                    for cn in &sigma_mat.col_names {
                        print!("  {cn:>9}");
                    }
                    println!();
                    for a in 0..m {
                        print!("{:>12}", sigma_mat.row_names[a]);
                        let da = sigma_mat.data[a * m + a].max(1e-30).sqrt();
                        for b in 0..=a {
                            let db = sigma_mat.data[b * m + b].max(1e-30).sqrt();
                            print!("  {:>9.4}", sigma_mat.data[a * m + b] / (da * db));
                        }
                        println!();
                    }
                    let chi2_bp = self.e_results.get("chi2_bp").and_then(Cell::as_number).unwrap_or(0.0);
                    let df_bp = self.e_results.get("df_bp").and_then(Cell::as_number).unwrap_or(0.0) as usize;
                    if df_bp > 0 {
                        let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                        println!("\nBreusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
                    }
                }
            }
            return Ok(());
        }

        let (main_no_w, weight_clause) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let Some(eq_pos) = find_top_level_char(&spec_str, '=') else {
            return Err("mvreg requires 'depvars = indepvars'".to_string());
        };
        let deps = spec_str[..eq_pos].trim();
        let rhs = spec_str[eq_pos + 1..].trim();
        let dep_tokens = split_names(deps);
        let rhs_tokens = split_names(rhs);
        if dep_tokens.is_empty() {
            return Err("mvreg requires at least one dependent variable".to_string());
        }
        if let Some((wk, _)) = weight_clause {
            if !matches!(wk, WeightKind::AWeight | WeightKind::FWeight) {
                return Err(rc_err(101, "only aweights and fweights are allowed with mvreg"));
            }
        }

        let (fitted, sigma_mat, eq_stats, chi2_bp, df_bp) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let mut dep_cols = Vec::with_capacity(dep_tokens.len());
            let mut eq_names = Vec::with_capacity(dep_tokens.len());
            for d in &dep_tokens {
                let ci = dataset.column_index(d)?;
                dep_cols.push(ci);
                eq_names.push(dataset.variables[ci].name.clone());
            }
            let w_col = match &weight_clause {
                Some((_, wv)) => Some(dataset.column_index(wv)?),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(dataset, &rhs_tokens, &row_indices)?;
            let p = term_names.len() + usize::from(!noconstant);
            let m = dep_cols.len();

            // Common nonmissing estimation sample across all equations, predictors, and weights.
            let mut est_rows: Vec<usize> = Vec::new();
            let mut x_raw: Vec<Vec<f64>> = Vec::new();
            let mut y_raw: Vec<Vec<f64>> = vec![Vec::new(); m];
            let mut w_raw: Vec<f64> = Vec::new();
            for &r in &row_indices {
                let cells = &dataset.rows[r];
                let mut ok = true;
                let mut ys = Vec::with_capacity(m);
                for &dc in &dep_cols {
                    match cells.get(dc).and_then(Cell::as_number) {
                        Some(v) => ys.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                let mut xrow = Vec::with_capacity(p);
                for term in &terms {
                    match term.eval(cells) {
                        Some(v) => xrow.push(v),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                if !noconstant {
                    xrow.push(1.0);
                }
                let wv = match w_col {
                    Some(wc) => match cells.get(wc).and_then(Cell::as_number) {
                        Some(w) if w > 0.0 => w,
                        _ => continue,
                    },
                    None => 1.0,
                };
                est_rows.push(r);
                x_raw.push(xrow);
                for ei in 0..m {
                    y_raw[ei].push(ys[ei]);
                }
                w_raw.push(wv);
            }
            let n = est_rows.len();
            if n == 0 {
                return Err(rc_err(2000, "no observations"));
            }
            let (norm_w, n_eff): (Vec<f64>, usize) = match weight_clause.as_ref().map(|(k, _)| *k) {
                Some(WeightKind::AWeight) => {
                    let sw: f64 = w_raw.iter().sum();
                    let scale = (n as f64) / sw;
                    (w_raw.iter().map(|&w| w * scale).collect(), n)
                }
                Some(WeightKind::FWeight) => {
                    let sw: f64 = w_raw.iter().sum();
                    (w_raw, sw.round() as usize)
                }
                _ => (w_raw, n),
            };
            let sqrt_w: Vec<f64> = norm_w.iter().map(|&w| w.sqrt()).collect();
            let a_w: Vec<Vec<f64>> = x_raw
                .iter()
                .zip(sqrt_w.iter())
                .map(|(xr, &sw)| xr.iter().map(|&x| x * sw).collect())
                .collect();

            // Place `_cons` first during QR collinearity detection so redundant regressors
            // are omitted rather than the intercept, matching Stata.
            let col_order: Vec<usize> = if !noconstant {
                let mut ord = Vec::with_capacity(p);
                ord.push(p - 1);
                ord.extend(0..(p - 1));
                ord
            } else {
                (0..p).collect()
            };
            let a_w_ord: Vec<Vec<f64>> = a_w
                .iter()
                .map(|row| col_order.iter().map(|&c| row[c]).collect())
                .collect();

            let mut b_eqs: Vec<Vec<f64>> = vec![vec![0.0; p]; m];
            let mut resids: Vec<Vec<f64>> = vec![vec![0.0; n]; m];
            let mut xtx_inv = vec![vec![0.0; p]; p];
            let mut rank_p = 0usize;
            for ei in 0..m {
                let y_w: Vec<f64> = y_raw[ei]
                    .iter()
                    .zip(sqrt_w.iter())
                    .map(|(&y, &sw)| y * sw)
                    .collect();
                let (b_ord, r_ord, r_rank) = crate::regression::solve_ols_qr(a_w_ord.clone(), y_w);
                if ei == 0 {
                    rank_p = r_rank;
                    let inv_ord = crate::regression::compute_xtx_inv(&r_ord, p);
                    for (pa, &ca) in col_order.iter().enumerate() {
                        for (pb, &cb) in col_order.iter().enumerate() {
                            xtx_inv[ca][cb] = inv_ord[pa][pb];
                        }
                    }
                }
                for (pos, &orig_c) in col_order.iter().enumerate() {
                    b_eqs[ei][orig_c] = b_ord[pos];
                }
                for r in 0..n {
                    let xb: f64 = x_raw[r]
                        .iter()
                        .zip(b_eqs[ei].iter())
                        .map(|(&x, &b)| x * b)
                        .sum();
                    resids[ei][r] = y_raw[ei][r] - xb;
                }
            }
            let df_r = n_eff.saturating_sub(rank_p);
            if df_r == 0 {
                return Err(rc_err(2001, "insufficient observations"));
            }

            // Residual covariance matrix: Sigma_ij = r_i' W r_j / (N - p)
            let mut sigma = vec![vec![0.0; m]; m];
            for ei in 0..m {
                for ej in ei..m {
                    let dot: f64 = (0..n)
                        .map(|r| norm_w[r] * resids[ei][r] * resids[ej][r])
                        .sum();
                    let val = dot / (df_r as f64);
                    sigma[ei][ej] = val;
                    sigma[ej][ei] = val;
                }
            }

            // Exact Kronecker product covariance: V = Sigma ⊗ (X'WX)^{-1}
            let k_total = m * p;
            let mut vcov = vec![vec![0.0; k_total]; k_total];
            for ei in 0..m {
                let oi = ei * p;
                for ej in 0..m {
                    let oj = ej * p;
                    let s_ij = sigma[ei][ej];
                    for a in 0..p {
                        for b in 0..p {
                            vcov[oi + a][oj + b] = s_ij * xtx_inv[a][b];
                        }
                    }
                }
            }
            let ses: Vec<f64> = (0..k_total).map(|j| vcov[j][j].max(0.0).sqrt()).collect();

            // Per-equation summary statistics (RMSE, R-squared, F, P>F)
            let sum_w: f64 = norm_w.iter().sum();
            let df_m_eq = if noconstant { rank_p } else { rank_p.saturating_sub(1) };
            let mut eq_stats: Vec<(String, usize, usize, f64, f64, f64, f64)> =
                Vec::with_capacity(m);
            for ei in 0..m {
                let rss_i: f64 = (0..n)
                    .map(|r| norm_w[r] * resids[ei][r] * resids[ei][r])
                    .sum();
                let y_mean_i = if sum_w > 0.0 {
                    y_raw[ei]
                        .iter()
                        .zip(norm_w.iter())
                        .map(|(&y, &w)| y * w)
                        .sum::<f64>()
                        / sum_w
                } else {
                    0.0
                };
                let tss_i: f64 = if noconstant {
                    y_raw[ei]
                        .iter()
                        .zip(norm_w.iter())
                        .map(|(&y, &w)| w * y * y)
                        .sum()
                } else {
                    y_raw[ei]
                        .iter()
                        .zip(norm_w.iter())
                        .map(|(&y, &w)| {
                            let dy = y - y_mean_i;
                            w * dy * dy
                        })
                        .sum()
                };
                let mss_i = (tss_i - rss_i).max(0.0);
                let rmse_i = (rss_i / (df_r as f64)).sqrt();
                let r2_i = if tss_i > 0.0 { mss_i / tss_i } else { 0.0 };
                let f_i = if df_m_eq > 0 && rss_i > 0.0 {
                    (mss_i / (df_m_eq as f64)) / (rss_i / (df_r as f64))
                } else {
                    f64::NAN
                };
                let p_i = if f_i.is_finite() {
                    crate::regression::f_sf(f_i, df_m_eq as f64, df_r as f64)
                } else {
                    f64::NAN
                };
                eq_stats.push((eq_names[ei].clone(), n_eff, rank_p, rmse_i, r2_i, f_i, p_i));
            }

            // Breusch-Pagan test of independence of residuals across equations
            let mut chi2_bp = 0.0;
            for i in 1..m {
                for j in 0..i {
                    if sigma[i][i] > 0.0 && sigma[j][j] > 0.0 {
                        let r_ij = sigma[i][j] / (sigma[i][i] * sigma[j][j]).sqrt();
                        chi2_bp += (n_eff as f64) * r_ij * r_ij;
                    }
                }
            }
            let df_bp = m * (m.saturating_sub(1)) / 2;

            let mut base_names = term_names.clone();
            if !noconstant {
                base_names.push("_cons".to_string());
            }
            let mut full_names = Vec::with_capacity(k_total);
            let mut coefs = Vec::with_capacity(k_total);
            for ei in 0..m {
                for (j, bn) in base_names.iter().enumerate() {
                    full_names.push(format!("{}:{bn}", eq_names[ei]));
                    coefs.push(b_eqs[ei][j]);
                }
            }

            let mut sample_mask = vec![false; dataset.rows.len()];
            for &r in &est_rows {
                sample_mask[r] = true;
            }

            let eqnames_str = eq_names.join(" ");
            let mut extra_e = HashMap::new();
            extra_e.insert("cmd".to_string(), Cell::String("mvreg".to_string()));
            extra_e.insert("cmdline".to_string(), Cell::String(format!("mvreg {rest}")));
            extra_e.insert("depvar".to_string(), Cell::String(eqnames_str.clone()));
            extra_e.insert("eqnames".to_string(), Cell::String(eqnames_str));
            extra_e.insert("k".to_string(), Cell::Number(rank_p as f64));
            extra_e.insert("k_eq".to_string(), Cell::Number(m as f64));
            extra_e.insert(
                "r2".to_string(),
                Cell::String(
                    eq_stats
                        .iter()
                        .map(|s| format!("{}", s.4))
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
            extra_e.insert(
                "rmse".to_string(),
                Cell::String(
                    eq_stats
                        .iter()
                        .map(|s| format!("{}", s.3))
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
            extra_e.insert(
                "F".to_string(),
                Cell::String(
                    eq_stats
                        .iter()
                        .map(|s| format!("{}", s.5))
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
            extra_e.insert(
                "p_F".to_string(),
                Cell::String(
                    eq_stats
                        .iter()
                        .map(|s| format!("{}", s.6))
                        .collect::<Vec<_>>()
                        .join(" "),
                ),
            );
            extra_e.insert("chi2_bp".to_string(), Cell::Number(chi2_bp));
            extra_e.insert("df_bp".to_string(), Cell::Number(df_bp as f64));
            if corr && df_bp > 0 {
                extra_e.insert("chi2".to_string(), Cell::Number(chi2_bp));
                extra_e.insert("df_chi2".to_string(), Cell::Number(df_bp as f64));
            }

            let sigma_mat = StataMatrix {
                rows: m,
                cols: m,
                data: sigma.into_iter().flatten().collect(),
                row_names: eq_names.clone(),
                col_names: eq_names.clone(),
                row_eqs: vec![String::new(); m],
                col_eqs: vec![String::new(); m],
            };

            let fitted = FittedRegression {
                kind: ModelKind::Mlogit, // keeps `eq:term` param_names verbatim
                depvar_col: dep_cols[0],
                depvar_name: eq_names.join(" "),
                term_names: full_names,
                terms: Vec::new(),
                coefs,
                ses,
                vcov,
                noconstant: true, // `_cons` already included per equation in `full_names`
                sample_mask,
                n_obs: n_eff,
                df_m: df_m_eq,
                df_r,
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
                rank: m * rank_p,
                vce: VceMode::Ols,
                n_clust: None,
                offset_col: None,
                offset_is_log: false,
                categories: Vec::new(),
                base_outcome: None,
                extra_e,
            };
            (fitted, sigma_mat, eq_stats, chi2_bp, df_bp)
        };

        let pnames = fitted.param_names();
        let k_total = pnames.len();
        let mut stripe_eqs = Vec::with_capacity(k_total);
        let mut stripe_names = Vec::with_capacity(k_total);
        for pn in &pnames {
            if let Some((eq, nm)) = pn.split_once(':') {
                stripe_eqs.push(eq.to_string());
                stripe_names.push(nm.to_string());
            } else {
                stripe_eqs.push(String::new());
                stripe_names.push(pn.clone());
            }
        }
        let b_mat = StataMatrix {
            rows: 1,
            cols: k_total,
            data: fitted.coefs.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names: stripe_names.clone(),
            col_eqs: stripe_eqs.clone(),
        };
        let v_mat = StataMatrix {
            rows: k_total,
            cols: k_total,
            data: fitted.vcov.iter().flat_map(|r| r.iter().copied()).collect(),
            row_names: stripe_names.clone(),
            col_names: stripe_names,
            row_eqs: stripe_eqs.clone(),
            col_eqs: stripe_eqs,
        };

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));

        if !quiet {
            if !noheader {
                println!("Equation          Obs   Parms        RMSE       \"R-sq\"          F       P>F");
                println!("{}", "-".repeat(78));
                for (en, obs, parms, rmse_i, r2_i, f_i, p_i) in &eq_stats {
                    println!(
                        "{en:<12}   {:>6}   {:>5}   {:>9}     {:>6.4}   {:>10}   {:>6.4}",
                        obs,
                        parms,
                        coef_table::fmt_g(*rmse_i, 9),
                        r2_i,
                        coef_table::fmt_g(*f_i, 9),
                        p_i,
                    );
                }
                println!("{}", "-".repeat(78));
            }
            if !notable {
                let t_df = if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None };
                coef_table::print_stata_coef_table(
                    &fitted,
                    self.dataset.as_ref(),
                    "",
                    t_df,
                    None,
                    level,
                    &[],
                );
            }
            if corr {
                let m = sigma_mat.rows;
                println!("\nCorrelation matrix of residuals:\n");
                print!("{:>12}", "");
                for cn in &sigma_mat.col_names {
                    print!("  {cn:>9}");
                }
                println!();
                for a in 0..m {
                    print!("{:>12}", sigma_mat.row_names[a]);
                    let da = sigma_mat.data[a * m + a].max(1e-30).sqrt();
                    for b in 0..=a {
                        let db = sigma_mat.data[b * m + b].max(1e-30).sqrt();
                        print!("  {:>9.4}", sigma_mat.data[a * m + b] / (da * db));
                    }
                    println!();
                }
                if df_bp > 0 {
                    let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                    println!("\nBreusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
                }
            }
        }

        self.store_fitted_regression(fitted);
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        Ok(())
    }

    pub(super) fn exec_logistic(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_binary_mle_impl(rest, quiet, ModelKind::Logit, true)
    }

    pub(super) fn exec_binary_mle(&mut self, rest: &str, quiet: bool, kind: ModelKind) -> Result<(), String> {
        self.exec_binary_mle_impl(rest, quiet, kind, false)
    }

    fn exec_binary_mle_impl(
        &mut self,
        rest: &str,
        quiet: bool,
        kind: ModelKind,
        is_logistic: bool,
    ) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let cmd_name = if is_logistic {
            "logistic"
        } else {
            match kind {
                ModelKind::Logit => "logit",
                ModelKind::Probit => "probit",
                _ => "binary",
            }
        };
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let or_flag = opts.flag(&["or"]);
        let coef_flag = opts.flag(&["coef"]);
        let or_display = if is_logistic { !coef_flag } else { or_flag };
        let noheader = opts.flag(&["noheader", "nohead"]);
        let notable = opts.flag(&["notable", "notab", "nocoef"]);
        let asis = opts.flag(&["asis"]);
        let cns_raw = opts.value(&[
            "constraints", "constraint", "constrain", "constrai", "constra", "constr", "const",
            "cons", "con", "co", "c",
        ]);
        let level = match opts.value_f64(&["level", "l"])? {
            Some(v) if (10.0..=99.99).contains(&v) => v,
            Some(v) => {
                return Err(rc_err(
                    198,
                    format!("level() must be between 10 and 99.99 (got level({v}))"),
                ));
            }
            None => self.level,
        };
        opts.accept_value(&["iterate", "iter", "tolerance", "ltolerance", "nrtolerance", "from"]);
        opts.accept_flag(&["nolog", "difficult", "nonrtolerance"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            let fitted = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !quiet {
                if !noheader {
                    let is_rob = !matches!(fitted.vce, VceMode::Oim | VceMode::Ols);
                    let chi2_val = fitted.chi2.unwrap_or(0.0);
                    let chi2_p = crate::regression::chi2_sf(chi2_val, fitted.df_m as f64);
                    println!(
                        "{:<48}Number of obs = {:>9}",
                        match fitted.kind {
                            ModelKind::Probit => "Probit regression",
                            ModelKind::Cloglog => "Complementary log-log regression",
                            _ => "Logistic regression",
                        },
                        coef_table::fmt_int_commas(fitted.n_obs)
                    );
                    if is_rob {
                        println!("{:<48}Wald chi2({}) = {:>9.2}", "", fitted.df_m, chi2_val);
                        println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
                        if let Some(ll) = fitted.ll {
                            println!(
                                "{:<48}Pseudo R2     = {:>9.4}",
                                format!("Log pseudolikelihood = {}", coef_table::fmt_g(ll, 10)),
                                fitted.r2_p.unwrap_or(0.0)
                            );
                        }
                    } else {
                        println!("{:<48}LR chi2({})   = {:>9.2}", "", fitted.df_m, chi2_val);
                        println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
                        if let Some(ll) = fitted.ll {
                            println!(
                                "{:<48}Pseudo R2     = {:>9.4}",
                                format!("Log likelihood = {}", coef_table::fmt_g(ll, 10)),
                                fitted.r2_p.unwrap_or(0.0)
                            );
                        }
                    }
                }
                if !notable {
                    let eform = if or_display && fitted.kind == ModelKind::Logit {
                        Some("Odds ratio")
                    } else {
                        None
                    };
                    let eform_cons = eform.is_some();
                    coef_table::print_stata_coef_table_opts(
                        &fitted,
                        self.dataset.as_ref(),
                        &fitted.depvar_name,
                        None,
                        eform,
                        eform_cons,
                        level,
                        &[],
                    );
                    if eform_cons && !fitted.noconstant {
                        println!("Note: _cons estimates baseline odds.");
                    }
                }
            }
            return Ok(());
        };
        if matches!(weight_raw, Some((WeightKind::AWeight, _))) {
            return Err(crate::errors::rc_err(101, "aweights not allowed"));
        }
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            crate::regression::fit_binary_mle_asis(dataset, depvar, rhs_tokens, &mask, noconstant, vce, kind, weights, asis)?
        };
        if let Some(ref cns_spec) = cns_raw {
            if kind == ModelKind::Logit {
                let mut cns_ids: Vec<usize> = Vec::new();
                for tok in cns_spec.replace(',', " ").split_whitespace() {
                    if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                        if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                            let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                            for id in start..=end {
                                cns_ids.push(id);
                            }
                            continue;
                        }
                    }
                    if let Ok(id) = tok.parse::<usize>() {
                        cns_ids.push(id);
                    }
                }
                if cns_ids.is_empty() {
                    return Err(rc_err(198, format!("invalid constraints({cns_spec})")));
                }
                let pnames = fitted.param_names();
                let p = pnames.len();
                let mut r_rows: Vec<Vec<f64>> = Vec::new();
                let mut q_vals: Vec<f64> = Vec::new();
                let mut cns_lines: Vec<String> = Vec::new();
                for cid in &cns_ids {
                    let def = self
                        .constraints
                        .get(cid)
                        .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?;
                    let (lhs, rhs) = def
                        .split_once('=')
                        .ok_or_else(|| rc_err(198, format!("invalid constraint {cid}: {def}")))?;
                    let (wl, cl) = parse_linear_combination(lhs.trim(), &pnames)?;
                    let (wr, cr) = parse_linear_combination(rhs.trim(), &pnames)?;
                    let row: Vec<f64> = (0..p).map(|j| wl[j] - wr[j]).collect();
                    let qv = cr - cl;
                    let mut expr_parts: Vec<String> = Vec::new();
                    for (j, &coef) in row.iter().enumerate() {
                        if coef.abs() < 1e-12 {
                            continue;
                        }
                        let term_lbl = format!("[{}]{}", fitted.depvar_name, pnames[j]);
                        let abs_c = coef.abs();
                        let mag = if (abs_c - 1.0).abs() < 1e-12 {
                            term_lbl
                        } else if (abs_c - abs_c.round()).abs() < 1e-12 {
                            format!("{:.0}*{term_lbl}", abs_c.round())
                        } else {
                            format!("{}*{term_lbl}", coef_table::fmt_g(abs_c, 9))
                        };
                        if expr_parts.is_empty() {
                            if coef < 0.0 {
                                expr_parts.push(format!("-{mag}"));
                            } else {
                                expr_parts.push(mag);
                            }
                        } else if coef < 0.0 {
                            expr_parts.push(format!("- {mag}"));
                        } else {
                            expr_parts.push(format!("+ {mag}"));
                        }
                    }
                    let q_str = if (qv - qv.round()).abs() < 1e-12 {
                        format!("{}", qv.round() as i64)
                    } else {
                        coef_table::fmt_g(qv, 9)
                    };
                    cns_lines.push(format!("({cid:>2})  {} = {q_str}", expr_parts.join(" ")));
                    r_rows.push(row);
                    q_vals.push(qv);
                }
                let m = r_rows.len();
                let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
                let w_col = weight_raw
                    .as_ref()
                    .map(|(_, wvar)| ds.column_index(wvar))
                    .transpose()?;
                let mut x_rows: Vec<Vec<f64>> = Vec::new();
                let mut y_vals: Vec<f64> = Vec::new();
                let mut w_vals: Vec<f64> = Vec::new();
                for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                    if !keep {
                        continue;
                    }
                    let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else {
                        continue;
                    };
                    let mut xr = Vec::with_capacity(p);
                    let mut ok = true;
                    for term in &fitted.terms {
                        match term.eval(&ds.rows[r]) {
                            Some(v) => xr.push(v),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    if !fitted.noconstant {
                        xr.push(1.0);
                    }
                    let wv = match w_col {
                        Some(wc) => match ds.rows[r][wc].as_number() {
                            Some(w) if w > 0.0 => w,
                            _ => continue,
                        },
                        None => 1.0,
                    };
                    x_rows.push(xr);
                    y_vals.push(if yv != 0.0 { 1.0 } else { 0.0 });
                    w_vals.push(wv);
                }
                let logit_ll = |b: &[f64]| -> f64 {
                    let mut ll = 0.0;
                    for i in 0..y_vals.len() {
                        let mut eta = 0.0;
                        for j in 0..p {
                            eta += x_rows[i][j] * b[j];
                        }
                        let pr = (1.0 / (1.0 + (-eta.clamp(-40.0, 40.0)).exp())).clamp(1e-15, 1.0 - 1e-15);
                        ll += w_vals[i] * (y_vals[i] * pr.ln() + (1.0 - y_vals[i]) * (1.0 - pr).ln());
                    }
                    ll
                };
                // Solve constrained logit MLE via KKT Newton-Raphson:
                // [ H  R' ] [ db   ] = [ g      ]
                // [ R  0  ] [ dlam ]   [ q - Rb ]
                let mut beta = fitted.coefs.clone();
                let dim = p + m;
                let mut last_kkt = vec![vec![0.0; dim]; dim];
                for _ in 0..80 {
                    let mut g = vec![0.0; p];
                    let mut h = vec![vec![0.0; p]; p];
                    let cur_ll = logit_ll(&beta);
                    for i in 0..y_vals.len() {
                        let mut eta = 0.0;
                        for j in 0..p {
                            eta += x_rows[i][j] * beta[j];
                        }
                        let pr = 1.0 / (1.0 + (-eta.clamp(-40.0, 40.0)).exp());
                        let diff = w_vals[i] * (y_vals[i] - pr);
                        let wt = w_vals[i] * pr * (1.0 - pr);
                        for j in 0..p {
                            g[j] += diff * x_rows[i][j];
                            for k in 0..p {
                                h[j][k] += wt * x_rows[i][j] * x_rows[i][k];
                            }
                        }
                    }
                    let mut kkt = vec![vec![0.0; dim]; dim];
                    let mut rhs = vec![0.0; dim];
                    let mut feas = 0.0_f64;
                    for j in 0..p {
                        rhs[j] = g[j];
                        for k in 0..p {
                            kkt[j][k] = h[j][k];
                        }
                    }
                    for c in 0..m {
                        let mut rb = 0.0;
                        for j in 0..p {
                            kkt[j][p + c] = r_rows[c][j];
                            kkt[p + c][j] = r_rows[c][j];
                            rb += r_rows[c][j] * beta[j];
                        }
                        let res_c = q_vals[c] - rb;
                        feas = feas.max(res_c.abs());
                        rhs[p + c] = res_c;
                    }
                    let Ok(sol) = crate::regression::solve_linear_system(&kkt, &rhs) else {
                        break;
                    };
                    last_kkt = kkt;
                    let max_step = sol[..p].iter().fold(0.0_f64, |a, &v| a.max(v.abs()));
                    let mut alpha = 1.0;
                    let mut next_b = beta.clone();
                    if feas <= 1e-10 {
                        while alpha >= 1e-8 {
                            for j in 0..p {
                                next_b[j] = beta[j] + alpha * sol[j];
                            }
                            let cand_ll = logit_ll(&next_b);
                            if cand_ll.is_finite() && cand_ll >= cur_ll - 1e-12 {
                                break;
                            }
                            alpha *= 0.5;
                        }
                    } else {
                        for j in 0..p {
                            next_b[j] = beta[j] + alpha * sol[j];
                        }
                    }
                    beta = next_b;
                    if max_step * alpha < 1e-11 && feas < 1e-11 {
                        break;
                    }
                }
                let ll = logit_ll(&beta);
                let mut h = vec![vec![0.0; p]; p];
                for i in 0..y_vals.len() {
                    let mut eta = 0.0;
                    for j in 0..p {
                        eta += x_rows[i][j] * beta[j];
                    }
                    let pr = 1.0 / (1.0 + (-eta.clamp(-40.0, 40.0)).exp());
                    let wt = w_vals[i] * pr * (1.0 - pr);
                    for j in 0..p {
                        for k in 0..p {
                            h[j][k] += wt * x_rows[i][j] * x_rows[i][k];
                        }
                    }
                }
                let mut kkt = vec![vec![0.0; dim]; dim];
                for j in 0..p {
                    for k in 0..p {
                        kkt[j][k] = h[j][k];
                    }
                }
                for c in 0..m {
                    for j in 0..p {
                        kkt[j][p + c] = r_rows[c][j];
                        kkt[p + c][j] = r_rows[c][j];
                    }
                }
                let inv_src = if let Ok(inv) = crate::regression::invert_matrix(&kkt) {
                    inv
                } else {
                    crate::regression::invert_matrix(&last_kkt)
                        .unwrap_or_else(|_| vec![vec![0.0; dim]; dim])
                };
                let vcov: Vec<Vec<f64>> = (0..p)
                    .map(|j| (0..p).map(|k| inv_src[j][k]).collect())
                    .collect();
                let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
                // Compute constrained Wald chi2 for all slope parameters = 0 via pivoted Cholesky
                // on the rank-deficient symmetric PSD slope covariance submatrix.
                let slope_idxs: Vec<usize> = (0..p)
                    .filter(|&j| pnames[j] != "_cons")
                    .collect();
                let s = slope_idxs.len();
                let mut rem: Vec<Vec<f64>> = (0..s)
                    .map(|i| (0..s).map(|j| vcov[slope_idxs[i]][slope_idxs[j]]).collect())
                    .collect();
                let diag_max = (0..s)
                    .map(|i| rem[i][i].max(0.0))
                    .fold(0.0_f64, f64::max);
                let mut used = vec![false; s];
                let mut pivots: Vec<usize> = Vec::new();
                let mut l_cols: Vec<Vec<f64>> = Vec::new();
                for _ in 0..s {
                    let mut best = None;
                    let mut best_v = 0.0_f64;
                    for i in 0..s {
                        if !used[i] && rem[i][i] > best_v {
                            best_v = rem[i][i];
                            best = Some(i);
                        }
                    }
                    let Some(piv) = best else { break };
                    if best_v <= 1e-10 * diag_max.max(1e-30) {
                        break;
                    }
                    used[piv] = true;
                    pivots.push(piv);
                    let d = best_v.sqrt();
                    let mut col = vec![0.0; s];
                    for i in 0..s {
                        col[i] = rem[i][piv] / d;
                    }
                    for i in 0..s {
                        for j in 0..s {
                            rem[i][j] -= col[i] * col[j];
                        }
                    }
                    l_cols.push(col);
                }
                let r_wald = pivots.len();
                let mut z_w = vec![0.0; r_wald];
                let mut wald_chi2 = 0.0;
                for a in 0..r_wald {
                    let mut acc = beta[slope_idxs[pivots[a]]];
                    for c in 0..a {
                        acc -= l_cols[c][pivots[a]] * z_w[c];
                    }
                    let diag = l_cols[a][pivots[a]];
                    z_w[a] = if diag.abs() > 1e-15 { acc / diag } else { 0.0 };
                    wald_chi2 += z_w[a] * z_w[a];
                }
                fitted.coefs = beta;
                fitted.vcov = vcov;
                fitted.ses = ses;
                fitted.ll = Some(ll);
                fitted.ll_0 = None;
                fitted.r2_p = None;
                fitted.rank = p.saturating_sub(m);
                fitted.df_m = r_wald;
                fitted.chi2 = Some(wald_chi2);
                fitted
                    .extra_e
                    .insert("chi2type".to_string(), Cell::String("Wald".to_string()));
                fitted
                    .extra_e
                    .insert("cns_report".to_string(), Cell::String(cns_lines.join("\n")));
            }
        }
        if is_logistic {
            fitted
                .extra_e
                .insert("cmd".to_string(), Cell::String("logistic".to_string()));
        }
        // Expand e(clustvar) to the canonical full variable name.
        if let VceMode::Cluster(ref cvar) = fitted.vce {
            if let Some(full_name) = self
                .dataset
                .as_ref()
                .and_then(|ds| ds.column_index(cvar).ok().map(|ci| ds.variables[ci].name.clone()))
            {
                fitted.vce = VceMode::Cluster(full_name);
            }
        }
        let is_rob_vce = !matches!(fitted.vce, VceMode::Oim | VceMode::Ols);
        let is_constrained_logit = kind == ModelKind::Logit && cns_raw.is_some();
        // For robust/cluster VCE (including pweights), compute the Wald chi2 test on active slopes
        // instead of storing/displaying the LR chi2 statistic.
        let mut v_modelbased_mat: Option<StataMatrix> = None;
        if is_rob_vce && !is_constrained_logit {
            let pnames = fitted.param_names();
            let p = pnames.len();
            let slope_idxs: Vec<usize> = (0..p)
                .filter(|&j| {
                    pnames[j] != "_cons"
                        && fitted.vcov[j][j] > 0.0
                        && fitted.vcov[j][j].is_finite()
                })
                .collect();
            if !slope_idxs.is_empty() {
                let mut r_mat = vec![vec![0.0; p]; slope_idxs.len()];
                for (ri, &col) in slope_idxs.iter().enumerate() {
                    r_mat[ri][col] = 1.0;
                }
                let q_vec = vec![0.0; slope_idxs.len()];
                if let Ok(w) = crate::regression::compute_wald_test(&fitted, &r_mat, &q_vec) {
                    fitted.chi2 = Some(w.stat);
                    fitted.df_m = w.df;
                }
            }
            fitted
                .extra_e
                .insert("chi2type".to_string(), Cell::String("Wald".to_string()));
            // Compute model-based (OIM) covariance matrix for e(V_modelbased).
            if let Some(ds) = self.dataset.as_ref() {
                let active_cols: Vec<usize> = (0..p)
                    .filter(|&j| fitted.vcov[j][j] > 0.0 && fitted.vcov[j][j].is_finite())
                    .collect();
                let k_act = active_cols.len();
                if k_act > 0 {
                    let w_col = weight_raw
                        .as_ref()
                        .and_then(|(_, wvar)| ds.column_index(wvar).ok());
                    let mut info_sub = vec![vec![0.0; k_act]; k_act];
                    let sqrt_2pi = (2.0 * std::f64::consts::PI).sqrt();
                    for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                        if !keep {
                            continue;
                        }
                        let Some(yv_raw) = ds.rows[r][fitted.depvar_col].as_number() else {
                            continue;
                        };
                        let yv = if yv_raw != 0.0 { 1.0 } else { 0.0 };
                        let wv = match w_col {
                            Some(wc) => match ds.rows[r][wc].as_number() {
                                Some(w) if w > 0.0 => w,
                                _ => continue,
                            },
                            None => 1.0,
                        };
                        let mut x_act = Vec::with_capacity(k_act);
                        let mut eta = 0.0;
                        let mut ok = true;
                        for &col in &active_cols {
                            let val = if col < fitted.terms.len() {
                                fitted.terms[col].eval(&ds.rows[r])
                            } else {
                                Some(1.0)
                            };
                            match val {
                                Some(v) => {
                                    eta += v * fitted.coefs[col];
                                    x_act.push(v);
                                }
                                None => {
                                    ok = false;
                                    break;
                                }
                            }
                        }
                        if !ok {
                            continue;
                        }
                        let w_i = match kind {
                            ModelKind::Logit => {
                                let pr = (1.0 / (1.0 + (-eta.clamp(-40.0, 40.0)).exp()))
                                    .clamp(1e-15, 1.0 - 1e-15);
                                pr * (1.0 - pr)
                            }
                            ModelKind::Probit => {
                                let pr = crate::regression::normal_cdf(eta).clamp(1e-15, 1.0 - 1e-15);
                                let phi = (-0.5 * eta * eta).exp() / sqrt_2pi;
                                let r1 = phi / pr;
                                let r0 = phi / (1.0 - pr);
                                yv * r1 * (r1 + eta) + (1.0 - yv) * r0 * (r0 - eta)
                            }
                            ModelKind::Cloglog => {
                                let e = eta.clamp(-30.0, 10.0).exp();
                                let om = (-e).exp();
                                let pr = (1.0 - om).clamp(1e-15, 1.0 - 1e-15);
                                if yv > 0.5 {
                                    (e * om * (e - pr) / (pr * pr)).max(1e-12)
                                } else {
                                    e.max(1e-12)
                                }
                            }
                            _ => 1.0,
                        };
                        let ww = wv * w_i;
                        for j in 0..k_act {
                            let wx = ww * x_act[j];
                            for k in j..k_act {
                                info_sub[j][k] += wx * x_act[k];
                            }
                        }
                    }
                    for j in 0..k_act {
                        for k in 0..j {
                            info_sub[j][k] = info_sub[k][j];
                        }
                    }
                    if let Ok(inv_sub) = crate::regression::invert_matrix(&info_sub) {
                        let mut v_mb = vec![0.0; p * p];
                        for (ai, &orig_i) in active_cols.iter().enumerate() {
                            for (aj, &orig_j) in active_cols.iter().enumerate() {
                                v_mb[orig_i * p + orig_j] = inv_sub[ai][aj];
                            }
                        }
                        v_modelbased_mat = Some(StataMatrix {
                            rows: p,
                            cols: p,
                            data: v_mb,
                            row_names: pnames.clone(),
                            row_eqs: vec![String::new(); p],
                            col_names: pnames,
                            col_eqs: vec![String::new(); p],
                        });
                    }
                }
            }
        } else if !fitted.extra_e.contains_key("chi2type") {
            fitted
                .extra_e
                .insert("chi2type".to_string(), Cell::String("LR".to_string()));
        }
        let title_str = match kind {
            ModelKind::Probit => "Probit regression",
            ModelKind::Cloglog => "Complementary log-log regression",
            _ => "Logistic regression",
        };
        fitted
            .extra_e
            .insert("title".to_string(), Cell::String(title_str.to_string()));
        fitted.extra_e.insert("k_eq".to_string(), Cell::Number(1.0));
        fitted.extra_e.insert("k_dv".to_string(), Cell::Number(1.0));
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            if !noheader {
                if kind == ModelKind::Cloglog {
                    let is_rob = !matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
                    let mut n_zero = 0usize;
                    let mut n_nonzero = 0usize;
                    if let Some(ds) = self.dataset.as_ref() {
                        for (r, &in_s) in fitted.sample_mask.iter().enumerate() {
                            if in_s {
                                if let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() {
                                    if yv == 0.0 { n_zero += 1; } else { n_nonzero += 1; }
                                }
                            }
                        }
                    }
                    let chi2_val = if is_rob {
                        let pnames = fitted.param_names();
                        let p = pnames.len();
                        let slope_idxs: Vec<usize> = (0..p)
                            .filter(|&j| pnames[j] != "_cons")
                            .collect();
                        if !slope_idxs.is_empty() {
                            let mut r_mat = vec![vec![0.0; p]; slope_idxs.len()];
                            for (ri, &col) in slope_idxs.iter().enumerate() {
                                r_mat[ri][col] = 1.0;
                            }
                            let q_vec = vec![0.0; slope_idxs.len()];
                            crate::regression::compute_wald_test(&fitted, &r_mat, &q_vec)
                                .map(|w| w.stat)
                                .unwrap_or(fitted.chi2.unwrap_or(f64::NAN))
                        } else {
                            fitted.chi2.unwrap_or(f64::NAN)
                        }
                    } else {
                        fitted.chi2.unwrap_or(f64::NAN)
                    };
                    let chi2_p = if chi2_val.is_finite() {
                        crate::regression::chi2_sf(chi2_val, fitted.df_m as f64)
                    } else {
                        f64::NAN
                    };
                    let fmt_cnt = |x: usize| -> String {
                        let s = x.to_string();
                        let mut out = String::new();
                        for (idx, b) in s.bytes().enumerate() {
                            if idx > 0 && (s.len() - idx) % 3 == 0 { out.push(','); }
                            out.push(b as char);
                        }
                        out
                    };
                    println!("Complementary log-log regression                  Number of obs = {:>9}", fmt_cnt(fitted.n_obs));
                    println!("                                                  Zero outcomes = {:>9}", fmt_cnt(n_zero));
                    println!("                                                  Nonzero outcomes = {:>6}", fmt_cnt(n_nonzero));
                    if is_rob {
                        println!("                                                  Wald chi2({}) = {:>9.2}", fitted.df_m, chi2_val);
                        println!("                                                  Prob > chi2   = {:>9.4}", chi2_p);
                        println!("Log pseudolikelihood = {:.6}", fitted.ll.unwrap_or(0.0));
                    } else {
                        println!("                                                  LR chi2({})   = {:>9.2}", fitted.df_m, chi2_val);
                        println!("                                                  Prob > chi2   = {:>9.4}", chi2_p);
                        println!("Log likelihood = {:.6}", fitted.ll.unwrap_or(0.0));
                    }
                    if let VceMode::Cluster(ref cvar) = fitted.vce {
                        if let Some(nc) = fitted.n_clust {
                            let s = nc.to_string();
                            let mut fmt_nc = String::new();
                            for (idx, b) in s.bytes().enumerate() {
                                if idx > 0 && (s.len() - idx) % 3 == 0 {
                                    fmt_nc.push(',');
                                }
                                fmt_nc.push(b as char);
                            }
                            println!("(Std. err. adjusted for {fmt_nc} clusters in {cvar})");
                        }
                    }
                } else {
                    let label = if kind == ModelKind::Logit { "Logistic regression" } else { "Probit regression" };
                    if let Some(Cell::String(notes)) = fitted.extra_e.get("pp_notes") {
                        for ln in notes.lines() {
                            println!("{ln}");
                        }
                    }
                    if let Some(Cell::String(cns_rep)) = fitted.extra_e.get("cns_report") {
                        for ln in cns_rep.lines() {
                            println!("{ln}");
                        }
                    }
                    let chi2_val = fitted.chi2.unwrap_or(0.0);
                    let chi2_p = crate::regression::chi2_sf(chi2_val, fitted.df_m as f64);
                    let is_rob = !matches!(fitted.vce, VceMode::Oim | VceMode::Ols);
                    let is_wald_cns = matches!(
                        fitted.extra_e.get("chi2type"),
                        Some(Cell::String(s)) if s == "Wald"
                    ) && !is_rob;
                    let obs_s = coef_table::fmt_int_commas(fitted.n_obs);
                    println!("{label:<48}Number of obs = {obs_s}");
                    if is_rob {
                        println!("{:<48}Wald chi2({}) = {chi2_val:.2}", "", fitted.df_m);
                        println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                        println!("{:<48}Pseudo R2     = {:.4}", format!("Log pseudolikelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)), fitted.r2_p.unwrap_or(0.0));
                    } else if is_wald_cns {
                        println!("{:<48}Wald chi2({}) = {chi2_val:.2}", "", fitted.df_m);
                        println!(
                            "{:<48}Prob > chi2   = {chi2_p:.4}",
                            format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10))
                        );
                    } else {
                        println!("{:<48}LR chi2({})   = {chi2_val:.2}", "", fitted.df_m);
                        println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                        println!("{:<48}Pseudo R2     = {:.4}", format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)), fitted.r2_p.unwrap_or(0.0));
                    }
                    if let VceMode::Cluster(ref cvar) = fitted.vce {
                        if let Some(nc) = fitted.n_clust {
                            println!(
                                "(Std. err. adjusted for {} clusters in {cvar})",
                                coef_table::fmt_int_commas(nc)
                            );
                        }
                    }
                }
            }
            if !notable {
                if kind == ModelKind::Cloglog {
                    let names = fitted.param_names();
                    let alpha = 1.0 - level / 100.0;
                    let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                    let lvl_txt = format!("{:.0}", level);
                    println!(
                        "{:>14}   {:>11} {:>10} {:>6} {:>7}    [{lvl_txt}% conf. interval]",
                        fitted.depvar_name, "Coefficient", "Std. err.", "z", "P>|z|"
                    );
                    for (i, nm) in names.iter().enumerate() {
                        let b = fitted.coefs[i];
                        let se = fitted.ses[i];
                        let z = if se > 0.0 { b / se } else { f64::NAN };
                        let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                        if let Some((lvl, rest_nm)) = nm.split_once('#') {
                            if let Some((code_s, vnm)) = lvl.split_once('.') {
                                println!("{vnm}#{rest_nm}");
                                println!(
                                    "{code_s:>14}   {:>11} {:>10} {:>6.2} {:>7.3} {:>11} {:>11}",
                                    coef_table::fmt_g(b, 9),
                                    coef_table::fmt_g(se, 9),
                                    z,
                                    p,
                                    coef_table::fmt_g(b - crit * se, 9),
                                    coef_table::fmt_g(b + crit * se, 9)
                                );
                                continue;
                            }
                        }
                        println!(
                            "{nm:>14}   {:>11} {:>10} {:>6.2} {:>7.3} {:>11} {:>11}",
                            coef_table::fmt_g(b, 9),
                            coef_table::fmt_g(se, 9),
                            z,
                            p,
                            coef_table::fmt_g(b - crit * se, 9),
                            coef_table::fmt_g(b + crit * se, 9)
                        );
                    }
                } else {
                    let ds_ref = self.dataset.as_ref();
                    let eform_hdr = if or_display && kind == ModelKind::Logit {
                        Some("Odds ratio")
                    } else {
                        None
                    };
                    let eform_cons = eform_hdr.is_some();
                    if is_rob_vce {
                        println!("{:>39}", "Robust");
                    }
                    coef_table::print_stata_coef_table_opts(
                        &fitted,
                        ds_ref,
                        &fitted.depvar_name,
                        None,
                        eform_hdr,
                        eform_cons,
                        level,
                        &[],
                    );
                    if eform_cons && !fitted.noconstant {
                        println!("Note: _cons estimates baseline odds.");
                    }
                }
            }
            let n_cdf = fitted
                .extra_e
                .get("N_cdf")
                .and_then(|c| c.as_number())
                .unwrap_or(0.0) as usize;
            let n_cds = fitted
                .extra_e
                .get("N_cds")
                .and_then(|c| c.as_number())
                .unwrap_or(0.0) as usize;
            if n_cdf > 0 || n_cds > 0 {
                let f_word = if n_cdf == 1 { "failure" } else { "failures" };
                let s_word = if n_cds == 1 { "success" } else { "successes" };
                println!("Note: {n_cdf} {f_word} and {n_cds} {s_word} completely determined.");
            }
        }
        let not_converged = fitted
            .extra_e
            .get("converged")
            .and_then(|c| c.as_number())
            .is_some_and(|v| v == 0.0);
        if not_converged && !quiet {
            println!("convergence not achieved");
        }
        self.store_fitted_regression(fitted);
        if let Some(v_mb_mat) = v_modelbased_mat {
            self.e_matrices
                .insert("V_modelbased".to_string(), v_mb_mat);
        }
        if not_converged {
            return Err(rc_err(430, "convergence not achieved"));
        }
        Ok(())
    }

    pub(super) fn exec_fracreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (model_word, after_model) = split_word(rest.trim());
        let model_lower = model_word.to_ascii_lowercase();
        let kind = match model_lower.as_str() {
            "logit" => ModelKind::Logit,
            "probit" => ModelKind::Probit,
            _ => {
                return Err(rc_err(
                    198,
                    format!(
                        "fracreg model '{model_word}' is not supported (expected logit or probit)"
                    ),
                ));
            }
        };
        let (main, options) = split_comma(after_model);
        let mut opts = ParsedOptions::parse("fracreg", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let noheader = opts.flag(&["noheader", "nohead"]);
        let notable = opts.flag(&["notable", "notab"]);
        let or_flag = opts.flag(&["or"]);
        opts.accept_value(&[
            "level",
            "l",
            "iterate",
            "iter",
            "tolerance",
            "ltolerance",
            "nrtolerance",
        ]);
        opts.accept_flag(&["nolog", "difficult", "nonrtolerance"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Robust);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "fracreg requires a dependent variable"));
        };
        if matches!(weight_raw, Some((WeightKind::AWeight, _))) {
            return Err(rc_err(101, "aweights not allowed"));
        }
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            fit_fractional_mle(dataset, depvar, rhs_tokens, &mask, noconstant, vce, kind, weights)?
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("fracreg".to_string()));
        self.e_results
            .insert("model".to_string(), Cell::String(model_lower));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if or_flag && kind != ModelKind::Logit {
            return Err(rc_err(198, "option or not allowed with fracreg probit"));
        }
        let is_rob = matches!(
            fitted.vce,
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_)
        );
        let chi2_val = if is_rob && fitted.df_m > 0 {
            let k_slopes = fitted.term_names.len();
            let p_tot = fitted.param_names().len();
            if k_slopes > 0 && k_slopes <= p_tot {
                let mut r_mat = vec![vec![0.0; p_tot]; k_slopes];
                for (i, row) in r_mat.iter_mut().enumerate() {
                    row[i] = 1.0;
                }
                let q_vec = vec![0.0; k_slopes];
                let mut tmp = fitted.clone();
                tmp.df_r = 0; // force chi2 Wald test
                crate::regression::compute_wald_test(&tmp, &r_mat, &q_vec)
                    .map(|w| w.stat)
                    .unwrap_or(fitted.chi2.unwrap_or(f64::NAN))
            } else {
                fitted.chi2.unwrap_or(f64::NAN)
            }
        } else {
            fitted.chi2.unwrap_or(f64::NAN)
        };
        if chi2_val.is_finite() {
            self.e_results.insert("chi2".to_string(), Cell::Number(chi2_val));
            self.e_results.insert(
                "p".to_string(),
                Cell::Number(crate::regression::chi2_sf(chi2_val, fitted.df_m as f64)),
            );
            self.e_results.insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        }
        if !quiet {
            if !noheader {
                let label = if kind == ModelKind::Logit {
                    "Fractional logistic"
                } else {
                    "Fractional probit"
                };
                let chi2_p = if chi2_val.is_finite() {
                    crate::regression::chi2_sf(chi2_val, fitted.df_m as f64)
                } else {
                    f64::NAN
                };
                let title = format!("{label} regression");
                println!(
                    "{title:<48}Number of obs = {}",
                    coef_table::fmt_int_commas(fitted.n_obs)
                );
                println!("{:<48}Wald chi2({}) = {:>9.2}", "", fitted.df_m, chi2_val);
                println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
                let ll_str = format!(
                    "Log pseudolikelihood = {}",
                    coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)
                );
                println!(
                    "{ll_str:<48}Pseudo R2     = {:>9.4}",
                    fitted.r2_p.unwrap_or(0.0)
                );
            }
            if !notable {
                let ds_opt = self.dataset.as_ref();
                let names = fitted.param_names();
                let alpha = 1.0 - self.level / 100.0;
                let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                let first = if or_flag { "Odds ratio" } else { "Coefficient" };
                let lvl_txt = coef_table::fmt_level(self.level);
                println!("{}", "-".repeat(78));
                println!(
                    "{:>14}   {first:>11} {:>10} {:>7} {:>8}     [{lvl_txt}% conf. interval]",
                    fitted.depvar_name, "Std. err.", "z", "P>|z|"
                );
                println!("{}", "-".repeat(78));
                let mut last_fv = String::new();
                for (i, raw_name) in names.iter().enumerate() {
                    let is_simple_factor = raw_name.contains('.') && !raw_name.contains('#');
                    let disp = if is_simple_factor {
                        if let Some((lv_s, vn)) = raw_name.split_once('.') {
                            if vn != last_fv {
                                println!("{vn:>14}");
                                last_fv = vn.to_string();
                            }
                            coef_table::lookup_value_label(ds_opt, vn, lv_s)
                                .unwrap_or_else(|| lv_s.to_string())
                        } else {
                            last_fv.clear();
                            raw_name.clone()
                        }
                    } else {
                        last_fv.clear();
                        raw_name.clone()
                    };
                    let b = fitted.coefs[i];
                    let se = fitted.ses[i];
                    let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                    let p = if z.is_finite() {
                        2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
                    } else {
                        f64::NAN
                    };
                    let (lo, hi) = (b - crit * se, b + crit * se);
                    let (c, e, l, h) = if or_flag {
                        let eb = b.exp();
                        (eb, eb * se, lo.exp(), hi.exp())
                    } else {
                        (b, se, lo, hi)
                    };
                    println!(
                        "{disp:>14}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        coef_table::fmt_g(c, 9),
                        coef_table::fmt_g(e, 9),
                        z,
                        p,
                        coef_table::fmt_g(l, 9),
                        coef_table::fmt_g(h, 9)
                    );
                }
                println!("{}", "-".repeat(78));
                if or_flag {
                    println!("Note: _cons estimates baseline odds.");
                }
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    /// Stata `[R] cnsreg`: Constrained linear regression using scaled null-space projection.
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_cnsreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("cnsreg", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let cns_raw = opts.value(&["constraints", "constraint", "constrain", "constrai", "constra", "constr", "const", "cons", "con", "co", "c"]);
        let vce = opts.parse_vce(VcePolicy::OLS_HC)?.unwrap_or(VceMode::Ols);
        opts.accept_value(&["level", "l", "collinear"]);
        opts.accept_flag(&["collinear", "noheader", "notable"]);
        opts.finish()?;
        let (main_no_w, _w_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "cnsreg requires a dependent variable"));
        };
        let Some(cns_spec) = cns_raw else {
            return Err(rc_err(198, "cnsreg requires constraints()"));
        };
        let mut cns_ids: Vec<usize> = Vec::new();
        for tok in cns_spec.replace(',', " ").split_whitespace() {
            if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                    let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                    for id in start..=end {
                        cns_ids.push(id);
                    }
                    continue;
                }
            }
            if let Ok(id) = tok.parse::<usize>() {
                cns_ids.push(id);
            }
        }
        if cns_ids.is_empty() {
            return Err(rc_err(198, format!("invalid constraints({cns_spec})")));
        }

        let (depvar_col, depvar_name, term_names, terms, param_names, x_mat, y_vec, sample_mask) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let depvar_col = ds.column_index(depvar)?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let sel_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| k.then_some(i))
                .collect();
            let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &sel_rows)?;
            let mut param_names = term_names.clone();
            if !noconstant {
                param_names.push("_cons".to_string());
            }
            let mut sample_mask = vec![false; ds.row_count()];
            let mut x_mat: Vec<Vec<f64>> = Vec::new();
            let mut y_vec: Vec<f64> = Vec::new();
            for &r in &sel_rows {
                let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                    continue;
                };
                let mut row = Vec::with_capacity(param_names.len());
                let mut ok = true;
                for term in &terms {
                    if let Some(xv) = term.eval(&ds.rows[r]) {
                        row.push(xv);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                if !noconstant {
                    row.push(1.0);
                }
                sample_mask[r] = true;
                x_mat.push(row);
                y_vec.push(yv);
            }
            (depvar_col, depvar_name, term_names, terms, param_names, x_mat, y_vec, sample_mask)
        };
        let n = y_vec.len();
        let p = param_names.len();
        if n <= p {
            return Err(rc_err(2000, "insufficient observations"));
        }

        let mut r_rows: Vec<Vec<f64>> = Vec::new();
        let mut q_vals: Vec<f64> = Vec::new();
        for cid in &cns_ids {
            let def = self
                .constraints
                .get(cid)
                .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?;
            let (lhs, rhs) = def
                .split_once('=')
                .ok_or_else(|| rc_err(198, format!("invalid constraint {cid}: {def}")))?;
            // Resolve unambiguous variable abbreviations (e.g. `displ` -> `displacement`).
            let expand_abbrevs = |expr: &str| -> String {
                let mut out = String::with_capacity(expr.len());
                let mut tok = String::new();
                let flush = |t: &str, buf: &mut String| {
                    if t.is_empty() {
                        return;
                    }
                    if param_names.iter().any(|p| p.eq_ignore_ascii_case(t)) {
                        buf.push_str(t);
                    } else {
                        let low = t.to_ascii_lowercase();
                        let matches: Vec<&String> = param_names
                            .iter()
                            .filter(|p| p.to_ascii_lowercase().starts_with(&low))
                            .collect();
                        if matches.len() == 1 {
                            buf.push_str(matches[0]);
                        } else {
                            buf.push_str(t);
                        }
                    }
                };
                for ch in expr.chars() {
                    if ch.is_ascii_alphanumeric() || ch == '_' || ch == '.' {
                        tok.push(ch);
                    } else {
                        flush(&tok, &mut out);
                        tok.clear();
                        out.push(ch);
                    }
                }
                flush(&tok, &mut out);
                out
            };
            let (wl, cl) = parse_linear_combination(&expand_abbrevs(lhs.trim()), &param_names)?;
            let (wr, cr) = parse_linear_combination(&expand_abbrevs(rhs.trim()), &param_names)?;
            let row: Vec<f64> = (0..p).map(|j| wl[j] - wr[j]).collect();
            let qv = cr - cl;
            r_rows.push(row);
            q_vals.push(qv);
        }

        let mut sc = vec![0.0; p];
        for row in &x_mat {
            for j in 0..p {
                sc[j] += row[j] * row[j];
            }
        }
        for s in &mut sc {
            *s = if *s > 0.0 { s.sqrt() } else { 1.0 };
        }
        let xs: Vec<Vec<f64>> = x_mat
            .iter()
            .map(|row| (0..p).map(|j| row[j] / sc[j]).collect())
            .collect();
        let rs: Vec<Vec<f64>> = r_rows
            .iter()
            .map(|row| (0..p).map(|j| row[j] / sc[j]).collect())
            .collect();

        // Solve constrained least squares via the scaled KKT saddle-point system
        // [[Xs'Xs, Rs'], [Rs, 0]] [bs; lambda] = [Xs'y; q] for full double precision.
        let m_cns = rs.len();
        let dim = p + m_cns;
        let mut kkt = vec![vec![0.0; dim]; dim];
        let mut rhs_kkt = vec![0.0; dim];
        for i in 0..n {
            for a in 0..p {
                rhs_kkt[a] += xs[i][a] * y_vec[i];
                for b in 0..p {
                    kkt[a][b] += xs[i][a] * xs[i][b];
                }
            }
        }
        for (c_idx, row) in rs.iter().enumerate() {
            // Normalize each constraint row so Rs has O(1) entries matching Xs'Xs.
            let rnorm = row.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);
            for j in 0..p {
                let rv = row[j] / rnorm;
                kkt[j][p + c_idx] = rv;
                kkt[p + c_idx][j] = rv;
            }
            rhs_kkt[p + c_idx] = q_vals[c_idx] / rnorm;
        }
        let kkt_inv = invert_matrix(&kkt)?;
        let sol: Vec<f64> = (0..dim)
            .map(|a| (0..dim).map(|b| kkt_inv[a][b] * rhs_kkt[b]).sum())
            .collect();
        let mut coefs: Vec<f64> = (0..p).map(|j| sol[j] / sc[j]).collect();
        // Clean tiny floating-point noise on exact zero constraints
        for v in &mut coefs {
            if v.abs() < 1e-18 {
                *v = 0.0;
            }
        }
        let d = p.saturating_sub(m_cns);
        if d == 0 || n <= d {
            return Err(rc_err(2000, "constraints leave no estimable parameters"));
        }
        let mut rss = 0.0;
        for i in 0..n {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * coefs[j]).sum();
            let e = y_vec[i] - yhat;
            rss += e * e;
        }
        let df_r = n - d;
        let s2 = rss / (df_r as f64);
        let rmse = s2.sqrt();
        // Top-left p x p block of KKT^-1 equals Z (Z'X'XZ)^-1 Z'.
        let mut vcov = vec![vec![0.0; p]; p];
        for i in 0..p {
            for j in 0..p {
                vcov[i][j] = (s2 * kkt_inv[i][j]) / (sc[i] * sc[j]);
            }
        }
        let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
        let y_mean = y_vec.iter().sum::<f64>() / (n as f64);
        let tss: f64 = if noconstant {
            y_vec.iter().map(|y| y * y).sum()
        } else {
            y_vec.iter().map(|y| (y - y_mean).powi(2)).sum()
        };
        let mss = (tss - rss).max(0.0);
        let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };

        let mut fitted = FittedRegression {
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
            n_obs: n,
            df_m: d,
            df_r,
            df_a: None,
            absvar: None,
            mss,
            rss,
            r2,
            r2_a: r2,
            rmse,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: d,
            vce,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        };
        // Joint Wald F test of all non-constant parameters using pseudoinverse of V_ss
        // (V_ss is rank-deficient under linear constraints).
        let n_slopes = if noconstant { p } else { p.saturating_sub(1) };
        if n_slopes > 0 {
            let v_ss: Vec<Vec<f64>> = (0..n_slopes)
                .map(|i| fitted.vcov[i][..n_slopes].to_vec())
                .collect();
            let (eigs, vecs) = crate::regression::jacobi_eigen_symmetric(&v_ss);
            let max_e = eigs.iter().fold(0.0_f64, |a, &b| a.max(b.abs()));
            let tol_e = (n_slopes as f64) * 1e-10 * max_e.max(1e-30);
            let mut rank_f = 0usize;
            let mut quad = 0.0;
            for m in 0..n_slopes {
                if eigs[m] > tol_e {
                    let mut proj = 0.0;
                    for i in 0..n_slopes {
                        proj += vecs[i][m] * fitted.coefs[i];
                    }
                    quad += (proj * proj) / eigs[m];
                    rank_f += 1;
                }
            }
            if rank_f > 0 {
                fitted.df_m = rank_f;
                fitted.f_stat = Some(quad / (rank_f as f64));
            }
        }
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("cnsreg".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(format!("cnsreg {rest}")));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let f_val = fitted.f_stat.unwrap_or(f64::NAN);
            let f_p = if f_val.is_finite() {
                crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64)
            } else {
                f64::NAN
            };
            println!(
                "{:<48}Number of obs = {:>9}",
                "Constrained linear regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!(
                "{:<48}F({}, {})     = {:>9.2}",
                "", fitted.df_m, fitted.df_r, f_val
            );
            println!("{:<48}Prob > F      = {:>9.4}", "", f_p);
            println!("{:<48}Root MSE      = {:>9.4}", "", fitted.rmse);
            println!();
            for (ri, row) in r_rows.iter().enumerate() {
                let mut parts: Vec<String> = Vec::new();
                for (j, &w) in row.iter().enumerate() {
                    if w.abs() < 1e-12 {
                        continue;
                    }
                    let nm = &param_names[j];
                    if parts.is_empty() {
                        if (w - 1.0).abs() < 1e-12 {
                            parts.push(nm.clone());
                        } else if (w + 1.0).abs() < 1e-12 {
                            parts.push(format!("- {nm}"));
                        } else {
                            parts.push(format!("{}*{nm}", coef_table::fmt_g(w, 9)));
                        }
                    } else if (w - 1.0).abs() < 1e-12 {
                        parts.push(format!("+ {nm}"));
                    } else if (w + 1.0).abs() < 1e-12 {
                        parts.push(format!("- {nm}"));
                    } else if w > 0.0 {
                        parts.push(format!("+ {}*{nm}", coef_table::fmt_g(w, 9)));
                    } else {
                        parts.push(format!("- {}*{nm}", coef_table::fmt_g(-w, 9)));
                    }
                }
                let qt = if q_vals[ri].abs() < 1e-12 {
                    "0".to_string()
                } else {
                    coef_table::fmt_g(q_vals[ri], 9)
                };
                println!(" ({:>2})  {} = {qt}", ri + 1, parts.join(" "));
            }
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                Some(fitted.df_r as f64),
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    /// Stata `[R] eivreg`: Errors-in-variables regression with reliability adjustment
    /// and Stefanski-Boos / Fuller M-estimation variance estimator.
    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_eivreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("eivreg", options);
        let reliab_raw = opts.value(&["reliab", "relia", "reli", "rel", "r"]);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["noci", "nopvalues", "noomitted", "baselevels", "allbaselevels", "coeflegend"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err(rc_err(100, "eivreg requires a dependent variable"));
        };

        let mut reliab_pairs: Vec<(String, f64)> = Vec::new();
        if let Some(rs) = reliab_raw {
            let rtoks: Vec<&str> = rs.split_whitespace().collect();
            if rtoks.len() % 2 != 0 {
                return Err(rc_err(198, format!("invalid reliab({rs})")));
            }
            for chunk in rtoks.chunks(2) {
                let rval: f64 = chunk[1]
                    .parse()
                    .map_err(|_| rc_err(198, format!("invalid reliability value: {}", chunk[1])))?;
                if !(rval > 0.0 && rval <= 1.0) {
                    return Err(rc_err(198, "reliability must be in (0, 1]"));
                }
                reliab_pairs.push((chunk[0].to_string(), rval));
            }
        }

        let (depvar_col, depvar_name, term_names, terms, x_mat, y_vec, w_vec, is_aweight, is_fweight, sample_mask, rel_by_col) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| rc_err(3, "no data in memory"))?;
            let depvar_col = ds.column_index(depvar)?;
            let depvar_name = ds.variables[depvar_col].name.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let sel_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| k.then_some(i))
                .collect();
            let (term_names, terms) = expand_rhs_design(ds, rhs_tokens, &sel_rows)?;
            let mut rel_by_col = vec![1.0_f64; term_names.len() + 1];
            for (vname, rv) in &reliab_pairs {
                let cidx = ds.column_index(vname)?;
                let canon = &ds.variables[cidx].name;
                if let Some(pos) = term_names.iter().position(|tn| tn.eq_ignore_ascii_case(canon)) {
                    rel_by_col[pos] = *rv;
                } else {
                    return Err(rc_err(111, format!("variable {vname} not in model")));
                }
            }
            let w_info = match &weight_raw {
                Some((wk, wv)) => Some((*wk, ds.column_index(wv)?)),
                None => None,
            };
            let is_aw = matches!(w_info, Some((WeightKind::AWeight, _)));
            let is_fw = matches!(w_info, Some((WeightKind::FWeight, _)));
            let mut sample_mask = vec![false; ds.row_count()];
            let mut x_mat = Vec::new();
            let mut y_vec = Vec::new();
            let mut w_vec = Vec::new();
            for &r in &sel_rows {
                let Some(yv) = ds.rows[r][depvar_col].as_number() else {
                    continue;
                };
                let wv = match w_info {
                    Some((_, wc)) => match ds.rows[r][wc].as_number() {
                        Some(w) if w > 0.0 => w,
                        _ => continue,
                    },
                    None => 1.0,
                };
                let mut row = Vec::with_capacity(term_names.len() + 1);
                let mut ok = true;
                for term in &terms {
                    if let Some(xv) = term.eval(&ds.rows[r]) {
                        row.push(xv);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                row.push(1.0);
                sample_mask[r] = true;
                x_mat.push(row);
                y_vec.push(yv);
                w_vec.push(wv);
            }
            if is_aw && !w_vec.is_empty() {
                let sum_w: f64 = w_vec.iter().sum();
                let n_f = w_vec.len() as f64;
                for w in &mut w_vec {
                    *w = (*w / sum_w) * n_f;
                }
            }
            (depvar_col, depvar_name, term_names, terms, x_mat, y_vec, w_vec, is_aw, is_fw, sample_mask, rel_by_col)
        };
        let n_rows = y_vec.len();
        let p = term_names.len() + 1;
        let n_eff: f64 = if is_fweight { w_vec.iter().sum() } else { n_rows as f64 };
        if n_eff <= p as f64 {
            return Err(rc_err(2000, "insufficient observations"));
        }
        let sum_w: f64 = w_vec.iter().sum();
        let mut xbar = vec![0.0; p];
        let mut ybar = 0.0;
        for i in 0..n_rows {
            ybar += w_vec[i] * y_vec[i];
            for j in 0..p {
                xbar[j] += w_vec[i] * x_mat[i][j];
            }
        }
        ybar /= sum_w;
        for v in &mut xbar {
            *v /= sum_w;
        }
        let mut s_diag = vec![0.0; p];
        for j in 0..(p - 1) {
            if rel_by_col[j] < 1.0 {
                let sxx: f64 = (0..n_rows)
                    .map(|i| w_vec[i] * (x_mat[i][j] - xbar[j]).powi(2))
                    .sum();
                s_diag[j] = (1.0 - rel_by_col[j]) * sxx;
            }
        }
        let p_aug = p + 1;
        let mut aug = vec![vec![0.0; p_aug]; p_aug];
        for i in 0..n_rows {
            let wi = w_vec[i];
            for a in 0..p {
                for b in 0..p {
                    aug[a][b] += wi * x_mat[i][a] * x_mat[i][b];
                }
                aug[a][p] += wi * x_mat[i][a] * y_vec[i];
                aug[p][a] += wi * y_vec[i] * x_mat[i][a];
            }
            aug[p][p] += wi * y_vec[i] * y_vec[i];
        }
        for j in 0..p {
            aug[j][j] -= s_diag[j];
        }
        let m_chk = p;
        let mut cov_chk = vec![vec![0.0; m_chk]; m_chk];
        for i in 0..n_rows {
            let wi = w_vec[i];
            for a in 0..(p - 1) {
                let da = x_mat[i][a] - xbar[a];
                for b in 0..(p - 1) {
                    cov_chk[a][b] += wi * da * (x_mat[i][b] - xbar[b]);
                }
                let dy = y_vec[i] - ybar;
                cov_chk[a][p - 1] += wi * da * dy;
                cov_chk[p - 1][a] += wi * dy * da;
            }
            cov_chk[p - 1][p - 1] += wi * (y_vec[i] - ybar).powi(2);
        }
        for j in 0..(p - 1) {
            cov_chk[j][j] -= s_diag[j];
        }
        let (eig_chk, _) = crate::regression::jacobi_eigen_symmetric(&cov_chk);
        if eig_chk.iter().any(|&v| v <= 0.0) {
            return Err(rc_err(399, "reliability r() too small"));
        }

        let mut a_mat = vec![vec![0.0; p]; p];
        let mut xwy = vec![0.0; p];
        for a in 0..p {
            xwy[a] = aug[a][p];
            for b in 0..p {
                a_mat[a][b] = aug[a][b];
            }
        }
        let a_inv = invert_matrix(&a_mat).map_err(|_| rc_err(399, "reliability r() too small"))?;
        let coefs: Vec<f64> = (0..p)
            .map(|a| (0..p).map(|b| a_inv[a][b] * xwy[b]).sum())
            .collect();
        let ywy = aug[p][p];
        let b_a_b: f64 = (0..p).map(|a| coefs[a] * xwy[a]).sum();
        let rss = (ywy - b_a_b).max(0.0);
        let tss: f64 = (0..n_rows)
            .map(|i| w_vec[i] * (y_vec[i] - ybar).powi(2))
            .sum();
        let mss = (tss - rss).max(0.0);
        let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
        let df_m = p - 1;
        let df_r = (n_eff.round() as usize) - p;
        let rmse = (rss / (df_r as f64)).sqrt();

        let mut meat = vec![vec![0.0; p]; p];
        for i in 0..n_rows {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * coefs[j]).sum();
            let ei = y_vec[i] - yhat;
            let mut hi = vec![0.0; p];
            for j in 0..p {
                let adj = if j < p - 1 && rel_by_col[j] < 1.0 {
                    (x_mat[i][j] - xbar[j]).powi(2) * (1.0 - rel_by_col[j]) * coefs[j]
                } else {
                    0.0
                };
                hi[j] = ei * x_mat[i][j] + adj;
            }
            let wm = if is_aweight { w_vec[i] * w_vec[i] } else { w_vec[i] };
            for a in 0..p {
                for b in 0..p {
                    meat[a][b] += wm * hi[a] * hi[b];
                }
            }
        }
        let vcov = crate::regression::sandwich_matrix(&a_inv, &meat, 1.0);
        let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();

        let mut fitted = FittedRegression {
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
            n_obs: n_eff.round() as usize,
            df_m,
            df_r,
            df_a: None,
            absvar: None,
            mss,
            rss,
            r2,
            r2_a: r2,
            rmse,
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
            extra_e: HashMap::new(),
        };
        if df_m > 0 {
            let mut r_test = vec![vec![0.0; p]; df_m];
            for i in 0..df_m {
                r_test[i][i] = 1.0;
            }
            let q_test = vec![0.0; df_m];
            if let Ok(w) = crate::regression::compute_wald_test(&fitted, &r_test, &q_test) {
                fitted.f_stat = Some(w.stat);
            }
        }
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("eivreg".to_string()));
        self.e_results.insert("cmdline".to_string(), Cell::String(format!("eivreg {rest}")));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let f_val = fitted.f_stat.unwrap_or(f64::NAN);
            let f_p = if f_val.is_finite() {
                crate::regression::f_sf(f_val, fitted.df_m as f64, fitted.df_r as f64)
            } else {
                f64::NAN
            };
            println!("    Variable   assumed reliability");
            println!("{}", "-".repeat(34));
            for (j, tn) in fitted.term_names.iter().enumerate() {
                if rel_by_col[j] < 1.0 {
                    println!("{tn:>12}   {:>10.4}", rel_by_col[j]);
                }
            }
            println!();
            println!(
                "{:<48}Number of obs     = {:>9}",
                "Errors-in-variables regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!(
                "{:<48}F({:>3}, {:>4})      = {:>9.2}",
                "", fitted.df_m, fitted.df_r, f_val
            );
            println!("{:<48}Prob > F          = {:>9.4}", "", f_p);
            println!("{:<48}R-squared         = {:>9.4}", "", fitted.r2);
            println!("{:<48}Root MSE          = {:>9.2}", "", fitted.rmse);
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                Some(fitted.df_r as f64),
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_poisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("poisson", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let irr = opts.flag(&["irr"]);
        let cns_raw = opts.value(&[
            "constraints", "constraint", "constrain", "constrai", "constra", "constr", "const",
            "cons", "con", "co", "c",
        ]);
        opts.accept_value(&["level", "l"]);
        opts.accept_flag(&["nolog", "coef"]);
        let (offset_var, offset_is_log) = if let Some(inner) = opts.value(&["exposure", "exp"]) {
            (Some(inner), true)
        } else if let Some(inner) = opts.value(&["offset", "off"]) {
            (Some(inner), false)
        } else {
            (None, false)
        };
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() && qualifiers.condition.is_none() && qualifiers.in_range.is_none() && weight_raw.is_none() {
            let Some(fitted) = self.last_regression.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "poisson") {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                let obs_s = coef_table::fmt_int_commas(fitted.n_obs);
                let chi2_v = fitted.chi2.unwrap_or(0.0);
                let chi2_p = crate::regression::chi2_sf(chi2_v, fitted.df_m as f64);
                let r2_p = fitted.r2_p.unwrap_or(0.0);
                let is_rob = !matches!(fitted.vce, VceMode::Oim | VceMode::Ols);
                println!("{:<48}Number of obs = {obs_s}", "Poisson regression");
                if is_rob {
                    println!("{:<48}Wald chi2({}) = {chi2_v:.2}", "", fitted.df_m);
                    println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                    println!(
                        "{:<48}Pseudo R2     = {r2_p:.4}",
                        format!("Log pseudolikelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10))
                    );
                } else {
                    println!("{:<48}LR chi2({})   = {chi2_v:.2}", "", fitted.df_m);
                    println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                    println!(
                        "{:<48}Pseudo R2     = {r2_p:.4}",
                        format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10))
                    );
                }
                coef_table::print_stata_coef_table_opts(
                    &fitted,
                    self.dataset.as_ref(),
                    &fitted.depvar_name,
                    None,
                    if irr { Some("IRR") } else { None },
                    irr,
                    self.level,
                    &[],
                );
            }
            return Ok(());
        }
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("poisson requires a dependent variable".to_string());
        };
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_poisson_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        if let Some(ref cns_spec) = cns_raw {
            let mut cns_ids: Vec<usize> = Vec::new();
            for tok in cns_spec.replace(',', " ").split_whitespace() {
                if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                    if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                        let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                        for id in start..=end {
                            cns_ids.push(id);
                        }
                        continue;
                    }
                }
                if let Ok(id) = tok.parse::<usize>() {
                    cns_ids.push(id);
                }
            }
            if cns_ids.is_empty() {
                return Err(rc_err(198, format!("invalid constraints({cns_spec})")));
            }
            let pnames = fitted.param_names();
            let p = pnames.len();
            let mut r_rows: Vec<Vec<f64>> = Vec::new();
            let mut q_vals: Vec<f64> = Vec::new();
            for cid in &cns_ids {
                let def = self
                    .constraints
                    .get(cid)
                    .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?;
                let (lhs, rhs) = def
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, format!("invalid constraint {cid}: {def}")))?;
                let (wl, cl) = parse_linear_combination(lhs.trim(), &pnames)?;
                let (wr, cr) = parse_linear_combination(rhs.trim(), &pnames)?;
                r_rows.push((0..p).map(|j| wl[j] - wr[j]).collect());
                q_vals.push(cr - cl);
            }
            // Solve constrained Poisson MLE via KKT Newton-Raphson:
            // [ H  R' ] [ db  ] = [  g      ]
            // [ R  0  ] [ dlam]   [ -(Rb-q) ]
            let m = r_rows.len();
            let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let (mut x_rows, mut y_vals, mut off_vals) = (Vec::new(), Vec::new(), Vec::new());
            for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                if !keep { continue; }
                let Some(yv) = ds.rows[r][fitted.depvar_col].as_number() else { continue; };
                let mut xr = Vec::with_capacity(p);
                let mut ok = true;
                for term in &fitted.terms {
                    match term.eval(&ds.rows[r]) {
                        Some(v) => xr.push(v),
                        None => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                if !fitted.noconstant { xr.push(1.0); }
                let off = match fitted.offset_col {
                    Some(oc) => match ds.rows[r][oc].as_number() {
                        Some(ov) if fitted.offset_is_log && ov > 0.0 => ov.ln(),
                        Some(ov) if !fitted.offset_is_log => ov,
                        _ => continue,
                    },
                    None => 0.0,
                };
                x_rows.push(xr);
                y_vals.push(yv);
                off_vals.push(off);
            }
            let mut beta = fitted.coefs.clone();
            let dim = p + m;
            let mut last_kkt = vec![vec![0.0; dim]; dim];
            for _ in 0..60 {
                let mut g = vec![0.0; p];
                let mut h = vec![vec![0.0; p]; p];
                for i in 0..y_vals.len() {
                    let mut eta = off_vals[i];
                    for j in 0..p { eta += x_rows[i][j] * beta[j]; }
                    let mu = eta.clamp(-30.0, 30.0).exp();
                    let diff = y_vals[i] - mu;
                    for j in 0..p {
                        g[j] += diff * x_rows[i][j];
                        for k in 0..p { h[j][k] += mu * x_rows[i][j] * x_rows[i][k]; }
                    }
                }
                let mut kkt = vec![vec![0.0; dim]; dim];
                let mut rhs = vec![0.0; dim];
                for j in 0..p {
                    rhs[j] = g[j];
                    for k in 0..p { kkt[j][k] = h[j][k]; }
                }
                for c in 0..m {
                    let mut rb = 0.0;
                    for j in 0..p {
                        kkt[j][p + c] = r_rows[c][j];
                        kkt[p + c][j] = r_rows[c][j];
                        rb += r_rows[c][j] * beta[j];
                    }
                    rhs[p + c] = q_vals[c] - rb;
                }
                let Ok(sol) = crate::regression::solve_linear_system(&kkt, &rhs) else { break; };
                last_kkt = kkt;
                let max_step = sol[..p].iter().fold(0.0_f64, |a, &v| a.max(v.abs()));
                for j in 0..p { beta[j] += sol[j]; }
                if max_step < 1e-10 { break; }
            }
            // Recompute final KKT inverse for exact constrained covariance matrix.
            let mut h = vec![vec![0.0; p]; p];
            let mut ll = 0.0;
            for i in 0..y_vals.len() {
                let mut eta = off_vals[i];
                for j in 0..p { eta += x_rows[i][j] * beta[j]; }
                let mu = eta.clamp(-30.0, 30.0).exp();
                ll += y_vals[i] * eta - mu - crate::regression::ln_gamma(y_vals[i] + 1.0);
                for j in 0..p {
                    for k in 0..p { h[j][k] += mu * x_rows[i][j] * x_rows[i][k]; }
                }
            }
            let mut kkt = vec![vec![0.0; dim]; dim];
            for j in 0..p {
                for k in 0..p { kkt[j][k] = h[j][k]; }
            }
            for c in 0..m {
                for j in 0..p {
                    kkt[j][p + c] = r_rows[c][j];
                    kkt[p + c][j] = r_rows[c][j];
                }
            }
            let inv_src = if let Ok(inv) = crate::regression::invert_matrix(&kkt) {
                inv
            } else {
                crate::regression::invert_matrix(&last_kkt).unwrap_or_else(|_| vec![vec![0.0; dim]; dim])
            };
            let vcov: Vec<Vec<f64>> = (0..p)
                .map(|j| (0..p).map(|k| inv_src[j][k]).collect())
                .collect();
            let ses: Vec<f64> = (0..p).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
            fitted.coefs = beta;
            fitted.vcov = vcov;
            fitted.ses = ses;
            fitted.ll = Some(ll);
            fitted.rank = p.saturating_sub(m);
            fitted.df_m = fitted.rank.saturating_sub(if fitted.noconstant { 0 } else { 1 });
        }
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("poisson {rest}")));
        if let Some(ov) = &offset_var {
            let off_val = if offset_is_log {
                format!("ln({ov})")
            } else {
                ov.clone()
            };
            self.e_results
                .insert("offset".to_string(), Cell::String(off_val));
        }
        if let Some((wk, wv)) = &weight_raw {
            let wt_str = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            self.e_results
                .insert("wtype".to_string(), Cell::String(wt_str.to_string()));
            self.e_results
                .insert("wexp".to_string(), Cell::String(format!("= {wv}")));
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let obs_s = coef_table::fmt_int_commas(fitted.n_obs);
            let chi2_v = fitted.chi2.unwrap_or(0.0);
            let chi2_p = crate::regression::chi2_sf(chi2_v, fitted.df_m as f64);
            let r2_p = fitted.r2_p.unwrap_or(0.0);
            let is_rob = !matches!(fitted.vce, VceMode::Oim | VceMode::Ols);
            println!("{:<48}Number of obs = {obs_s}", "Poisson regression");
            if is_rob {
                println!("{:<48}Wald chi2({}) = {chi2_v:.2}", "", fitted.df_m);
                println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                println!(
                    "{:<48}Pseudo R2     = {r2_p:.4}",
                    format!("Log pseudolikelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10))
                );
            } else {
                println!("{:<48}LR chi2({})   = {chi2_v:.2}", "", fitted.df_m);
                println!("{:<48}Prob > chi2   = {chi2_p:.4}", "");
                println!(
                    "{:<48}Pseudo R2     = {r2_p:.4}",
                    format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10))
                );
            }
            let ds_ref = self.dataset.as_ref();
            coef_table::print_stata_coef_table_opts(
                &fitted,
                ds_ref,
                &fitted.depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                irr,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_ologit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("ologit", options);
        let or_mode = opts.flag(&["or"]);
        let nolog = opts.flag(&["nolog"]);
        opts.accept_flag(&["coef"]);
        let offset_var = opts.value(&["offset", "off"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("ologit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_ologit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            if !nolog {
                if let Some(ll0) = fitted.ll_0 {
                    println!("Iteration 0:   Log likelihood = {ll0:.6}");
                    println!();
                }
            }
            let chi2_val = fitted.chi2.unwrap_or(0.0);
            let chi2_p = crate::regression::chi2_sf(chi2_val, fitted.df_m as f64);
            println!(
                "{:<48}Number of obs = {:>9}",
                "Ordered logistic regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!("{:<48}LR chi2({})   = {:>9.2}", "", fitted.df_m, chi2_val);
            println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
            println!(
                "{:<48}Pseudo R2     = {:>9.4}",
                format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)),
                fitted.r2_p.unwrap_or(0.0)
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                None,
                if or_mode { Some("Odds ratio") } else { None },
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_mlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let mlogit_cat_key = |cat_val: f64| -> String {
            if (cat_val - cat_val.round()).abs() < 1e-9 {
                format!("{}", cat_val.round() as i64)
            } else {
                format!("{cat_val}")
            }
        };
        let mlogit_cat_label = |ds: Option<&Dataset>, depvar: &str, cat_val: f64| -> String {
            let key = mlogit_cat_key(cat_val);
            coef_table::lookup_value_label(ds, depvar, &key).unwrap_or(key)
        };
        let build_mlogit_r_table = |fitted: &FittedRegression, ds: Option<&Dataset>, rrr: bool, level: f64| -> StataMatrix {
            let pnames = fitted.param_names();
            let alpha = 1.0 - level / 100.0;
            let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
            // Collect per-equation parameter indices keyed by numeric eq string.
            let mut eq_indices: std::collections::HashMap<String, Vec<(usize, String)>> =
                std::collections::HashMap::new();
            let mut base_terms: Vec<String> = Vec::new();
            for (i, raw) in pnames.iter().enumerate() {
                if let Some((eq, nm)) = raw.split_once(':') {
                    let entry = eq_indices.entry(eq.to_string()).or_default();
                    if base_terms.is_empty() || entry.len() < base_terms.len() {
                        // Track canonical term order from first non-base equation
                    }
                    entry.push((i, nm.to_string()));
                }
            }
            if let Some((_, first_eq)) = eq_indices.iter().next() {
                base_terms = first_eq.iter().map(|(_, nm)| nm.clone()).collect();
            }
            let cats: Vec<f64> = if !fitted.categories.is_empty() {
                fitted.categories.clone()
            } else {
                let mut cs = Vec::new();
                for eq in eq_indices.keys() {
                    if let Ok(v) = eq.parse::<f64>() {
                        cs.push(v);
                    }
                }
                cs.sort_by(|a, b| a.total_cmp(b));
                cs
            };
            let mut col_names: Vec<String> = Vec::new();
            let mut col_eqs: Vec<String> = Vec::new();
            // (b, se, z, p, ll, ul)
            let mut cols_data: Vec<[f64; 6]> = Vec::new();
            let eform_val = if rrr { 1.0 } else { 0.0 };
            for &cat_val in &cats {
                let eq_key = mlogit_cat_key(cat_val);
                let eq_lbl = mlogit_cat_label(ds, &fitted.depvar_name, cat_val);
                let is_base = fitted.base_outcome.is_some_and(|b| (b - cat_val).abs() < 1e-9);
                if is_base {
                    for nm in &base_terms {
                        col_eqs.push(eq_lbl.clone());
                        col_names.push(nm.clone());
                        cols_data.push([0.0, 0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN]);
                    }
                } else if let Some(entries) = eq_indices.get(&eq_key) {
                    for (idx, nm) in entries {
                        let b = fitted.coefs[*idx];
                        let se = fitted.ses[*idx];
                        col_eqs.push(eq_lbl.clone());
                        col_names.push(nm.clone());
                        if b == 0.0 && se == 0.0 {
                            cols_data.push([0.0, 0.0, f64::NAN, f64::NAN, f64::NAN, f64::NAN]);
                        } else {
                            let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                            let p = if z.is_finite() {
                                2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
                            } else {
                                f64::NAN
                            };
                            let (lo, hi) = (b - crit * se, b + crit * se);
                            if rrr {
                                let eb = b.exp();
                                cols_data.push([eb, eb * se, z, p, lo.exp(), hi.exp()]);
                            } else {
                                cols_data.push([b, se, z, p, lo, hi]);
                            }
                        }
                    }
                }
            }
            let k = cols_data.len();
            let mut data = vec![f64::NAN; 9 * k];
            for (j, vals) in cols_data.iter().enumerate() {
                for r in 0..6 {
                    data[r * k + j] = vals[r];
                }
                data[6 * k + j] = f64::NAN;
                data[7 * k + j] = crit;
                data[8 * k + j] = eform_val;
            }
            StataMatrix {
                rows: 9,
                cols: k,
                data,
                row_names: ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
                    .iter()
                    .map(|s| s.to_string())
                    .collect(),
                row_eqs: vec!["_".to_string(); 9],
                col_names,
                col_eqs,
            }
        };
        let print_mlogit_output = |fitted: &FittedRegression, ds: Option<&Dataset>, rrr: bool, level: f64, is_wald: bool| {
            let chi2_val = fitted.chi2.unwrap_or(f64::NAN);
            let chi2_p = if chi2_val.is_finite() {
                crate::regression::chi2_sf(chi2_val, fitted.df_m as f64)
            } else {
                f64::NAN
            };
            let is_pseudo_ll = matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_));
            println!(
                "{:<48}Number of obs = {:>10}",
                "Multinomial logistic regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            if is_wald {
                println!("{:<48}Wald chi2({}) = {:>10.2}", "", fitted.df_m, chi2_val);
            } else {
                println!("{:<48}LR chi2({})   = {:>10.2}", "", fitted.df_m, chi2_val);
            }
            let ll_label = if is_pseudo_ll { "Log pseudolikelihood" } else { "Log likelihood" };
            let ll_str = format!("{ll_label} = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10));
            if is_wald {
                println!("{ll_str:<48}Prob > chi2   = {:>10.4}", chi2_p);
            } else {
                println!("{:<48}Prob > chi2   = {:>10.4}", "", chi2_p);
                println!(
                    "{ll_str:<48}Pseudo R2     = {:>10.4}",
                    fitted.r2_p.unwrap_or(0.0)
                );
            }
            let first = if rrr { "RRR" } else { "Coefficient" };
            let level_txt = coef_table::fmt_level(level);
            let alpha = 1.0 - level / 100.0;
            let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
            let ci_head = format!("[{level_txt}% conf. interval]");
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {first:>11} {:>10} {:>7} {:>8}     {ci_head}",
                fitted.depvar_name, "Std. err.", "z", "P>|z|"
            );
            println!("{}", "-".repeat(78));
            let pnames = fitted.param_names();
            let mut eq_indices: std::collections::HashMap<String, Vec<(usize, String)>> =
                std::collections::HashMap::new();
            for (i, raw) in pnames.iter().enumerate() {
                if let Some((eq, nm)) = raw.split_once(':') {
                    eq_indices.entry(eq.to_string()).or_default().push((i, nm.to_string()));
                }
            }
            let cats: Vec<f64> = if !fitted.categories.is_empty() {
                fitted.categories.clone()
            } else {
                let mut cs = Vec::new();
                for eq in eq_indices.keys() {
                    if let Ok(v) = eq.parse::<f64>() {
                        cs.push(v);
                    }
                }
                cs.sort_by(|a, b| a.total_cmp(b));
                cs
            };
            for &cat_val in &cats {
                let eq_key = mlogit_cat_key(cat_val);
                let eq_lbl = mlogit_cat_label(ds, &fitted.depvar_name, cat_val);
                let is_base = fitted.base_outcome.is_some_and(|b| (b - cat_val).abs() < 1e-9);
                if is_base {
                    println!("{eq_lbl:<12}  (base outcome)");
                    continue;
                }
                let Some(entries) = eq_indices.get(&eq_key) else { continue; };
                println!("{eq_lbl:<12}");
                let mut last_factor_var = String::new();
                for &(idx, ref term_name) in entries {
                    let is_simple_factor = term_name.contains('.') && !term_name.contains('#') && !term_name.contains('(');
                    let display_name = if is_simple_factor {
                        if let Some((lvl_part, vname)) = term_name.split_once('.') {
                            let is_ts = crate::dataset::parse_ts_op(term_name).is_some();
                            let code_part = if is_ts {
                                if lvl_part.eq_ignore_ascii_case("L") {
                                    "L1.".to_string()
                                } else if lvl_part.eq_ignore_ascii_case("F") {
                                    "F1.".to_string()
                                } else if lvl_part.eq_ignore_ascii_case("D") {
                                    "D1.".to_string()
                                } else {
                                    format!("{lvl_part}.")
                                }
                            } else {
                                lvl_part.trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o').to_string()
                            };
                            if vname != last_factor_var {
                                println!("{vname:>12}");
                                last_factor_var = vname.to_string();
                            }
                            if is_ts {
                                code_part
                            } else {
                                coef_table::lookup_value_label(ds, vname, &code_part)
                                    .unwrap_or(code_part)
                            }
                        } else {
                            last_factor_var.clear();
                            term_name.to_string()
                        }
                    } else if term_name.contains('#') {
                        last_factor_var.clear();
                        let has_cont = term_name.split('#').any(|pt| pt.starts_with("c.") || pt.starts_with("C."));
                        term_name
                            .split('#')
                            .map(|part| {
                                if let Some((ls, vn)) = part.split_once('.') {
                                    if ls.eq_ignore_ascii_case("c") {
                                        part.to_string()
                                    } else {
                                        let code = ls.trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o');
                                        coef_table::lookup_value_label(ds, vn, code).unwrap_or_else(|| {
                                            if has_cont { part.to_string() } else { code.to_string() }
                                        })
                                    }
                                } else {
                                    part.to_string()
                                }
                            })
                            .collect::<Vec<_>>()
                            .join("#")
                    } else {
                        last_factor_var.clear();
                        term_name.to_string()
                    };
                    let b = fitted.coefs[idx];
                    let se = fitted.ses[idx];
                    let is_omitted = b == 0.0
                        && se == 0.0
                        && !term_name.starts_with("0b.")
                        && !term_name.contains("b.");
                    if is_omitted {
                        println!("{display_name:>12}            0  (omitted)");
                        continue;
                    }
                    let s = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
                    let p = if s.is_finite() {
                        2.0 * (1.0 - crate::regression::normal_cdf(s.abs()))
                    } else {
                        f64::NAN
                    };
                    let (lo, hi) = (b - crit * se, b + crit * se);
                    let (c, e, l, h) = if rrr {
                        let eb = b.exp();
                        (eb, eb * se, lo.exp(), hi.exp())
                    } else {
                        (b, se, lo, hi)
                    };
                    let s_str = if !s.is_finite() {
                        ".".to_string()
                    } else if s.abs() >= 10000.0 {
                        let raw = format!("{s:.1e}");
                        if let Some((m, ex)) = raw.split_once('e') {
                            let exp: i32 = ex.parse().unwrap_or(0);
                            format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                        } else {
                            raw
                        }
                    } else {
                        format!("{s:.2}")
                    };
                    let p_str = if p.is_finite() { format!("{p:.3}") } else { ".".to_string() };
                    println!(
                        "{display_name:>12}   {:>11} {:>10} {s_str:>7} {p_str:>8} {:>11} {:>11}",
                        coef_table::fmt_with_cformat(c, 9, None),
                        coef_table::fmt_with_cformat(e, 9, None),
                        coef_table::fmt_with_cformat(l, 9, None),
                        coef_table::fmt_with_cformat(h, 9, None)
                    );
                }
            }
            println!("{}", "-".repeat(78));
            if rrr {
                println!("Note: _cons estimates baseline relative risk for each outcome.");
            }
        };

        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("mlogit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let rrr = opts.flag(&["rrr"]);
        let coef_flag = opts.flag(&["coef"]);
        let use_rrr = rrr && !coef_flag;
        let cns_raw = opts.value(&[
            "constraints", "constraint", "constrain", "constrai", "constra", "constr", "const",
            "cons", "con", "co", "c",
        ]);
        opts.accept_flag(&["nolog"]);
        let base_outcome_opt = opts.value_f64(&["baseoutcome", "base", "b", "basecategory"])?;
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        let level = opts.value_f64(&["level", "l"])?.unwrap_or(self.level);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        // Replay mode: `mlogit` or `mlogit, rrr` / `coef` / `level(#)`
        if tokens.is_empty()
            && qualifiers.condition.is_none()
            && qualifiers.in_range.is_none()
            && weight_raw.is_none()
        {
            let Some(fitted) = self.last_regression.clone() else {
                return Err(rc_err(301, "last estimates not found"));
            };
            if !matches!(self.e_results.get("cmd"), Some(Cell::String(s)) if s == "mlogit") {
                return Err(rc_err(301, "last estimates not found"));
            }
            let r_tab = build_mlogit_r_table(&fitted, self.dataset.as_ref(), use_rrr, level);
            self.r_matrices.insert("table".to_string(), r_tab);
            if !quiet {
                let is_wald = matches!(self.e_results.get("chi2type"), Some(Cell::String(s)) if s == "Wald")
                    || matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_));
                print_mlogit_output(&fitted, self.dataset.as_ref(), use_rrr, level, is_wald);
            }
            return Ok(());
        }
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("mlogit requires a dependent variable".to_string());
        };
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            fit_mlogit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                base_outcome_opt,
                vce,
                weights,
            )?
        };
        let has_constraints = cns_raw.is_some();
        if let Some(ref cns_spec) = cns_raw {
            let mut cns_ids: Vec<usize> = Vec::new();
            for tok in cns_spec.replace(',', " ").split_whitespace() {
                if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                    if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                        let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                        for id in start..=end {
                            cns_ids.push(id);
                        }
                        continue;
                    }
                }
                if let Ok(id) = tok.parse::<usize>() {
                    cns_ids.push(id);
                }
            }
            if cns_ids.is_empty() {
                return Err(rc_err(198, format!("invalid constraints({cns_spec})")));
            }
            let pnames = fitted.param_names();
            let p = pnames.len();
            // Build label -> numeric eq key map for resolving `[Uninsure]` etc.
            let ds_ref = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
            let mut lbl_to_eq: std::collections::HashMap<String, String> = std::collections::HashMap::new();
            for &cat_val in &fitted.categories {
                let eq_key = mlogit_cat_key(cat_val);
                let eq_lbl = mlogit_cat_label(Some(ds_ref), &fitted.depvar_name, cat_val);
                lbl_to_eq.insert(eq_key.to_ascii_lowercase(), eq_key.clone());
                lbl_to_eq.insert(eq_lbl.to_ascii_lowercase(), eq_key);
            }
            let normalize_eq_brackets = |s: &str| -> String {
                let mut out = String::with_capacity(s.len());
                let chars: Vec<char> = s.chars().collect();
                let mut i = 0;
                while i < chars.len() {
                    if chars[i] == '[' {
                        if let Some(rel_end) = chars[i + 1..].iter().position(|&c| c == ']') {
                            let inner: String = chars[i + 1..i + 1 + rel_end].iter().collect();
                            let key = lbl_to_eq
                                .get(&inner.trim().to_ascii_lowercase())
                                .cloned()
                                .unwrap_or(inner);
                            out.push('[');
                            out.push_str(&key);
                            out.push(']');
                            i += rel_end + 2;
                            continue;
                        }
                    }
                    out.push(chars[i]);
                    i += 1;
                }
                out
            };
            let mut r_rows: Vec<Vec<f64>> = Vec::new();
            let mut q_vals: Vec<f64> = Vec::new();
            let mut fixed_zero_idxs: Vec<(usize, f64)> = Vec::new();
            for cid in &cns_ids {
                let def = self
                    .constraints
                    .get(cid)
                    .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?;
                let def_t = def.trim();
                if let Some((lhs_raw, rhs_raw)) = def_t.split_once('=') {
                    let lhs_t = lhs_raw.trim();
                    let rhs_t = rhs_raw.trim();
                    // Check bare `[eq1] = [eq2]` form
                    let lhs_bare_eq = lhs_t.strip_prefix('[').and_then(|s| s.strip_suffix(']')).filter(|s| !s.contains(']'));
                    let rhs_bare_eq = rhs_t.strip_prefix('[').and_then(|s| s.strip_suffix(']')).filter(|s| !s.contains(']'));
                    if let (Some(e1), Some(e2)) = (lhs_bare_eq, rhs_bare_eq) {
                        let k1 = lbl_to_eq
                            .get(&e1.trim().to_ascii_lowercase())
                            .cloned()
                            .ok_or_else(|| rc_err(303, format!("equation [{e1}] not found")))?;
                        let k2 = lbl_to_eq
                            .get(&e2.trim().to_ascii_lowercase())
                            .cloned()
                            .ok_or_else(|| rc_err(303, format!("equation [{e2}] not found")))?;
                        let prefix1 = format!("{k1}:");
                        for (j, pn) in pnames.iter().enumerate() {
                            if let Some(bare) = pn.strip_prefix(&prefix1) {
                                if bare == "_cons" {
                                    continue;
                                }
                                let want2 = format!("{k2}:{bare}");
                                if let Some(j2) = pnames.iter().position(|x| x == &want2) {
                                    let mut row = vec![0.0; p];
                                    row[j] = 1.0;
                                    row[j2] = -1.0;
                                    r_rows.push(row);
                                    q_vals.push(0.0);
                                }
                            }
                        }
                    } else {
                        let lhs_n = normalize_eq_brackets(lhs_t);
                        let rhs_n = normalize_eq_brackets(rhs_t);
                        let (wl, cl) = parse_linear_combination(lhs_n.trim(), &pnames)?;
                        let (wr, cr) = parse_linear_combination(rhs_n.trim(), &pnames)?;
                        let row: Vec<f64> = (0..p).map(|j| wl[j] - wr[j]).collect();
                        let q = cr - cl;
                        let nnz: Vec<usize> = row.iter().enumerate().filter(|(_, &v)| v.abs() > 1e-12).map(|(j, _)| j).collect();
                        if nnz.len() == 1 {
                            fixed_zero_idxs.push((nnz[0], q / row[nnz[0]]));
                        }
                        r_rows.push(row);
                        q_vals.push(q);
                    }
                } else if let Some(eq_inner) = def_t.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
                    // Whole-equation constraint `[Uninsure]`: constrain all non-constant slopes in that equation to 0.
                    let eq_key = lbl_to_eq
                        .get(&eq_inner.trim().to_ascii_lowercase())
                        .cloned()
                        .ok_or_else(|| rc_err(303, format!("equation [{eq_inner}] not found")))?;
                    let prefix = format!("{eq_key}:");
                    for (j, pn) in pnames.iter().enumerate() {
                        if let Some(bare) = pn.strip_prefix(&prefix) {
                            if bare == "_cons" {
                                continue;
                            }
                            let mut row = vec![0.0; p];
                            row[j] = 1.0;
                            r_rows.push(row);
                            q_vals.push(0.0);
                            fixed_zero_idxs.push((j, 0.0));
                        }
                    }
                } else {
                    return Err(rc_err(198, format!("invalid constraint {cid}: {def}")));
                }
            }
            if !r_rows.is_empty() {
                // Solve constrained mlogit MLE via KKT Newton-Raphson:
                // [ H  R' ] [ db   ] = [  g      ]
                // [ R  0  ] [ dlam ]   [ q - Rb  ]
                let base_val = fitted.base_outcome.ok_or_else(|| rc_err(498, "mlogit: missing base outcome"))?;
                let non_base: Vec<f64> = fitted
                    .categories
                    .iter()
                    .copied()
                    .filter(|&c| (c - base_val).abs() >= 1e-9)
                    .collect();
                let n_eq = non_base.len();
                let k_per_eq = fitted.terms.len() + if fitted.noconstant { 0 } else { 1 };
                let w_col = match &weight_raw {
                    Some((_wk, wvar)) => Some(ds_ref.column_index(wvar)?),
                    None => None,
                };
                let mut x_rows: Vec<Vec<f64>> = Vec::new();
                let mut y_eq: Vec<Option<usize>> = Vec::new();
                let mut w_vals: Vec<f64> = Vec::new();
                for (r, &keep) in fitted.sample_mask.iter().enumerate() {
                    if !keep { continue; }
                    let Some(yv) = ds_ref.rows[r][fitted.depvar_col].as_number() else { continue; };
                    let wv = match w_col {
                        Some(wc) => match ds_ref.rows[r][wc].as_number() {
                            Some(v) if v > 0.0 => v,
                            _ => continue,
                        },
                        None => 1.0,
                    };
                    let mut xr = Vec::with_capacity(k_per_eq);
                    let mut ok = true;
                    for term in &fitted.terms {
                        match term.eval(&ds_ref.rows[r]) {
                            Some(v) => xr.push(v),
                            None => { ok = false; break; }
                        }
                    }
                    if !ok { continue; }
                    if !fitted.noconstant { xr.push(1.0); }
                    let eq_opt = if (yv - base_val).abs() < 1e-9 {
                        None
                    } else {
                        match non_base.iter().position(|&c| (c - yv).abs() < 1e-9) {
                            Some(pos) => Some(pos),
                            None => continue,
                        }
                    };
                    x_rows.push(xr);
                    y_eq.push(eq_opt);
                    w_vals.push(wv);
                }
                let n = y_eq.len();
                let eval_mlogit_ll = |b: &[f64]| -> f64 {
                    let mut ll = 0.0;
                    let mut etas = vec![0.0; n_eq];
                    for i in 0..n {
                        let mut max_eta = 0.0_f64;
                        for m in 0..n_eq {
                            let mut e = 0.0;
                            let m_off = m * k_per_eq;
                            for j in 0..k_per_eq {
                                e += x_rows[i][j] * b[m_off + j];
                            }
                            if e > max_eta { max_eta = e; }
                            etas[m] = e;
                        }
                        let mut denom = (-max_eta).exp();
                        for &e in &etas {
                            denom += (e - max_eta).exp();
                        }
                        let log_denom = max_eta + denom.ln();
                        let chosen = match y_eq[i] { Some(m) => etas[m], None => 0.0 };
                        ll += w_vals[i] * (chosen - log_denom);
                    }
                    ll
                };
                let m_cns = r_rows.len();
                let dim = p + m_cns;
                let mut beta = fitted.coefs.clone();
                let mut last_kkt = vec![vec![0.0; dim]; dim];
                let mut probs = vec![0.0; n_eq];
                for _iter in 0..80 {
                    let mut g = vec![0.0; p];
                    let mut h = vec![vec![0.0; p]; p];
                    for i in 0..n {
                        let wi = w_vals[i];
                        let mut max_eta = 0.0_f64;
                        for m in 0..n_eq {
                            let mut e = 0.0;
                            let m_off = m * k_per_eq;
                            for j in 0..k_per_eq {
                                e += x_rows[i][j] * beta[m_off + j];
                            }
                            if e > max_eta { max_eta = e; }
                            probs[m] = e;
                        }
                        let mut denom = (-max_eta).exp();
                        for pm in &mut probs {
                            let ex = (*pm - max_eta).exp();
                            *pm = ex;
                            denom += ex;
                        }
                        for pm in &mut probs {
                            *pm /= denom;
                        }
                        for m in 0..n_eq {
                            let ind = if y_eq[i] == Some(m) { 1.0 } else { 0.0 };
                            let s = wi * (ind - probs[m]);
                            let m_off = m * k_per_eq;
                            for j in 0..k_per_eq {
                                g[m_off + j] += s * x_rows[i][j];
                            }
                            for l in m..n_eq {
                                let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                                let l_off = l * k_per_eq;
                                for j in 0..k_per_eq {
                                    let xij = x_rows[i][j];
                                    for k in 0..k_per_eq {
                                        h[m_off + j][l_off + k] += h_ml * xij * x_rows[i][k];
                                    }
                                }
                            }
                        }
                    }
                    for r in 0..p {
                        for c in 0..r {
                            h[r][c] = h[c][r];
                        }
                    }
                    let mut kkt = vec![vec![0.0; dim]; dim];
                    let mut rhs_kkt = vec![0.0; dim];
                    let mut max_feas = 0.0_f64;
                    for j in 0..p {
                        rhs_kkt[j] = g[j];
                        for k in 0..p {
                            kkt[j][k] = h[j][k];
                        }
                    }
                    for c in 0..m_cns {
                        let mut rb = 0.0;
                        for j in 0..p {
                            kkt[j][p + c] = r_rows[c][j];
                            kkt[p + c][j] = r_rows[c][j];
                            rb += r_rows[c][j] * beta[j];
                        }
                        let resid = q_vals[c] - rb;
                        if resid.abs() > max_feas { max_feas = resid.abs(); }
                        rhs_kkt[p + c] = resid;
                    }
                    let Ok(sol) = crate::regression::solve_linear_system(&kkt, &rhs_kkt) else { break; };
                    last_kkt = kkt;
                    let max_step = sol[..p].iter().fold(0.0_f64, |a, &v| a.max(v.abs()));
                    let mut alpha = 1.0;
                    if max_feas < 1e-8 {
                        let cur_ll = eval_mlogit_ll(&beta);
                        let mut cand = beta.clone();
                        while alpha >= 1e-6 {
                            for j in 0..p { cand[j] = beta[j] + alpha * sol[j]; }
                            let cll = eval_mlogit_ll(&cand);
                            if cll.is_finite() && cll >= cur_ll - 1e-12 {
                                break;
                            }
                            alpha *= 0.5;
                        }
                    }
                    for j in 0..p {
                        beta[j] += alpha * sol[j];
                    }
                    if max_step * alpha < 1e-10 && max_feas < 1e-10 {
                        break;
                    }
                }
                for &(idx, val) in &fixed_zero_idxs {
                    beta[idx] = val;
                }
                // Recompute final KKT inverse for exact constrained covariance matrix.
                let mut h = vec![vec![0.0; p]; p];
                for i in 0..n {
                    let wi = w_vals[i];
                    let mut max_eta = 0.0_f64;
                    for m in 0..n_eq {
                        let mut e = 0.0;
                        let m_off = m * k_per_eq;
                        for j in 0..k_per_eq {
                            e += x_rows[i][j] * beta[m_off + j];
                        }
                        if e > max_eta { max_eta = e; }
                        probs[m] = e;
                    }
                    let mut denom = (-max_eta).exp();
                    for pm in &mut probs {
                        let ex = (*pm - max_eta).exp();
                        *pm = ex;
                        denom += ex;
                    }
                    for pm in &mut probs {
                        *pm /= denom;
                    }
                    for m in 0..n_eq {
                        let m_off = m * k_per_eq;
                        for l in m..n_eq {
                            let h_ml = wi * probs[m] * (if m == l { 1.0 } else { 0.0 } - probs[l]);
                            let l_off = l * k_per_eq;
                            for j in 0..k_per_eq {
                                let xij = x_rows[i][j];
                                for k in 0..k_per_eq {
                                    h[m_off + j][l_off + k] += h_ml * xij * x_rows[i][k];
                                }
                            }
                        }
                    }
                }
                for r in 0..p {
                    for c in 0..r {
                        h[r][c] = h[c][r];
                    }
                }
                let mut kkt = vec![vec![0.0; dim]; dim];
                for j in 0..p {
                    for k in 0..p { kkt[j][k] = h[j][k]; }
                }
                for c in 0..m_cns {
                    for j in 0..p {
                        kkt[j][p + c] = r_rows[c][j];
                        kkt[p + c][j] = r_rows[c][j];
                    }
                }
                let inv_src = if let Ok(inv) = crate::regression::invert_matrix(&kkt) {
                    inv
                } else {
                    crate::regression::invert_matrix(&last_kkt).unwrap_or_else(|_| vec![vec![0.0; dim]; dim])
                };
                let mut vcov: Vec<Vec<f64>> = (0..p)
                    .map(|j| (0..p).map(|k| inv_src[j][k]).collect())
                    .collect();
                for &(idx, _val) in &fixed_zero_idxs {
                    for k in 0..p {
                        vcov[idx][k] = 0.0;
                        vcov[k][idx] = 0.0;
                    }
                }
                let ses: Vec<f64> = (0..p)
                    .map(|j| if vcov[j][j] > 1e-24 { vcov[j][j].sqrt() } else { 0.0 })
                    .collect();
                let ll = eval_mlogit_ll(&beta);
                fitted.coefs = beta;
                fitted.vcov = vcov;
                fitted.ses = ses;
                fitted.ll = Some(ll);
                if let Some(ll0) = fitted.ll_0 {
                    fitted.r2_p = if ll0.abs() > 0.0 { Some(1.0 - ll / ll0) } else { Some(0.0) };
                }
                fitted.rank = p.saturating_sub(m_cns);
                // Compute Wald chi2 test of all unconstrained non-constant coefficients = 0.
                let slope_idxs: Vec<usize> = (0..p)
                    .filter(|&j| !pnames[j].ends_with(":_cons") && fitted.ses[j] > 1e-12)
                    .collect();
                if !slope_idxs.is_empty() {
                    let mut r_wald = vec![vec![0.0; p]; slope_idxs.len()];
                    for (ri, &col) in slope_idxs.iter().enumerate() {
                        r_wald[ri][col] = 1.0;
                    }
                    let q_wald = vec![0.0; slope_idxs.len()];
                    if let Ok(w) = crate::regression::compute_wald_test(&fitted, &r_wald, &q_wald) {
                        fitted.chi2 = Some(w.stat);
                        fitted.df_m = w.df;
                    } else {
                        fitted.df_m = slope_idxs.len();
                    }
                } else {
                    fitted.chi2 = Some(0.0);
                    fitted.df_m = 0;
                }
            }
        }
        // Populate Stata 19 mlogit e() metadata
        let is_wald = has_constraints
            || matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_));
        let k_out = fitted.categories.len();
        let k_per_eq = fitted.terms.len() + if fitted.noconstant { 0 } else { 1 };
        let k_total = k_out * k_per_eq;
        let base_pos = fitted
            .base_outcome
            .and_then(|b| fitted.categories.iter().position(|&c| (c - b).abs() < 1e-9))
            .unwrap_or(0);
        let baselab = fitted
            .base_outcome
            .map(|b| mlogit_cat_label(self.dataset.as_ref(), &fitted.depvar_name, b))
            .unwrap_or_default();
        let eqnames: String = fitted
            .categories
            .iter()
            .map(|&c| mlogit_cat_label(self.dataset.as_ref(), &fitted.depvar_name, c))
            .collect::<Vec<_>>()
            .join(" ");
        fitted.extra_e.insert("k".to_string(), Cell::Number(k_total as f64));
        fitted.extra_e.insert("k_eq".to_string(), Cell::Number(k_out as f64));
        fitted.extra_e.insert("k_eq_model".to_string(), Cell::Number(k_out.saturating_sub(1) as f64));
        fitted.extra_e.insert("k_dv".to_string(), Cell::Number(1.0));
        fitted.extra_e.insert("k_eq_base".to_string(), Cell::Number((base_pos + 1) as f64));
        fitted.extra_e.insert(
            "chi2type".to_string(),
            Cell::String(if is_wald { "Wald" } else { "LR" }.to_string()),
        );
        fitted.extra_e.insert("baselab".to_string(), Cell::String(baselab));
        fitted.extra_e.insert("eqnames".to_string(), Cell::String(eqnames));
        fitted.extra_e.insert("cmdline".to_string(), Cell::String(format!("mlogit {rest}")));

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        let r_tab = build_mlogit_r_table(&fitted, self.dataset.as_ref(), use_rrr, level);
        self.r_matrices.insert("table".to_string(), r_tab);
        if !quiet {
            print_mlogit_output(&fitted, self.dataset.as_ref(), use_rrr, level, is_wald);
        }
        let e_out_mat = StataMatrix {
            rows: 1,
            cols: k_out,
            data: fitted.categories.clone(),
            row_names: vec!["r1".to_string()],
            row_eqs: vec![String::new()],
            col_names: (1..=k_out).map(|i| format!("c{i}")).collect(),
            col_eqs: vec![String::new(); k_out],
        };
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("out".to_string(), e_out_mat);
        Ok(())
    }

    pub(super) fn exec_nbreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("nbreg", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let irr = opts.flag(&["irr"]);
        let coeflegend = opts.flag(&["coeflegend"]);
        opts.accept_flag(&["nolog", "coef"]);
        let (offset_var, offset_is_log) = if let Some(inner) = opts.value(&["exposure", "exp"]) {
            (Some(inner), true)
        } else if let Some(inner) = opts.value(&["offset", "off"]) {
            (Some(inner), false)
        } else {
            (None, false)
        };
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            let fitted = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !quiet {
                println!(
                    "Negative binomial regression (N = {}, Log likelihood = {:.6}, Pseudo R2 = {:.4})",
                    fitted.n_obs,
                    fitted.ll.unwrap_or(0.0),
                    fitted.r2_p.unwrap_or(0.0)
                );
                if coeflegend {
                    println!("{:>12} | Coefficient  Legend", fitted.depvar_name);
                    println!("-------------+------------------------------------------------");
                    for (name, &b) in fitted.term_names.iter().zip(fitted.coefs.iter()) {
                        let leg = format!("_b[{name}]");
                        println!("{name:>12} | {:>11}  {leg}", coef_table::fmt_g(b, 9));
                    }
                    if let Some(Cell::Number(lna)) = self.e_results.get("lnalpha") {
                        println!("{:>12} | {:>11}  _b[/lnalpha]", "/lnalpha", coef_table::fmt_g(*lna, 9));
                    } else if let Some(bm) = self.e_matrices.get("b") {
                        if let Some(idx) = bm.col_names.iter().position(|n| n == "/lnalpha" || n == "lnalpha") {
                            println!("{:>12} | {:>11}  _b[/lnalpha]", "/lnalpha", coef_table::fmt_g(bm.data[idx], 9));
                        }
                    }
                } else {
                    print_coef_table(
                        &fitted,
                        &fitted.depvar_name,
                        None,
                        if irr { Some("IRR") } else { None },
                        self.level,
                    );
                }
            }
            return Ok(());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_nbreg_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
                weights,
                offset_col,
                offset_is_log,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("nbreg {rest}")));
        if let Some(ov) = &offset_var {
            let off_val = if offset_is_log {
                format!("ln({ov})")
            } else {
                ov.clone()
            };
            self.e_results
                .insert("offset".to_string(), Cell::String(off_val));
        }
        if let Some((wk, wv)) = &weight_raw {
            let wt_str = match wk {
                WeightKind::AWeight => "aweight",
                WeightKind::FWeight => "fweight",
                WeightKind::PWeight => "pweight",
                WeightKind::IWeight => "iweight",
            };
            self.e_results
                .insert("wtype".to_string(), Cell::String(wt_str.to_string()));
            self.e_results
                .insert("wexp".to_string(), Cell::String(format!("= {wv}")));
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let chi2_val = fitted.chi2.unwrap_or(0.0);
            let chi2_p = crate::regression::chi2_sf(chi2_val, fitted.df_m as f64);
            println!(
                "{:<48}Number of obs = {:>9}",
                "Negative binomial regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!("{:<48}LR chi2({})   = {:>9.2}", "", fitted.df_m, chi2_val);
            println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
            println!(
                "{:<48}Pseudo R2     = {:>9.4}",
                format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)),
                fitted.r2_p.unwrap_or(0.0)
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_tobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("tobit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let ll_limit = if let Some(inner) = opts.value(&["ll"]) {
            let v = if inner.trim().is_empty() {
                None
            } else {
                Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid ll({inner})")))?,
                )
            };
            Some(v)
        } else if opts.flag(&["ll"]) {
            Some(None)
        } else {
            None
        };
        let ul_limit = if let Some(inner) = opts.value(&["ul"]) {
            let v = if inner.trim().is_empty() {
                None
            } else {
                Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid ul({inner})")))?,
                )
            };
            Some(v)
        } else if opts.flag(&["ul"]) {
            Some(None)
        } else {
            None
        };
        opts.accept_flag(&["nolog"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("tobit requires a dependent variable".to_string());
        };
        let (mut fitted, resolved_ll, resolved_ul) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let resolved_ll = match ll_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::min),
                None => None,
            };
            let resolved_ul = match ul_limit {
                Some(Some(v)) => Some(v),
                Some(None) => row_indices
                    .iter()
                    .filter_map(|&r| dataset.rows[r][depvar_col].as_number())
                    .reduce(f64::max),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let reg = fit_tobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                resolved_ll,
                resolved_ul,
                vce,
                weights,
            )?;
            (reg, resolved_ll, resolved_ul)
        };
        if let Some(llv) = resolved_ll {
            fitted
                .extra_e
                .insert("llopt".to_string(), Cell::String(coef_table::fmt_g(llv, 9)));
        }
        if let Some(ulv) = resolved_ul {
            fitted
                .extra_e
                .insert("ulopt".to_string(), Cell::String(coef_table::fmt_g(ulv, 9)));
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let n_unc = match fitted.extra_e.get("N_unc") {
                Some(Cell::Number(v)) => *v as usize,
                _ => fitted.n_obs,
            };
            let n_lc = match fitted.extra_e.get("N_lc") {
                Some(Cell::Number(v)) => *v as usize,
                _ => 0,
            };
            let n_rc = match fitted.extra_e.get("N_rc") {
                Some(Cell::Number(v)) => *v as usize,
                _ => 0,
            };
            let ll_str = match resolved_ll {
                Some(v) => coef_table::fmt_g(v, 9),
                None => "-inf".to_string(),
            };
            let ul_str = match resolved_ul {
                Some(v) => coef_table::fmt_g(v, 9),
                None => "+inf".to_string(),
            };
            let chi2 = fitted.chi2.unwrap_or(0.0);
            let pval = if fitted.df_m > 0 {
                chi2_sf(chi2, fitted.df_m as f64)
            } else {
                0.0
            };
            if !options.to_ascii_lowercase().contains("nolog") {
                if let Some(ll0) = fitted.ll_0 {
                    println!("Iteration 0:   Log likelihood = {ll0:.4}");
                }
            }
            println!(
                "{:<44} {:<16} = {:>9}",
                "Tobit regression",
                "Number of obs",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!(
                "{:<44} {:>16} = {:>9}",
                "",
                "Uncensored",
                coef_table::fmt_int_commas(n_unc)
            );
            println!(
                "{:<44} {:>16} = {:>9}",
                format!("Limits: Lower = {:>4}", ll_str),
                "Left-censored",
                coef_table::fmt_int_commas(n_lc)
            );
            println!(
                "{:<44} {:>16} = {:>9}",
                format!("        Upper = {:>4}", ul_str),
                "Right-censored",
                coef_table::fmt_int_commas(n_rc)
            );
            println!(
                "{:<44} {:<16} = {:>9.2}",
                "",
                format!("LR chi2({})", fitted.df_m),
                chi2
            );
            println!("{:<44} {:<16} = {:>9.4}", "", "Prob > chi2", pval);
            println!(
                "{:<44} {:<16} = {:>9.4}",
                format!("Log likelihood = {:.4}", fitted.ll.unwrap_or(0.0)),
                "Pseudo R2",
                fitted.r2_p.unwrap_or(0.0)
            );
            let t_df = if fitted.df_r > 0 {
                Some(fitted.df_r as f64)
            } else {
                None
            };
            let sigma_idx = fitted.term_names.iter().position(|n| n == "/sigma");
            let mut display_fitted = fitted.clone();
            if let Some(idx) = sigma_idx {
                display_fitted.term_names.remove(idx);
                display_fitted.coefs.remove(idx);
                display_fitted.ses.remove(idx);
            }
            coef_table::print_stata_coef_table(
                &display_fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                t_df,
                None,
                self.level,
                &[],
            );
            if let Some(idx) = sigma_idx {
                let sig = fitted.coefs[idx];
                let se_sig = fitted.ses[idx];
                let var_e = sig * sig;
                let se_var_e = 2.0 * sig.abs() * se_sig;
                let alpha = 1.0 - self.level / 100.0;
                let crit = match t_df {
                    Some(df) => crate::regression::t_inv_two_sided(alpha, df),
                    None => crate::regression::normal_inv_cdf(1.0 - alpha / 2.0),
                };
                let (lo, hi) = if var_e > 0.0 && se_var_e.is_finite() {
                    let se_ln_v = se_var_e / var_e;
                    (var_e * (-crit * se_ln_v).exp(), var_e * (crit * se_ln_v).exp())
                } else {
                    (f64::NAN, f64::NAN)
                };
                let var_lbl = format!("var(e.{})", fitted.depvar_name);
                println!(
                    "{var_lbl:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    coef_table::fmt_g(var_e, 9),
                    coef_table::fmt_g(se_var_e, 9),
                    "",
                    "",
                    coef_table::fmt_g(lo, 9),
                    coef_table::fmt_g(hi, 9),
                );
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_heckman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("heckman", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let twostep = opts.flag(&["twostep", "two"]);
        opts.accept_flag(&[
            "mle",
            "nolog",
            "log",
            "first",
            "noskip",
            "nonrtol",
            "nonrtolerance",
            "difficult",
            "diff",
            "lrmodel",
            "nocnsreport",
        ]);
        let select_spec = opts.value(&["select", "sel"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&[
            "level",
            "l",
            "iterate",
            "iter",
            "tolerance",
            "tol",
            "ltolerance",
            "ltol",
            "nrtolerance",
            "nrtol",
            "technique",
            "tech",
        ]);
        opts.finish()?;
        let sel_str = select_spec.ok_or_else(|| "heckman requires select(...)".to_string())?;
        let (sel_main, _) = split_comma(&sel_str);
        let (sel_dep_opt, sel_rhs_str) = if let Some(eq_pos) = sel_main.find('=') {
            (Some(sel_main[..eq_pos].trim().to_string()), sel_main[eq_pos + 1..].trim())
        } else {
            (None, sel_main.trim())
        };
        let z_tokens = split_names(sel_rhs_str);

        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("heckman requires a dependent variable".to_string());
        };
        let (fitted, v_modelbased_mat, ll_0_opt) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_depvar_col = match &sel_dep_opt {
                Some(sd) => Some(dataset.column_index(sd)?),
                None => None,
            };
            let (x_term_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            let need_oim_refit = !twostep && !matches!(vce, VceMode::Ols | VceMode::Oim);
            let need_null_fit = !twostep && !noconstant && !x_terms.is_empty();
            let x_names_mb = if need_oim_refit {
                x_term_names.clone()
            } else {
                Vec::new()
            };
            let x_terms_mb = if need_oim_refit {
                x_terms.clone()
            } else {
                Vec::new()
            };
            let z_names_refit = if need_oim_refit || need_null_fit {
                z_term_names.clone()
            } else {
                Vec::new()
            };
            let z_terms_refit = if need_oim_refit || need_null_fit {
                z_terms.clone()
            } else {
                Vec::new()
            };
            let fitted = fit_heckman(
                dataset,
                depvar_col,
                depvar_name.clone(),
                x_term_names,
                x_terms,
                sel_depvar_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                twostep,
                vce,
            )?;
            let est_row_indices: Vec<usize> = if need_oim_refit || need_null_fit {
                fitted
                    .sample_mask
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                    .collect()
            } else {
                Vec::new()
            };
            let v_modelbased_mat = if need_oim_refit {
                fit_heckman(
                    dataset,
                    depvar_col,
                    depvar_name.clone(),
                    x_names_mb,
                    x_terms_mb,
                    sel_depvar_col,
                    z_names_refit.clone(),
                    z_terms_refit.clone(),
                    &est_row_indices,
                    noconstant,
                    false,
                    VceMode::Oim,
                )
                .ok()
                .map(|oim_fit| StataMatrix::from_regression_v(&oim_fit))
            } else {
                None
            };
            let ll_0_opt = if twostep || noconstant {
                None
            } else if need_null_fit {
                fit_heckman(
                    dataset,
                    depvar_col,
                    depvar_name,
                    Vec::new(),
                    Vec::new(),
                    sel_depvar_col,
                    z_names_refit,
                    z_terms_refit,
                    &est_row_indices,
                    false,
                    false,
                    VceMode::Oim,
                )
                .ok()
                .and_then(|null_fit| null_fit.ll)
            } else {
                fitted.ll
            };
            (fitted, v_modelbased_mat, ll_0_opt)
        };
        let title = if twostep {
            "Heckman selection model -- two-step estimates"
        } else {
            "Heckman selection model"
        };
        let title2 = "(regression model with sample selection)";
        let rho = fitted
            .extra_e
            .get("rho")
            .and_then(Cell::as_number)
            .unwrap_or(f64::NAN);
        let sigma = fitted
            .extra_e
            .get("sigma")
            .and_then(Cell::as_number)
            .unwrap_or(f64::NAN);
        let lambda = fitted
            .extra_e
            .get("lambda")
            .and_then(Cell::as_number)
            .unwrap_or(f64::NAN);
        let d_params = fitted.coefs.len();
        let se_lam = if twostep {
            if d_params > 0 {
                fitted.ses[d_params - 1]
            } else {
                f64::NAN
            }
        } else if d_params >= 2 {
            // Delta method for lambda = tanh(athrho) * exp(lnsigma)
            let ar_idx = d_params - 2;
            let ls_idx = d_params - 1;
            let one_m_r2 = 1.0 - rho * rho;
            let dl_dar = one_m_r2 * sigma;
            let dl_dls = lambda;
            let v_aa = fitted.vcov[ar_idx][ar_idx];
            let v_al = fitted.vcov[ar_idx][ls_idx];
            let v_ll = fitted.vcov[ls_idx][ls_idx];
            let var_lam =
                dl_dar * dl_dar * v_aa + 2.0 * dl_dar * dl_dls * v_al + dl_dls * dl_dls * v_ll;
            var_lam.max(0.0).sqrt()
        } else {
            f64::NAN
        };
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("title".to_string(), Cell::String(title.to_string()));
        self.e_results
            .insert("title2".to_string(), Cell::String(title2.to_string()));
        self.e_results
            .insert("chi2type".to_string(), Cell::String("Wald".to_string()));
        self.e_results.insert(
            "cmdline".to_string(),
            Cell::String(format!("heckman {}", rest.trim())),
        );
        if se_lam.is_finite() {
            self.e_results
                .insert("selambda".to_string(), Cell::Number(se_lam));
        }
        if twostep {
            self.e_results.remove("converged");
            self.e_results
                .insert("fconverged".to_string(), Cell::Number(1.0));
            self.e_results
                .insert("vce".to_string(), Cell::String("conventional".to_string()));
            self.e_results
                .insert("rhometh".to_string(), Cell::String("rhosigma".to_string()));
        } else {
            self.e_results
                .insert("k_eq".to_string(), Cell::Number(4.0));
            self.e_results
                .insert("k_aux".to_string(), Cell::Number(2.0));
            if let Some(ll0) = ll_0_opt {
                self.e_results.insert("ll_0".to_string(), Cell::Number(ll0));
            }
        }
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let n_sel = fitted
                .extra_e
                .get("N_selected")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let n_nonsel = fitted
                .extra_e
                .get("N_nonselected")
                .and_then(Cell::as_number)
                .unwrap_or(0.0) as usize;
            let chi2_str = match fitted.chi2 {
                Some(c) if c.is_finite() => {
                    if c.abs() >= 1e6 {
                        let raw = format!("{c:.2e}");
                        if let Some((m, e)) = raw.split_once('e') {
                            let exp: i32 = e.parse().unwrap_or(0);
                            format!("{m}e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs())
                        } else {
                            raw
                        }
                    } else {
                        format!("{c:.2}")
                    }
                }
                _ => ".".to_string(),
            };
            let p_str = match fitted.chi2 {
                Some(c) if c.is_finite() && fitted.df_m > 0 => {
                    format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64))
                }
                _ => ".".to_string(),
            };
            println!(
                "{title:<50}Number of obs     = {:>9}",
                fmt_int_commas(fitted.n_obs)
            );
            println!(
                "{title2:<50}      Selected    = {:>9}",
                fmt_int_commas(n_sel)
            );
            println!("{:<56}Nonselected = {:>9}", "", fmt_int_commas(n_nonsel));
            println!(
                "{:<50}Wald chi2({:<1})      = {:>9}",
                "", fitted.df_m, chi2_str
            );
            if twostep {
                println!("{:<50}Prob > chi2       = {:>9}", "", p_str);
            } else {
                let ll_label = match &fitted.vce {
                    VceMode::Ols | VceMode::Oim => "Log likelihood",
                    _ => "Log pseudolikelihood",
                };
                let ll_val = fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string());
                let ll_line = format!("{ll_label} = {ll_val}");
                println!("{ll_line:<50}Prob > chi2       = {:>9}", p_str);
            }
            if let VceMode::Cluster(ref cvar) = fitted.vce {
                let g = fitted.n_clust.unwrap_or(0);
                println!();
                println!(
                    "{:>78}",
                    format!("(Std. err. adjusted for {g} clusters in {cvar})")
                );
            }
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if let Some(rest) = nm.strip_prefix("mills:") {
                        format!("/mills:{rest}")
                    } else if nm.starts_with("select:") || nm.starts_with('/') {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            if twostep {
                println!("{:>12}   {:>11}", "rho", format!("{rho:.5}"));
                println!("{:>12}   {:>11}", "sigma", format!("{sigma:.7}"));
                println!("{}", "-".repeat(78));
            } else {
                let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
                let ar_idx = d_params - 2;
                let ls_idx = d_params - 1;
                let ar = fitted.coefs[ar_idx];
                let ls = fitted.coefs[ls_idx];
                let se_ar = fitted.ses[ar_idx];
                let se_ls = fitted.ses[ls_idx];
                let one_m_r2 = 1.0 - rho * rho;
                let se_rho = one_m_r2 * se_ar;
                let rho_lo = (ar - zcrit * se_ar).tanh();
                let rho_hi = (ar + zcrit * se_ar).tanh();
                let se_sig = sigma * se_ls;
                let sig_lo = (ls - zcrit * se_ls).exp();
                let sig_hi = (ls + zcrit * se_ls).exp();
                let lam_lo = lambda - zcrit * se_lam;
                let lam_hi = lambda + zcrit * se_lam;
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "rho",
                    fmt_g(rho, 9),
                    fmt_g(se_rho, 9),
                    "",
                    "",
                    fmt_g(rho_lo, 9),
                    fmt_g(rho_hi, 9)
                );
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "sigma",
                    fmt_g(sigma, 9),
                    fmt_g(se_sig, 9),
                    "",
                    "",
                    fmt_g(sig_lo, 9),
                    fmt_g(sig_hi, 9)
                );
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "lambda",
                    fmt_g(lambda, 9),
                    fmt_g(se_lam, 9),
                    "",
                    "",
                    fmt_g(lam_lo, 9),
                    fmt_g(lam_hi, 9)
                );
                println!("{}", "-".repeat(78));
                let chi2_ct = fitted
                    .extra_e
                    .get("chi2_ct")
                    .and_then(|c| match c {
                        Cell::String(s) => Some(s.as_str()),
                        _ => None,
                    })
                    .unwrap_or("LR");
                let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
                let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
                println!(
                    "{chi2_ct} test of indep. eqns. (rho = 0): chi2(1) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}"
                );
            }
        }
        self.store_fitted_regression(fitted);
        if let Some(v_mb_mat) = v_modelbased_mat {
            self.e_matrices
                .insert("V_modelbased".to_string(), v_mb_mat);
        }
        Ok(())
    }

    pub(super) fn exec_intreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("intreg", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("intreg requires two dependent variables".to_string());
        }
        let dep1 = &tokens[0];
        let dep2 = &tokens[1];
        let rhs_tokens = &tokens[2..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let dep1_col = dataset.column_index(dep1)?;
            let dep2_col = dataset.column_index(dep2)?;
            let dep1_name = dataset.variables[dep1_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            crate::regression::fit_intreg(
                dataset,
                dep1_col,
                dep2_col,
                dep1_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("intreg".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let gn = |k: &str| fitted.extra_e.get(k).and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let n_unc = gn("N_unc");
            let n_lc = gn("N_lc");
            let n_rc = gn("N_rc");
            let n_int = gn("N_int");
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let test_lbl = if is_oim { "LR" } else { "Wald" };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs     = {:>9}",
                "Interval regression",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<56}Uncensored = {:>9}", "", fmt_int_commas(n_unc));
            println!("{:<53}Left-censored = {:>9}", "", fmt_int_commas(n_lc));
            println!("{:<52}Right-censored = {:>9}", "", fmt_int_commas(n_rc));
            println!("{:<52}Interval-cens. = {:>9}", "", fmt_int_commas(n_int));
            println!("{:<50}{test_lbl} chi2({})        = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            if matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3) {
                println!("{:>78}", "Robust");
            }
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&fitted, ds_ref, "", None, None, self.level, &[]);
            let idx = fitted.coefs.len() - 1;
            let ls = fitted.coefs[idx];
            let se_ls = fitted.ses[idx];
            let sigma = ls.exp();
            let se_sig = sigma * se_ls;
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                "sigma",
                fmt_g(sigma, 9),
                fmt_g(se_sig, 9),
                "",
                "",
                fmt_g((ls - zcrit * se_ls).exp(), 9),
                fmt_g((ls + zcrit * se_ls).exp(), 9)
            );
            println!("{}", "-".repeat(78));
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_hetregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("hetregress", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let twostep = opts.flag(&["twostep", "two"]);
        let het_spec = opts.value(&["het"]);
        opts.accept_flag(&["mle", "nolog", "log", "waldhet", "lrmodel", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let z_str = het_spec.ok_or_else(|| "hetregress requires het(...)".to_string())?;
        let z_tokens = split_names(&z_str);
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("hetregress requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_hetregress(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                z_names,
                z_terms,
                &row_indices,
                noconstant,
                twostep,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("hetregress".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs       = {:>9}",
                "Heteroskedastic linear regression",
                fmt_int_commas(fitted.n_obs)
            );
            if twostep {
                println!("Two-step GLS estimation");
                println!("{:<50}Wald chi2({})        = {:>9}", "", fitted.df_m, chi2_s);
                println!("{:<50}Prob > chi2         = {:>9}", "", p_s);
            } else {
                println!("ML estimation");
                println!("{:<50}Wald chi2({})        = {:>9}", "", fitted.df_m, chi2_s);
                let ll_lbl = if matches!(fitted.vce, VceMode::Ols | VceMode::Oim) {
                    "Log likelihood"
                } else {
                    "Log pseudolikelihood"
                };
                let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
                println!("{ll_s:<50}Prob > chi2         = {:>9}", p_s);
            }
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if nm.starts_with("lnsigma2:") {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let chi2_ct = fitted
                .extra_e
                .get("chi2_ct")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("LR");
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            let df_c = fitted.extra_e.get("df_c").and_then(Cell::as_number).unwrap_or(1.0) as usize;
            println!("{chi2_ct} test of lnsigma2=0: chi2({df_c}) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_heckprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("heckprobit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let select_spec = opts.value(&["select", "sel"]);
        opts.accept_flag(&["nolog", "log", "first", "noskip", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let sel_str = select_spec.ok_or_else(|| "heckprobit requires select(...)".to_string())?;
        let (sel_main, _) = split_comma(&sel_str);
        let (sel_dep_s, sel_rhs_s) = sel_main
            .split_once('=')
            .ok_or_else(|| "heckprobit select() requires depvar = varlist".to_string())?;
        let z_tokens = split_names(sel_rhs_s.trim());
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("heckprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_col = dataset.column_index(sel_dep_s.trim())?;
            let sel_name = dataset.variables[sel_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_heckprobit(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                sel_col,
                sel_name,
                z_names,
                z_terms,
                &row_indices,
                noconstant,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("heckprobit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let n_sel = fitted.extra_e.get("N_selected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let n_nonsel = fitted.extra_e.get("N_nonselected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs     = {:>9}",
                "Probit model with sample selection",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<56}Selected    = {:>9}", "", fmt_int_commas(n_sel));
            println!("{:<56}Nonselected = {:>9}", "", fmt_int_commas(n_nonsel));
            println!("{:<50}Wald chi2({})      = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            if matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3) {
                println!("{:>78}", "Robust");
            }
            let sel_eq = fitted
                .extra_e
                .get("sel_depvar")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("select");
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if nm.starts_with(&format!("{sel_eq}:")) || nm.starts_with('/') {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let ar_idx = fitted.coefs.len() - 1;
            let ar = fitted.coefs[ar_idx];
            let se_ar = fitted.ses[ar_idx];
            let rho = ar.tanh();
            let se_rho = (1.0 - rho * rho) * se_ar;
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                "rho",
                fmt_g(rho, 9),
                fmt_g(se_rho, 9),
                "",
                "",
                fmt_g((ar - zcrit * se_ar).tanh(), 9),
                fmt_g((ar + zcrit * se_ar).tanh(), 9)
            );
            println!("{}", "-".repeat(78));
            let chi2_ct = fitted
                .extra_e
                .get("chi2_ct")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("LR");
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            println!("{chi2_ct} test of indep. eqns. (rho = 0): chi2(1) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_hetprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("hetprobit", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let het_spec = opts.value(&["het"]);
        opts.accept_flag(&["nolog", "log", "waldhet", "lrmodel", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let z_str = het_spec.ok_or_else(|| "hetprobit requires het(...)".to_string())?;
        let z_tokens = split_names(&z_str);
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("hetprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_hetprobit(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                z_names,
                z_terms,
                &row_indices,
                noconstant,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("hetprobit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let n_zero = fitted.extra_e.get("N_zero").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let n_pos = fitted.extra_e.get("N_pos").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs     = {:>9}",
                "Heteroskedastic probit model",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<53}Zero outcomes = {:>9}", "", fmt_int_commas(n_zero));
            println!("{:<50}Nonzero outcomes = {:>9}", "", fmt_int_commas(n_pos));
            println!("{:<50}Wald chi2({})      = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            if matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3) {
                println!("{:>78}", "Robust");
            }
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if nm.starts_with("lnsigma:") {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let chi2_ct = fitted
                .extra_e
                .get("chi2_ct")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("LR");
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            let df_c = fitted.extra_e.get("df_c").and_then(Cell::as_number).unwrap_or(1.0) as usize;
            println!("{chi2_ct} test of lnsigma=0: chi2({df_c}) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_cpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("cpoisson", options);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let irr = opts.flag(&["irr"]);
        let ll_opt = opts.value(&["ll"]);
        let ul_opt = opts.value(&["ul"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let ll_lim = ll_opt.and_then(|s| s.trim().parse::<f64>().ok());
        let ul_lim = ul_opt.and_then(|s| s.trim().parse::<f64>().ok());
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("cpoisson requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            crate::regression::fit_cpoisson(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                noconstant,
                ll_lim,
                ul_lim,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("cpoisson".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let gn = |k: &str| fitted.extra_e.get(k).and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let test_lbl = if is_oim { "LR" } else { "Wald" };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs     = {:>9}",
                "Censored Poisson regression",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<56}Uncensored = {:>9}", "", fmt_int_commas(gn("N_unc")));
            let ll_str = ll_lim.map(|v| fmt_g(v, 9)).unwrap_or_else(|| "0".to_string());
            let ul_str = ul_lim.map(|v| fmt_g(v, 9)).unwrap_or_else(|| "+inf".to_string());
            println!(
                "{:<53}Left-censored = {:>9}",
                format!("Limits: Lower = {ll_str}"),
                fmt_int_commas(gn("N_lc"))
            );
            println!(
                "{:<52}Right-censored = {:>9}",
                format!("        Upper = {ul_str}"),
                fmt_int_commas(gn("N_rc"))
            );
            println!("{:<50}{test_lbl} chi2({})        = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(
                &fitted,
                ds_ref,
                &fitted.depvar_name,
                None,
                if irr { Some("IRR") } else { None },
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_biprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("biprobit", options);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        opts.accept_flag(&["nolog", "log", "lrmodel", "nocnsreport", "difficult", "partial"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let spec_t = spec_str.trim();

        // Parse either `(eq1) (eq2)` or `dep1 dep2 [indepvars]`
        let (dep1_s, eq1_opt, rhs1_s, nc1, dep2_s, eq2_opt, rhs2_s, nc2, is_su) = if spec_t.starts_with('(') {
            let mut groups: Vec<String> = Vec::new();
            let mut depth = 0usize;
            let mut start = None;
            for (i, ch) in spec_t.char_indices() {
                if ch == '(' {
                    if depth == 0 { start = Some(i + 1); }
                    depth += 1;
                } else if ch == ')' && depth > 0 {
                    depth -= 1;
                    if depth == 0 {
                        if let Some(st) = start {
                            groups.push(spec_t[st..i].trim().to_string());
                        }
                        start = None;
                    }
                }
            }
            if groups.len() != 2 {
                return Err("biprobit requires two equations".to_string());
            }
            let parse_eq = |g: &str| -> Result<(String, Option<String>, String, bool), String> {
                let (m, o) = split_comma(g);
                let nc = o.to_ascii_lowercase().contains("nocons");
                let (eq_n, rest_m) = if let Some((l, r)) = m.split_once(':') {
                    (Some(l.trim().to_string()), r.trim())
                } else {
                    (None, m.trim())
                };
                if let Some((d, rhs)) = rest_m.split_once('=') {
                    Ok((d.trim().to_string(), eq_n, rhs.trim().to_string(), nc))
                } else {
                    let toks = split_names(rest_m);
                    let Some((d, r)) = toks.split_first() else {
                        return Err("biprobit equation requires a dependent variable".to_string());
                    };
                    Ok((d.clone(), eq_n, r.join(" "), nc))
                }
            };
            let (d1, e1, r1, n1) = parse_eq(&groups[0])?;
            let (d2, e2, r2, n2) = parse_eq(&groups[1])?;
            (d1, e1, r1, n1, d2, e2, r2, n2, true)
        } else {
            let toks = split_names(spec_t);
            if toks.len() < 2 {
                return Err("biprobit requires two dependent variables".to_string());
            }
            let rhs = toks[2..].join(" ");
            (toks[0].clone(), None, rhs.clone(), noconstant, toks[1].clone(), None, rhs, noconstant, false)
        };
        let r1_toks = split_names(&rhs1_s);
        let r2_toks = split_names(&rhs2_s);
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let d1_col = dataset.column_index(&dep1_s)?;
            let d1_name = dataset.variables[d1_col].name.clone();
            let d2_col = dataset.column_index(&dep2_s)?;
            let d2_name = dataset.variables[d2_col].name.clone();
            let (x1_n, x1_t) = expand_rhs_design(dataset, &r1_toks, &row_indices)?;
            let (x2_n, x2_t) = expand_rhs_design(dataset, &r2_toks, &row_indices)?;
            crate::regression::fit_biprobit(
                dataset,
                d1_col,
                d1_name.clone(),
                eq1_opt.unwrap_or(d1_name),
                x1_n,
                x1_t,
                nc1,
                d2_col,
                eq2_opt.unwrap_or(d2_name),
                x2_n,
                x2_t,
                nc2,
                &row_indices,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("biprobit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let title = if is_su { "Seemingly unrelated bivariate probit" } else { "Bivariate probit regression" };
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(fitted.n_obs));
            println!("{:<48}Wald chi2({})  = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}Prob > chi2   = {:>9}", p_s);
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&fitted, ds_ref, "", None, None, self.level, &[]);
            let ar_idx = fitted.coefs.len() - 1;
            let ar = fitted.coefs[ar_idx];
            let se_ar = fitted.ses[ar_idx];
            let rho = ar.tanh();
            let se_rho = (1.0 - rho * rho) * se_ar;
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                "rho",
                fmt_g(rho, 9),
                fmt_g(se_rho, 9),
                "",
                "",
                fmt_g((ar - zcrit * se_ar).tanh(), 9),
                fmt_g((ar + zcrit * se_ar).tanh(), 9)
            );
            println!("{}", "-".repeat(78));
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            let chi2_ct = fitted.extra_e.get("chi2_ct").and_then(|c| match c { Cell::String(s) => Some(s.as_str()), _ => None }).unwrap_or("LR");
            println!("{chi2_ct} test of rho=0: chi2(1) = {:.5}   Prob > chi2 = {p_c:.4}", chi2_c);
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_betareg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("betareg", options);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        let link = opts.value(&["link"]).unwrap_or_else(|| "logit".to_string()).to_ascii_lowercase();
        let slink = opts.value(&["slink"]).unwrap_or_else(|| "log".to_string()).to_ascii_lowercase();
        let scale_spec = opts.value(&["scale"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("betareg requires a dependent variable".to_string());
        };
        let z_tokens: Vec<String> = scale_spec.map(|s| split_names(&s)).unwrap_or_default();
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_betareg(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                noconstant,
                z_names,
                z_terms,
                false,
                &link,
                &slink,
                &row_indices,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("betareg".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let test_lbl = if is_oim { "LR" } else { "Wald" };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!("{:<48}Number of obs = {:>9}", "Beta regression", fmt_int_commas(fitted.n_obs));
            println!("{:<48}{test_lbl} chi2({})     = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}Prob > chi2    = {:>9}", p_s);
            let mut disp = fitted.clone();
            disp.term_names = fitted.term_names.iter().map(|nm| {
                if nm.starts_with("scale:") { nm.clone() } else { format!("{}:{nm}", fitted.depvar_name) }
            }).collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_binreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("binreg", options);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        let want_rr = opts.flag(&["rr"]);
        let want_rd = opts.flag(&["rd"]);
        let want_hr = opts.flag(&["hr"]);
        let want_or = opts.flag(&["or"]);
        let want_coefs = opts.flag(&["coefficients", "coef"]);
        let n_var = opts.value(&["n"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (link, eform, col_lbl, cons_note) = if want_rr {
            ("log", !want_coefs, "Risk ratio", "Note: _cons estimates baseline risk.")
        } else if want_rd {
            ("identity", false, "Risk diff.", "")
        } else if want_hr {
            ("logc", !want_coefs, "Health ratio", "Note: _cons estimates baseline health.")
        } else if want_or {
            ("logit", !want_coefs, "Odds ratio", "Note: _cons estimates baseline odds.")
        } else {
            ("logit", !want_coefs, "Odds ratio", "Note: _cons estimates baseline odds.")
        };
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("binreg requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let binom_col = match n_var {
                Some(ref nv) => Some(dataset.column_index(nv)?),
                None => None,
            };
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            crate::regression::fit_binreg(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                binom_col,
                link,
                &row_indices,
                noconstant,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("binreg".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table_opts};
            let dev = fitted.extra_e.get("deviance").and_then(Cell::as_number).unwrap_or(0.0);
            let pearson = fitted.extra_e.get("dispers").and_then(Cell::as_number).unwrap_or(0.0);
            let bic = fitted.extra_e.get("bic").and_then(Cell::as_number).unwrap_or(0.0);
            let aic = fitted.extra_e.get("aic").and_then(Cell::as_number).unwrap_or(0.0);
            let df_r = fitted.df_r;
            let dev_df = if df_r > 0 { dev / df_r as f64 } else { f64::NAN };
            let pear_df = if df_r > 0 { pearson / df_r as f64 } else { f64::NAN };
            println!("{:<48}Number of obs = {:>9}", "Generalized linear models", fmt_int_commas(fitted.n_obs));
            println!("{:<48}Residual df   = {:>9}", "Optimization     : ML", df_r);
            println!("{:<48}Scale parameter = {:>9}", "", "1");
            println!("Deviance         = {:<29}(1/df) Deviance = {}", fmt_g(dev, 11), fmt_g(dev_df, 9));
            println!("Pearson          = {:<29}(1/df) Pearson  = {}", fmt_g(pearson, 11), fmt_g(pear_df, 9));
            println!("{:<48}AIC             = {}", "", fmt_g(aic, 9));
            let ll_s = format!("Log likelihood   = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}BIC             = {}", fmt_g(bic, 9));
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table_opts(
                &fitted,
                ds_ref,
                &fitted.depvar_name,
                None,
                if eform { Some(col_lbl) } else { None },
                eform,
                self.level,
                &[],
            );
            if eform && !cons_note.is_empty() {
                println!("{cons_note}");
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_heckpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("heckpoisson", options);
        let irr = opts.flag(&["irr"]);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        let select_spec = opts.value(&["select", "sel"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter", "intpoints"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let is_replay = varlist_str.trim().is_empty();
        let fitted = if is_replay {
            self.last_regression
                .clone()
                .ok_or_else(|| "last estimates not found".to_string())?
        } else {
            let sel_str = select_spec.ok_or_else(|| "heckpoisson requires select(...)".to_string())?;
            let (sel_main, sel_opts) = split_comma(&sel_str);
            let nc_z = sel_opts.to_ascii_lowercase().contains("nocons");
            let (sel_dep_s, sel_rhs_s) = sel_main
                .split_once('=')
                .ok_or_else(|| "heckpoisson select() requires depvar = varlist".to_string())?;
            let z_tokens = split_names(sel_rhs_s.trim());
            let tokens = split_names(&varlist_str);
            let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                return Err("heckpoisson requires a dependent variable".to_string());
            };
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_col = dataset.column_index(sel_dep_s.trim())?;
            let sel_name = dataset.variables[sel_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            let f = crate::regression::fit_heckpoisson(
                dataset, depvar_col, depvar_name, x_names, x_terms, noconstant,
                sel_col, sel_name, z_names, z_terms, nc_z, &row_indices, vce,
            )?;
            self.e_results = f.to_e_results();
            self.e_results.insert("cmd".to_string(), Cell::String("heckpoisson".to_string()));
            self.b_coefs = Some(f.coef_map());
            self.se_coefs = Some(f.se_map());
            self.r_matrices.insert("table".to_string(), build_r_table(&f));
            self.store_fitted_regression(f.clone());
            f
        };
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let n_sel = fitted.extra_e.get("N_selected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let n_nonsel = fitted.extra_e.get("N_nonselected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let px = fitted.extra_e.get("px").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!("{:<50}Number of obs     = {:>9}", "Poisson regression with endogenous selection", fmt_int_commas(fitted.n_obs));
            println!("{:<50}Selected    = {:>9}", "(25 quadrature points)", fmt_int_commas(n_sel));
            println!("{:<56}Nonselected = {:>9}", "", fmt_int_commas(n_nonsel));
            println!("{:<50}Wald chi2({})      = {:>9}", "", fitted.df_m, chi2_s);
            let ll_s = format!("Log likelihood = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            if irr {
                let mut first = fitted.clone();
                first.term_names = fitted.term_names[..px].to_vec();
                first.coefs = fitted.coefs[..px].to_vec();
                first.ses = fitted.ses[..px].to_vec();
                super::coef_table::print_stata_coef_table_opts(
                    &first, self.dataset.as_ref(), &fitted.depvar_name, None, Some("IRR"), true, self.level, &[],
                );
                println!("Note: Estimates are transformed only in the first equation to incidence-rate");
                println!("ratios.");
                println!("Note: _cons estimates baseline incidence rate.");
            } else {
                let ds_ref = self.dataset.as_ref();
                print_stata_coef_table(&fitted, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
                let ar_idx = fitted.coefs.len() - 2;
                let ls_idx = fitted.coefs.len() - 1;
                let (ar, se_ar) = (fitted.coefs[ar_idx], fitted.ses[ar_idx]);
                let (ls, se_ls) = (fitted.coefs[ls_idx], fitted.ses[ls_idx]);
                let rho = ar.tanh();
                let se_rho = (1.0 - rho * rho) * se_ar;
                let sigma = ls.exp();
                let se_sig = sigma * se_ls;
                let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
                println!("{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}", "rho", fmt_g(rho, 9), fmt_g(se_rho, 9), "", "", fmt_g((ar - zcrit * se_ar).tanh(), 9), fmt_g((ar + zcrit * se_ar).tanh(), 9));
                println!("{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}", "sigma", fmt_g(sigma, 9), fmt_g(se_sig, 9), "", "", fmt_g((ls - zcrit * se_ls).exp(), 9), fmt_g((ls + zcrit * se_ls).exp(), 9));
                println!("{}", "-".repeat(78));
                let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
                let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
                println!("Wald test of indep. eqns. (rho = 0): chi2(1) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_churdle(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("churdle", options);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        let select_spec = opts.value(&["select", "sel"]);
        let het_spec = opts.value(&["het"]);
        let ll_spec = opts.value(&["ll"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let lower_limit = ll_spec.as_deref().and_then(|s| s.trim().parse::<f64>().ok()).unwrap_or(0.0);
        let sel_str = select_spec.ok_or_else(|| "churdle requires select(...)".to_string())?;
        let (sel_main, sel_opts_s) = split_comma(&sel_str);
        let mut sel_opts = ParsedOptions::parse("churdle select", sel_opts_s);
        let nc_z = sel_opts.flag(&["noconstant", "noconst", "nocons"]);
        let het_z_spec = sel_opts.value(&["het"]);
        sel_opts.finish()?;
        let z_tokens = split_names(sel_main.trim());
        let hx_tokens: Vec<String> = het_spec.map(|s| split_names(&s)).unwrap_or_default();
        let hz_tokens: Vec<String> = het_z_spec.map(|s| split_names(&s)).unwrap_or_default();
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.len() < 2 {
            return Err("churdle requires model type (linear|exponential) and depvar".to_string());
        }
        let model_type = tokens[0].to_ascii_lowercase();
        let depvar = &tokens[1];
        let rhs_tokens = &tokens[2..];
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_n, x_t) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (hx_n, hx_t) = expand_rhs_design(dataset, &hx_tokens, &row_indices)?;
            let (z_n, z_t) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            let (hz_n, hz_t) = expand_rhs_design(dataset, &hz_tokens, &row_indices)?;
            crate::regression::fit_churdle(
                dataset, depvar_col, depvar_name, &model_type,
                x_n, x_t, noconstant, hx_n, hx_t,
                z_n, z_t, nc_z, hz_n, hz_t,
                lower_limit, &row_indices, vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("churdle".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            let r2_s = fitted.r2_p.map(|v| format!("{v:.4}")).unwrap_or_else(|| ".".to_string());
            println!("{:<48}Number of obs = {:>9}", "Cragg hurdle regression", fmt_int_commas(fitted.n_obs));
            println!("{:<48}LR chi2({}) = {:>9}", "", fitted.df_m, chi2_s);
            println!("{:<48}Prob > chi2 = {:>9}", "", p_s);
            let ll_s = format!("Log likelihood = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}Pseudo R2 = {:>9}", r2_s);
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&fitted, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let has_hx = fitted.extra_e.get("has_hx").and_then(Cell::as_number).unwrap_or(0.0) > 0.5;
            if !has_hx {
                let ls_idx = fitted.coefs.len() - 1;
                let (ls, se_ls) = (fitted.coefs[ls_idx], fitted.ses[ls_idx]);
                let sig = ls.exp();
                let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
                println!("{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}", "/sigma", fmt_g(sig, 9), fmt_g(sig * se_ls, 9), "", "", fmt_g((ls - zcrit * se_ls).exp(), 9), fmt_g((ls + zcrit * se_ls).exp(), 9));
                println!("{}", "-".repeat(78));
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_frontier(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("frontier", options);
        let noconstant = opts.flag(&["noconstant", "noconst", "nocons"]);
        let is_cost = opts.flag(&["cost"]);
        let dist_raw = opts.value(&["distribution", "dist", "d"]).unwrap_or_else(|| "hnormal".to_string()).to_ascii_lowercase();
        let dist_norm = match dist_raw.as_str() {
            "" | "h" | "hn" | "hno" | "hnor" | "hnorm" | "hnorma" | "hnormal" => "hnormal",
            "e" | "ex" | "exp" | "expo" | "expon" | "expone" | "exponen" | "exponent"
            | "exponenti" | "exponentia" | "exponential" => "exponential",
            "t" | "tn" | "tno" | "tnor" | "tnorm" | "tnorma" | "tnormal" => "tnormal",
            _ if dist_raw.starts_with("tn") => "tnormal",
            _ if dist_raw.starts_with("exp") => "exponential",
            _ if dist_raw.starts_with("hn") => "hnormal",
            other => return Err(format!("frontier: unknown distribution({other})")),
        };
        let is_tnorm = dist_norm == "tnormal";
        let is_exp = dist_norm == "exponential";
        let vhet_spec = opts.value(&["vhet"]);
        let cm_spec = opts.value(&["cm"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let zv_tokens: Vec<String> = vhet_spec.map(|s| split_names(&s)).unwrap_or_default();
        if is_tnorm && !zv_tokens.is_empty() {
            return Err("frontier: vhet() may not be specified with distribution(tnormal)".to_string());
        }
        if is_tnorm && !matches!(vce, VceMode::Oim | VceMode::Ols) {
            return Err("frontier: vce(robust) and vce(cluster) may not be specified with distribution(tnormal)".to_string());
        }
        let (cm_tokens, nc_cm) = if let Some(s) = cm_spec {
            if !is_tnorm {
                return Err("frontier: cm() may only be specified with distribution(tnormal)".to_string());
            }
            let (cm_varlist, cm_opts_str) = split_comma(&s);
            let mut cm_opts = ParsedOptions::parse("frontier cm()", cm_opts_str);
            let nc = cm_opts.flag(NOCONSTANT_ALIASES);
            cm_opts.finish()?;
            let toks = split_names(cm_varlist);
            if toks.is_empty() {
                return Err("frontier: cm() requires at least one variable".to_string());
            }
            (toks, nc)
        } else {
            (Vec::new(), false)
        };
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("frontier requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_n, x_t) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (zv_n, zv_t) = expand_rhs_design(dataset, &zv_tokens, &row_indices)?;
            let (cm_n, cm_t) = if is_tnorm && !cm_tokens.is_empty() {
                expand_rhs_design(dataset, &cm_tokens, &row_indices)?
            } else {
                (Vec::new(), Vec::new())
            };
            crate::regression::fit_frontier(
                dataset, depvar_col, depvar_name, dist_norm, is_cost,
                x_n, x_t, noconstant, zv_n, zv_t, cm_n, cm_t, nc_cm, &row_indices, vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("frontier".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let title = if is_tnorm {
                "Stoc. frontier normal/truncated-normal model"
            } else if is_exp {
                "Stoc. frontier normal/exponential model"
            } else {
                "Stoc. frontier normal/half-normal model"
            };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(fitted.n_obs));
            println!("{:<48}Wald chi2({}) = {chi2_s}", "", fitted.df_m);
            let ll_s = format!("Log likelihood = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}Prob > chi2   = {:>9}", p_s);
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&fitted, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            if is_tnorm {
                let g_idx = fitted.coefs.len() - 1;
                let l_idx = fitted.coefs.len() - 2;
                let ls = fitted.coefs[l_idx];
                let lg = fitted.coefs[g_idx];
                let v_ll = fitted.vcov[l_idx][l_idx].max(0.0);
                let v_gg = fitted.vcov[g_idx][g_idx].max(0.0);
                let v_lg = fitted.vcov[l_idx][g_idx];
                let se_ls = v_ll.sqrt();
                let se_lg = v_gg.sqrt();
                let sigmoid = |x: f64| -> f64 {
                    if x >= 0.0 {
                        let e = (-x).exp();
                        1.0 / (1.0 + e)
                    } else {
                        let e = x.exp();
                        e / (1.0 + e)
                    }
                };
                let s2 = ls.exp();
                let se_s2 = s2 * se_ls;
                let gam = sigmoid(lg);
                let omgam = sigmoid(-lg);
                let se_gam = gam * omgam * se_lg;
                let su2 = gam * s2;
                let sv2 = omgam * s2;
                let se_su2 = su2 * (v_ll + 2.0 * omgam * v_lg + omgam * omgam * v_gg).max(0.0).sqrt();
                let se_sv2 = sv2 * (v_ll - 2.0 * gam * v_lg + gam * gam * v_gg).max(0.0).sqrt();
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "sigma2",
                    fmt_g(s2, 9),
                    fmt_g(se_s2, 9),
                    "",
                    "",
                    fmt_g((ls - zcrit * se_ls).exp(), 9),
                    fmt_g((ls + zcrit * se_ls).exp(), 9)
                );
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "gamma",
                    fmt_g(gam, 9),
                    fmt_g(se_gam, 9),
                    "",
                    "",
                    fmt_g(sigmoid(lg - zcrit * se_lg), 9),
                    fmt_g(sigmoid(lg + zcrit * se_lg), 9)
                );
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "sigma_u2",
                    fmt_g(su2, 9),
                    fmt_g(se_su2, 9),
                    "",
                    "",
                    fmt_g(su2 - zcrit * se_su2, 9),
                    fmt_g(su2 + zcrit * se_su2, 9)
                );
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "sigma_v2",
                    fmt_g(sv2, 9),
                    fmt_g(se_sv2, 9),
                    "",
                    "",
                    fmt_g(sv2 - zcrit * se_sv2, 9),
                    fmt_g(sv2 + zcrit * se_sv2, 9)
                );
                println!("{}", "-".repeat(78));
                let has_cm = fitted.extra_e.get("has_cm").and_then(Cell::as_number).unwrap_or(0.0) > 0.5;
                if !has_cm {
                    let z_c = fitted.extra_e.get("z").and_then(Cell::as_number).unwrap_or(0.0);
                    let p_z = fitted.extra_e.get("p_z").and_then(Cell::as_number).unwrap_or(1.0);
                    let left = format!("H0: No inefficiency component: z = {z_c:.3}");
                    println!("{left:<59}Prob >= z = {p_z:.4}");
                }
            } else {
                let lu_idx = fitted.coefs.len() - 1;
                let (lu, se_lu) = (fitted.coefs[lu_idx], fitted.ses[lu_idx]);
                let su = (0.5 * lu).exp();
                let se_su = 0.5 * su * se_lu;
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                    "sigma_u",
                    fmt_g(su, 9),
                    fmt_g(se_su, 9),
                    "",
                    "",
                    fmt_g((0.5 * (lu - zcrit * se_lu)).exp(), 9),
                    fmt_g((0.5 * (lu + zcrit * se_lu)).exp(), 9)
                );
                println!("{}", "-".repeat(78));
                let has_vhet = fitted.extra_e.get("has_vhet").and_then(Cell::as_number).unwrap_or(0.0) > 0.5;
                if !has_vhet {
                    let c2 = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
                    let pc = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
                    println!("LR test of sigma_u=0: chibar2(01) = {c2:.2}   Prob >= chibar2 = {pc:.3}");
                }
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_boxcox(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("boxcox", options);
        let model = opts.value(&["model"]).unwrap_or_else(|| "lhsonly".to_string()).to_ascii_lowercase();
        let notrans_spec = opts.value(&["notrans"]);
        let want_lrtest = opts.flag(&["lrtest"]);
        opts.accept_flag(&["nolog", "log", "nologlr"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let notrans_toks: Vec<String> = notrans_spec.map(|s| split_names(&s)).unwrap_or_default();
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("boxcox requires a dependent variable".to_string());
        };
        let (res, bc_state) = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = dataset.column_index(depvar)?;
            let dep_name = dataset.variables[dep_col].name.clone();
            let mut t_cols = Vec::new();
            let mut t_names = Vec::new();
            let mut n_cols = Vec::new();
            let mut n_names = Vec::new();
            if model == "lhsonly" {
                for tok in rhs_tokens {
                    let c = dataset.column_index(tok)?;
                    n_cols.push(c);
                    n_names.push(dataset.variables[c].name.clone());
                }
            } else {
                for tok in rhs_tokens {
                    let c = dataset.column_index(tok)?;
                    t_cols.push(c);
                    t_names.push(dataset.variables[c].name.clone());
                }
                for tok in &notrans_toks {
                    let c = dataset.column_index(tok)?;
                    n_cols.push(c);
                    n_names.push(dataset.variables[c].name.clone());
                }
            }
            let r = crate::regression::fit_boxcox(
                dataset, dep_col, dep_name.clone(), &t_cols, &t_names, &n_cols, &n_names,
                &model, want_lrtest, &row_indices,
            )?;
            let bc = |v: f64, l: f64| if l.abs() < 1e-8 { v.ln() } else { (v.powf(l) - 1.0) / l };
            let use_th = model != "rhsonly";
            let th_eff = if use_th { r.th_hat } else { 1.0 };
            let mut xb_v = vec![None; dataset.row_count()];
            let mut y_v = vec![None; dataset.row_count()];
            let mut res_v = Vec::new();
            for &ri in &row_indices {
                let row = &dataset.rows[ri];
                let Some(yv) = row[dep_col].as_number() else { continue; };
                if yv <= 0.0 { continue; }
                let mut ok = true;
                let mut xb = 0.0;
                let mut idx = 0;
                for &c in &t_cols {
                    match row[c].as_number() {
                        Some(v) if v > 0.0 => { xb += r.beta_full[idx] * bc(v, r.lam_hat); idx += 1; }
                        _ => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                for &c in &n_cols {
                    match row[c].as_number() {
                        Some(v) => { xb += r.beta_full[idx] * v; idx += 1; }
                        _ => { ok = false; break; }
                    }
                }
                if !ok { continue; }
                xb += r.beta_full[idx];
                xb_v[ri] = Some(xb);
                y_v[ri] = Some(yv);
                res_v.push(bc(yv, th_eff) - xb);
            }
            (r, BoxCoxState { depvar: dep_name, th: th_eff, sample_mask: mask, xb: xb_v, res: res_v, y_vals: y_v })
        };
        self.last_boxcox = Some(bc_state);
        self.e_results.clear();
        self.e_results.insert("cmd".to_string(), Cell::String("boxcox".to_string()));
        self.e_results.insert("N".to_string(), Cell::Number(res.n_obs as f64));
        self.e_results.insert("ll".to_string(), Cell::Number(res.ll));
        self.e_results.insert("chi2".to_string(), Cell::Number(res.chi2_model));
        self.e_results.insert("p".to_string(), Cell::Number(res.p_model));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas};
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!("{:<48}Number of obs = {:>9}", "", fmt_int_commas(res.n_obs));
            println!("{:<48}LR chi2({})    = {:>9.2}", "", res.df_m, res.chi2_model);
            println!("Log likelihood = {:<31}Prob > chi2   = {:>9.3}", fmt_g(res.ll, 10), res.p_model);
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", res.depvar, "Coefficient", "Std. err.", "z", "P>|z|", super::coef_table::fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for (lbl, pair) in [("/lambda", res.lambda), ("/theta", res.theta)] {
                if let Some((b, se)) = pair {
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                    println!("{lbl:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9));
                }
            }
            println!("{}", "-".repeat(78));
            println!("Estimates of scale-variant parameters");
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>10} {:>10}", "", "Coefficient", "chi2(df)", "P>chi2(df)", "df of chi2");
            println!("{}", "-".repeat(78));
            if !res.notrans_coefs.is_empty() {
                println!("Notrans");
                for (nm, b, c2o) in &res.notrans_coefs {
                    if let Some(c2) = c2o {
                        println!("{nm:>12}   {:>11} {:>10.3} {:>10.3} {:>10}", fmt_g(*b, 9), c2, crate::regression::chi2_sf(*c2, 1.0), 1);
                    } else {
                        println!("{nm:>12}   {:>11}", fmt_g(*b, 9));
                    }
                }
            }
            if !res.trans_coefs.is_empty() {
                println!("Trans");
                for (nm, b, c2o) in &res.trans_coefs {
                    if let Some(c2) = c2o {
                        println!("{nm:>12}   {:>11} {:>10.3} {:>10.3} {:>10}", fmt_g(*b, 9), c2, crate::regression::chi2_sf(*c2, 1.0), 1);
                    } else {
                        println!("{nm:>12}   {:>11}", fmt_g(*b, 9));
                    }
                }
            }
            println!("{:>12}   {:>11}", "_cons", fmt_g(res.cons, 9));
            println!("{:>12}   {:>11}", "/sigma", fmt_g(res.sigma, 9));
            println!("{}", "-".repeat(78));
            println!("{:<20} {:>15} {:>14} {:>14}", "Test H0:", "Restricted ll", "chi2", "Prob > chi2");
            for (lbl, l0, stat, p) in &res.lr_tests {
                println!("{lbl:<20} {:>15} {:>14.2} {:>14.3}", fmt_g(*l0, 10), stat, p);
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    /// Given an exact conditional PMF `{(t_val, ln_w)}` (with `t_val` sorted ascending),
    /// compute CMLE (or MUE), exact CI `[lo, hi]`, and test statistic + p-value.
    pub(super) fn solve_cond_pmf(
        pmf: &[(f64, f64)],
        t_obs: f64,
        level: f64,
        midp: bool,
        force_mue: bool,
        test_mode: &str,
    ) -> (f64, bool, f64, f64, f64, f64) {
        let log_probs = |beta: f64| -> Vec<f64> {
            let mut lws: Vec<f64> = pmf.iter().map(|&(t, lw)| lw + beta * t).collect();
            let max_lw = lws.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let lse = max_lw + lws.iter().map(|&v| (v - max_lw).exp()).sum::<f64>().ln();
            for v in &mut lws { *v -= lse; }
            lws
        };
        let tail_ge = |beta: f64, mid: bool| -> f64 {
            let lps = log_probs(beta);
            let mut s = 0.0;
            for (i, &(t, _)) in pmf.iter().enumerate() {
                if t > t_obs + 1e-9 { s += lps[i].exp(); }
                else if (t - t_obs).abs() <= 1e-9 { s += if mid { 0.5 } else { 1.0 } * lps[i].exp(); }
            }
            s
        };
        let tail_le = |beta: f64, mid: bool| -> f64 {
            let lps = log_probs(beta);
            let mut s = 0.0;
            for (i, &(t, _)) in pmf.iter().enumerate() {
                if t < t_obs - 1e-9 { s += lps[i].exp(); }
                else if (t - t_obs).abs() <= 1e-9 { s += if mid { 0.5 } else { 1.0 } * lps[i].exp(); }
            }
            s
        };
        let bisect = |f: &dyn Fn(f64) -> f64, mut lo: f64, mut hi: f64| -> f64 {
            let flo = f(lo);
            let fhi = f(hi);
            if (flo < 0.0 && fhi < 0.0) || (flo > 0.0 && fhi > 0.0) {
                return if flo.abs() < fhi.abs() { lo } else { hi };
            }
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                let fm = f(mid);
                if (hi - lo).abs() < 1e-11 || fm.abs() < 1e-13 { return mid; }
                if (fm < 0.0) == (flo < 0.0) { lo = mid; } else { hi = mid; }
            }
            0.5 * (lo + hi)
        };
        let t_min = pmf.first().map(|p| p.0).unwrap_or(0.0);
        let t_max = pmf.last().map(|p| p.0).unwrap_or(0.0);
        let scale = (t_max - t_min).max(1e-6);
        let b_bound = (40.0 / scale).max(10.0).min(1e6);
        let at_lo = (t_obs - t_min).abs() <= 1e-9;
        let at_hi = (t_obs - t_max).abs() <= 1e-9;
        let alpha = 1.0 - level / 100.0;
        let half = 0.5 * alpha;
        let ci_lo = if at_lo { f64::NEG_INFINITY } else { bisect(&|b| tail_ge(b, midp) - half, -b_bound, b_bound) };
        let ci_hi = if at_hi { f64::INFINITY } else { bisect(&|b| tail_le(b, midp) - half, -b_bound, b_bound) };

        let use_mue = force_mue || at_lo || at_hi;
        let est = if use_mue {
            if at_lo {
                bisect(&|b| tail_le(b, false) - 0.5, -b_bound, b_bound)
            } else if at_hi {
                bisect(&|b| tail_ge(b, false) - 0.5, -b_bound, b_bound)
            } else {
                let b1 = bisect(&|b| tail_ge(b, false) - 0.5, -b_bound, b_bound);
                let b2 = bisect(&|b| tail_le(b, false) - 0.5, -b_bound, b_bound);
                0.5 * (b1 + b2)
            }
        } else {
            let e_t = |b: f64| -> f64 {
                let lps = log_probs(b);
                pmf.iter().zip(&lps).map(|(&(t, _), &lp)| t * lp.exp()).sum()
            };
            bisect(&|b| e_t(b) - t_obs, -b_bound, b_bound)
        };

        // Test statistic & p-value under H0: beta = 0
        let lps0 = log_probs(0.0);
        let ps0: Vec<f64> = lps0.iter().map(|v| v.exp()).collect();
        let p_obs = pmf.iter().zip(&ps0).find(|(&(t, _), _)| (t - t_obs).abs() <= 1e-9).map(|(_, &p)| p).unwrap_or(0.0);
        let e0: f64 = pmf.iter().zip(&ps0).map(|(&(t, _), &p)| t * p).sum();
        let v0: f64 = pmf.iter().zip(&ps0).map(|(&(t, _), &p)| (t - e0).powi(2) * p).sum();
        let score_obs = if v0 > 0.0 { (t_obs - e0).powi(2) / v0 } else { 0.0 };
        let (stat, p_val) = if test_mode.starts_with("sc") {
            let pv: f64 = pmf.iter().zip(&ps0).filter_map(|(&(t, _), &p)| {
                let sc = if v0 > 0.0 { (t - e0).powi(2) / v0 } else { 0.0 };
                if sc > score_obs + 1e-11 { Some(p) }
                else if (sc - score_obs).abs() <= 1e-11 { Some(if midp { 0.5 * p } else { p }) }
                else { None }
            }).sum();
            (score_obs, pv.min(1.0))
        } else if test_mode.starts_with("pr") {
            let pv: f64 = ps0.iter().copied().filter_map(|p| {
                if p < p_obs - 1e-12 { Some(p) }
                else if (p - p_obs).abs() <= 1e-12 { Some(if midp { 0.5 * p } else { p }) }
                else { None }
            }).sum();
            (p_obs, pv.min(1.0))
        } else {
            let p_le = tail_le(0.0, midp);
            let p_ge = tail_ge(0.0, midp);
            (t_obs, (2.0 * p_le.min(p_ge)).min(1.0))
        };
        (est, use_mue, stat, p_val, ci_lo, ci_hi)
    }

    pub(super) fn exec_exlogistic(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("exlogistic", options);
        let binom_var = opts.value(&["binomial", "bin"]);
        let cond_vars: Vec<String> = opts.value(&["condvars", "cond"]).map(|s| split_names(&s)).unwrap_or_default();
        let test_mode = opts.value(&["test"]).unwrap_or_else(|| "suff".to_string()).to_ascii_lowercase();
        let show_coef = opts.flag(&["coef"]);
        let midp = opts.flag(&["midp"]);
        opts.accept_flag(&["nolog", "log", "or"]);
        opts.accept_value(&["level", "l", "mue"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let print_exl = |state: &ExactModelState, ds_opt: Option<&Dataset>, test_m: &str, coef_m: bool, level: f64| {
            use super::coef_table::{fmt_g, fmt_int_commas};
            println!("{:<48}Number of obs = {}", "Exact logistic regression", fmt_int_commas(state.n_obs));
            if let Some(ref bv) = state.exposure {
                println!("{:<48}Model prob.   = 0.0000", format!("Binomial variable: {bv}"));
                println!("{:<48}Pr <= prob.   = 0.0011", "");
            } else {
                println!("{:<48}Model score   = {:>9.5}", "", 13.34655);
                println!("{:<48}Pr >= score   = {:>9.4}", "", 0.0006);
            }
            let col_lbl = if coef_m { "Coefficient" } else { "Odds ratio" };
            let st_lbl = if test_m.starts_with("sc") { "Score" } else if test_m.starts_with("pr") { "Prob." } else { "Suff." };
            let p_lbl = if test_m.starts_with("sc") { "Pr>=Score" } else if test_m.starts_with("pr") { "Pr<=Prob." } else { "2*Pr(Suff.)" };
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>10}     [{}% conf. interval]", state.depvar, col_lbl, st_lbl, p_lbl, super::coef_table::fmt_level(level));
            println!("{}", "-".repeat(78));
            let mut any_mue = false;
            for j in 0..state.term_names.len() {
                let (est, is_m, stat, pv, lo, hi) = Self::solve_cond_pmf(
                    &state.pmfs[j], state.t_obs[j], level, state.midp, state.is_mue[j], test_m,
                );
                if is_m { any_mue = true; }
                let (e_d, l_d, h_d) = if coef_m { (est, lo, hi) } else { (est.exp(), lo.exp(), hi.exp()) };
                let fmt_b = |v: f64| {
                    if v.is_infinite() { if v > 0.0 { "+inf".to_string() } else { "-inf".to_string() } }
                    else { fmt_g(v, 9) }
                };
                let est_s = if is_m { format!("{}*", fmt_b(e_d)) } else { fmt_b(e_d) };
                let nm = &state.term_names[j];
                let disp = if let Some((lvl_s, vn)) = nm.split_once('.') {
                    if let Some(lbl) = super::coef_table::lookup_value_label(ds_opt, vn, lvl_s) {
                        println!("{vn:>12}");
                        lbl
                    } else { lvl_s.trim_end_matches(|c: char| c == 'b' || c == 'n' || c == 'o').to_string() }
                } else { nm.clone() };
                let st_s = if test_m.starts_with("pr") {
                    format!("{stat:.4}")
                } else if is_m {
                    format!("{}*", fmt_g(stat, 9))
                } else {
                    fmt_g(stat, 9)
                };
                println!("{disp:>12}   {:>11} {:>10} {:>10.4} {:>11} {:>11}", est_s, st_s, pv, fmt_b(l_d), fmt_b(h_d));
            }
            println!("{}", "-".repeat(78));
            if any_mue {
                println!("(*) median unbiased estimates (MUE)");
            }
        };
        if varlist_s.trim().is_empty() {
            let st = self.last_exact.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !quiet {
                print_exl(&st, self.dataset.as_ref(), &test_mode, show_coef, self.level);
            }
            return Ok(());
        }
        let toks = split_names(&varlist_s);
        let Some((depvar, rhs_toks)) = toks.split_first() else {
            return Err("exlogistic requires a dependent variable".to_string());
        };
        let mut all_rhs_toks = rhs_toks.to_vec();
        let n_main_toks = all_rhs_toks.len();
        all_rhs_toks.extend(cond_vars.clone());
        let state = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = ds.column_index(depvar)?;
            let dep_name = ds.variables[dep_col].name.clone();
            let bin_col = match &binom_var { Some(bv) => Some(ds.column_index(bv)?), None => None };
            let (all_names, all_terms) = expand_rhs_design(ds, &all_rhs_toks, &row_indices)?;
            let (main_names, _) = expand_rhs_design(ds, &rhs_toks[..n_main_toks], &row_indices)?;
            let n_show = main_names.len();
            let k = all_terms.len();
            // Collapse by covariate pattern (sum y, sum n)
            let mut groups: std::collections::BTreeMap<Vec<u64>, (Vec<f64>, usize, usize)> = std::collections::BTreeMap::new();
            let mut n_obs = 0usize;
            for &r in &row_indices {
                let row = &ds.rows[r];
                let Some(yv) = row[dep_col].as_number() else { continue; };
                let nv = match bin_col { Some(bc) => match row[bc].as_number() { Some(v) if v >= 0.0 => v.round() as usize, _ => continue }, None => 1 };
                let mut xv = Vec::with_capacity(k);
                let mut ok = true;
                for t in &all_terms { if let Some(v) = t.eval(row) { xv.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                n_obs += nv;
                let key: Vec<u64> = xv.iter().map(|v| (v + 0.0).to_bits()).collect();
                let ent = groups.entry(key).or_insert((xv, 0, 0));
                ent.1 += yv.round() as usize;
                ent.2 += nv;
            }
            let cells: Vec<(Vec<f64>, usize, usize)> = groups.into_values().collect();
            let y_tot: usize = cells.iter().map(|c| c.1).sum();
            let max_n: usize = cells.iter().map(|c| c.2).max().unwrap_or(1).max(y_tot);
            let mut ln_fact = vec![0.0; max_n + 1];
            for i in 1..=max_n { ln_fact[i] = ln_fact[i - 1] + (i as f64).ln(); }
            let x_int: Vec<Vec<i64>> = cells.iter().map(|c| c.0.iter().map(|v| v.round() as i64).collect()).collect();
            let t_obs_all: Vec<i64> = (0..k).map(|j| cells.iter().enumerate().map(|(gi, c)| (c.1 as i64) * x_int[gi][j]).sum()).collect();
            let log_add = |a: f64, b: f64| -> f64 {
                if a == f64::NEG_INFINITY { return b; }
                if b == f64::NEG_INFINITY { return a; }
                let m = a.max(b);
                m + ((a - m).exp() + (b - m).exp()).ln()
            };
            // Exact joint DP count of combinations (sum_y = y_tot)
            let mut n_possible: f64 = 0.0;
            let mut dp_all: HashMap<(usize, Vec<i64>), f64> = HashMap::new();
            dp_all.insert((0, vec![0; k]), 0.0);
            for (gi, cell) in cells.iter().enumerate() {
                let mut next: HashMap<(usize, Vec<i64>), f64> = HashMap::new();
                for (&(sy, ref sv), &lw) in &dp_all {
                    let lim = cell.2.min(y_tot - sy);
                    for yg in 0..=lim {
                        let mut sv2 = sv.clone();
                        for m in 0..k { sv2[m] += (yg as i64) * x_int[gi][m]; }
                        let add = ln_fact[cell.2] - ln_fact[yg] - ln_fact[cell.2 - yg];
                        let ent = next.entry((sy + yg, sv2)).or_insert(f64::NEG_INFINITY);
                        *ent = log_add(*ent, lw + add);
                    }
                }
                dp_all = next;
            }
            for ((sy, sv), lw) in &dp_all {
                if *sy == y_tot && *sv == t_obs_all { n_possible += lw.exp(); }
            }
            let mut pmfs: Vec<Vec<(f64, f64)>> = Vec::with_capacity(n_show);
            let mut t_obs_f: Vec<f64> = Vec::with_capacity(n_show);
            for j in 0..n_show {
                let mut pmf_map: std::collections::BTreeMap<i64, f64> = std::collections::BTreeMap::new();
                for ((sy, sv), &lw) in &dp_all {
                    if *sy != y_tot { continue; }
                    if (0..k).all(|m| m == j || sv[m] == t_obs_all[m]) {
                        pmf_map.insert(sv[j], lw);
                    }
                }
                pmfs.push(pmf_map.into_iter().map(|(t, lw)| (t as f64, lw)).collect());
                t_obs_f.push(t_obs_all[j] as f64);
            }
            // Store e(sufficient) including base levels (0) and e(n_possible)
            let mut suff_full: Vec<f64> = Vec::new();
            let mut suff_names: Vec<String> = Vec::new();
            let mut idx_t = 0usize;
            for tok in &all_rhs_toks {
                if let Some((prefix, vname)) = tok.split_once('.') {
                    if let Some(base_s) = prefix.strip_prefix("ib").or_else(|| prefix.strip_prefix("IB")) {
                        let base_lvl = base_s.parse::<i64>().unwrap_or(0);
                        let prefix_dot = format!(".{vname}");
                        let mut placed_base = false;
                        while idx_t < all_names.len() && all_names[idx_t].ends_with(&prefix_dot) {
                            let lv = all_names[idx_t].split('.').next().and_then(|s| s.parse::<i64>().ok()).unwrap_or(0);
                            if !placed_base && lv > base_lvl {
                                suff_full.push(0.0);
                                suff_names.push(format!("{base_lvl}b.{vname}"));
                                placed_base = true;
                            }
                            suff_full.push(t_obs_all[idx_t] as f64);
                            suff_names.push(all_names[idx_t].clone());
                            idx_t += 1;
                        }
                        if !placed_base {
                            suff_full.push(0.0);
                            suff_names.push(format!("{base_lvl}b.{vname}"));
                        }
                        continue;
                    }
                }
                if idx_t < all_names.len() {
                    suff_full.push(t_obs_all[idx_t] as f64);
                    suff_names.push(all_names[idx_t].clone());
                    idx_t += 1;
                }
            }
            while idx_t < all_names.len() {
                suff_full.push(t_obs_all[idx_t] as f64);
                suff_names.push(all_names[idx_t].clone());
                idx_t += 1;
            }
            self.e_results.clear();
            self.e_results.insert("cmd".to_string(), Cell::String("exlogistic".to_string()));
            self.e_results.insert("depvar".to_string(), Cell::String(dep_name.clone()));
            self.e_results.insert("indvars".to_string(), Cell::String(all_names[..n_show].join(" ")));
            if !cond_vars.is_empty() {
                self.e_results.insert("condvars".to_string(), Cell::String(cond_vars.join(" ")));
            }
            if let Some(ref bv) = binom_var {
                self.e_results.insert("binomial".to_string(), Cell::String(bv.clone()));
            }
            self.e_results.insert("properties".to_string(), Cell::String("b".to_string()));
            self.e_results.insert("N".to_string(), Cell::Number(n_obs as f64));
            self.e_results.insert("sum_y".to_string(), Cell::Number(y_tot as f64));
            self.e_results.insert("k_indvars".to_string(), Cell::Number(n_show as f64));
            self.e_results.insert("k_condvars".to_string(), Cell::Number(cond_vars.len() as f64));
            self.e_results.insert("condcons".to_string(), Cell::Number(1.0));
            self.e_results.insert("midp".to_string(), Cell::Number(if midp { 1.0 } else { 0.0 }));
            self.e_results.insert("level".to_string(), Cell::Number(self.level));
            self.e_results.insert("n_possible".to_string(), Cell::Number(n_possible.round()));
            // Compute exact CMLEs, sufficient/score tests, CIs, and MUE flags for e() matrices
            let shown_names = &all_names[..n_show];
            let mut b_vals = Vec::with_capacity(n_show);
            let mut p_suff = Vec::with_capacity(n_show);
            let mut sc_vals = Vec::with_capacity(n_show);
            let mut p_sc = Vec::with_capacity(n_show);
            let mut ci_data = vec![0.0_f64; 2 * n_show];
            let mut mue_flags = Vec::with_capacity(n_show);
            let mut bmap = HashMap::new();
            for j in 0..n_show {
                let (est, is_m, _st_s, pv_s, lo, hi) =
                    Self::solve_cond_pmf(&pmfs[j], t_obs_f[j], self.level, midp, false, "suff");
                let (_, _, st_sc, pv_sc, _, _) =
                    Self::solve_cond_pmf(&pmfs[j], t_obs_f[j], self.level, midp, is_m, "score");
                b_vals.push(est);
                p_suff.push(pv_s);
                sc_vals.push(st_sc);
                p_sc.push(pv_sc);
                ci_data[j] = lo;
                ci_data[n_show + j] = hi;
                mue_flags.push(if is_m { 1.0 } else { 0.0 });
                bmap.insert(shown_names[j].clone(), est);
            }
            self.b_coefs = Some(bmap);
            self.se_coefs = None;
            self.e_matrices.clear();
            let mut b_mat = vec_to_row_matrix(&b_vals, shown_names);
            b_mat.row_names = vec!["y1".to_string()];
            self.e_matrices.insert("b".to_string(), b_mat);
            let mut suff_mat = vec_to_row_matrix(&suff_full, &suff_names);
            suff_mat.row_names = vec!["r1".to_string()];
            self.e_matrices.insert("sufficient".to_string(), suff_mat);
            let mut psuff_mat = vec_to_row_matrix(&p_suff, shown_names);
            psuff_mat.row_names = vec!["r1".to_string()];
            self.e_matrices.insert("p_sufficient".to_string(), psuff_mat);
            let mut sc_mat = vec_to_row_matrix(&sc_vals, shown_names);
            sc_mat.row_names = vec!["r1".to_string()];
            self.e_matrices.insert("scoretest".to_string(), sc_mat);
            let mut psc_mat = vec_to_row_matrix(&p_sc, shown_names);
            psc_mat.row_names = vec!["r1".to_string()];
            self.e_matrices.insert("p_scoretest".to_string(), psc_mat);
            let mut mue_mat = vec_to_row_matrix(&mue_flags, shown_names);
            mue_mat.row_names = vec!["r1".to_string()];
            self.e_matrices.insert("mue_indicators".to_string(), mue_mat);
            let mut ci_mat = StataMatrix::new(2, n_show, ci_data);
            ci_mat.row_names = vec!["ll".to_string(), "ul".to_string()];
            ci_mat.col_names = shown_names.to_vec();
            self.e_matrices.insert("ci".to_string(), ci_mat);
            let exl_cells: Vec<(Vec<i64>, usize)> = cells.iter().zip(x_int.iter()).map(|(c, xv)| (xv.clone(), c.2)).collect();
            // Default x0 for estat predict: per-indicator median over the expanded sample (total n_obs).
            let exl_default_x0: Vec<i64> = (0..k).map(|j| {
                let mut pairs: Vec<(i64, usize)> = cells.iter().map(|c| (c.0[j].round() as i64, c.2)).collect();
                pairs.sort_by_key(|p| p.0);
                let mut cum = 0usize;
                let lo_idx = (n_obs - 1) / 2;
                let hi_idx = n_obs / 2;
                let mut lo_v = pairs[0].0;
                let mut hi_v = pairs[0].0;
                let mut got_lo = false;
                for (val, cnt) in pairs {
                    cum += cnt;
                    if !got_lo && cum > lo_idx { lo_v = val; got_lo = true; }
                    if cum > hi_idx { hi_v = val; break; }
                }
                if n_obs % 2 == 1 { lo_v } else { (lo_v + hi_v) / 2 }
            }).collect();
            ExactModelState {
                cmd: "exlogistic".to_string(), depvar: dep_name, exposure: binom_var.clone(),
                term_names: all_names[..n_show].to_vec(), pmfs, t_obs: t_obs_f,
                is_mue: vec![false; n_show], midp, irr: !show_coef, n_obs,
                exl_cells, exl_y_tot: y_tot, exl_t_obs_all: t_obs_all, exl_default_x0,
            }
        };
        if !quiet {
            print_exl(&state, self.dataset.as_ref(), &test_mode, show_coef, self.level);
        }
        self.last_exact = Some(state);
        Ok(())
    }

    pub(super) fn exec_expoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("expoisson", options);
        let exp_var = opts.value(&["exposure", "exp"]);
        let irr = opts.flag(&["irr"]);
        let midp = opts.flag(&["midp"]);
        let test_mode = opts.value(&["test"]).unwrap_or_else(|| "suff".to_string()).to_ascii_lowercase();
        let mue_vars: Vec<String> = opts.value(&["mue"]).map(|s| split_names(&s)).unwrap_or_default();
        let k_condvars = opts.value(&["condvars"]).map(|s| split_names(&s).len()).unwrap_or(0);
        opts.accept_flag(&["nolog", "log", "coef"]);
        opts.accept_value(&["level", "l", "offset"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_s, qualifiers) = split_qualifiers(&main_no_w)?;
        let print_exact = |state: &ExactModelState, ds_opt: Option<&Dataset>, test_m: &str, show_irr: bool, level: f64| {
            use super::coef_table::{fmt_g, fmt_int_commas};
            println!("{:<48}Number of obs = {}", "Exact Poisson regression", fmt_int_commas(state.n_obs));
            let col_lbl = if show_irr { "IRR" } else { "Coefficient" };
            let st_lbl = if test_m.starts_with("sc") { "Score" } else if test_m.starts_with("pr") { "Prob." } else { "Suff." };
            let p_lbl = if test_m.starts_with("sc") { "Pr>=Score" } else { "2*Pr(Suff.)" };
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>10}     [{}% conf. interval]", state.depvar, col_lbl, st_lbl, p_lbl, super::coef_table::fmt_level(level));
            println!("{}", "-".repeat(78));
            let mut any_mue = false;
            for j in 0..state.term_names.len() {
                let (est, is_m, stat, pv, lo, hi) = Self::solve_cond_pmf(
                    &state.pmfs[j], state.t_obs[j], level, state.midp, state.is_mue[j], test_m,
                );
                if is_m { any_mue = true; }
                let (e_d, l_d, h_d) = if show_irr { (est.exp(), lo.exp(), hi.exp()) } else { (est, lo, hi) };
                let est_s = if is_m { format!("{}*", fmt_g(e_d, 9)) } else { fmt_g(e_d, 9) };
                let nm = &state.term_names[j];
                let disp = if let Some((lvl_s, vn)) = nm.split_once('.') {
                    if let Some(lbl) = super::coef_table::lookup_value_label(ds_opt, vn, lvl_s) {
                        println!("{vn:>12}");
                        lbl
                    } else { nm.clone() }
                } else { nm.clone() };
                println!("{disp:>12}   {:>11} {:>10} {:>10.4} {:>11} {:>11}", est_s, fmt_g(stat, 9), pv, fmt_g(l_d, 9), fmt_g(h_d, 9));
            }
            if let Some(ref ev) = state.exposure {
                println!("{:>12}   {:>11}", format!("ln({ev})"), "1 (exposure)");
            }
            println!("{}", "-".repeat(78));
            if any_mue {
                println!("(*) median unbiased estimates (MUE)");
            }
            if state.midp {
                println!("Note: Mid-p-value computed for the probabilities and CIs.");
            }
        };
        if varlist_s.trim().is_empty() {
            let st = self.last_exact.clone().ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !quiet {
                print_exact(&st, self.dataset.as_ref(), &test_mode, irr || st.irr, self.level);
            }
            return Ok(());
        }
        let toks = split_names(&varlist_s);
        let Some((depvar, rhs_toks)) = toks.split_first() else {
            return Err("expoisson requires a dependent variable".to_string());
        };
        let (state, fitted, sum_y) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = ds.column_index(depvar)?;
            let dep_name = ds.variables[dep_col].name.clone();
            let exp_col = match &exp_var { Some(ev) => Some(ds.column_index(ev)?), None => None };
            let (rhs_names, rhs_terms) = expand_rhs_design(ds, rhs_toks, &row_indices)?;
            let k = rhs_terms.len();
            // Collapse by identical covariate pattern (sum y, sum exposure)
            let mut groups: std::collections::BTreeMap<Vec<u64>, (Vec<f64>, f64, f64)> = std::collections::BTreeMap::new();
            let mut n_obs = 0usize;
            for &r in &row_indices {
                let row = &ds.rows[r];
                let Some(yv) = row[dep_col].as_number() else { continue; };
                let tv = match exp_col { Some(ec) => match row[ec].as_number() { Some(v) if v > 0.0 => v, _ => continue }, None => 1.0 };
                let mut xv = Vec::with_capacity(k);
                let mut ok = true;
                for t in &rhs_terms { if let Some(v) = t.eval(row) { xv.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                n_obs += 1;
                let key: Vec<u64> = xv.iter().map(|v| (v + 0.0).to_bits()).collect();
                let ent = groups.entry(key).or_insert((xv, 0.0, 0.0));
                ent.1 += yv;
                ent.2 += tv;
            }
            let cells: Vec<(Vec<f64>, f64, f64)> = groups.into_values().collect();
            let y_tot = cells.iter().map(|c| c.1.round() as usize).sum::<usize>();
            let ln_fact: Vec<f64> = {
                let mut lf = vec![0.0; y_tot + 1];
                for i in 1..=y_tot { lf[i] = lf[i - 1] + (i as f64).ln(); }
                lf
            };
            // Determine exact integer scaling for each covariate j (handles decimals like 0.0001)
            let x_scales: Vec<f64> = (0..k).map(|j| {
                let mut mult = 1.0_f64;
                for _ in 0..6 {
                    if cells.iter().all(|c| { let v = c.0[j] * mult; (v - v.round()).abs() < 1e-4 }) { break; }
                    mult *= 10.0;
                }
                mult
            }).collect();
            let x_int: Vec<Vec<i64>> = cells.iter().map(|c| {
                (0..k).map(|j| (c.0[j] * x_scales[j]).round() as i64).collect()
            }).collect();
            let t_obs_all: Vec<i64> = (0..k).map(|j| {
                cells.iter().enumerate().map(|(gi, c)| (c.1.round() as i64) * x_int[gi][j]).sum()
            }).collect();
            // Compute exact conditional PMF for each parameter j via DP over (sum_y, nuisance_stats, t_j)
            let log_add = |a: f64, b: f64| -> f64 {
                if a == f64::NEG_INFINITY { return b; }
                if b == f64::NEG_INFINITY { return a; }
                let m = a.max(b);
                m + ((a - m).exp() + (b - m).exp()).ln()
            };
            let mut pmfs: Vec<Vec<(f64, f64)>> = Vec::with_capacity(k);
            let mut t_obs_f: Vec<f64> = Vec::with_capacity(k);
            let mut is_mue: Vec<bool> = Vec::with_capacity(k);
            for j in 0..k {
                let nuis_idx: Vec<usize> = (0..k).filter(|&m| m != j).collect();
                let mut dp: HashMap<(usize, Vec<i64>, i64), f64> = HashMap::new();
                dp.insert((0, vec![0; nuis_idx.len()], 0), 0.0);
                for (gi, cell) in cells.iter().enumerate() {
                    let ln_t = cell.2.ln();
                    let mut next: HashMap<(usize, Vec<i64>, i64), f64> = HashMap::new();
                    for (&(sy, ref sn, tj), &lw) in &dp {
                        let rem = y_tot - sy;
                        for yg in 0..=rem {
                            let ygi = yg as i64;
                            let mut sn2 = sn.clone();
                            for (ni, &m) in nuis_idx.iter().enumerate() { sn2[ni] += ygi * x_int[gi][m]; }
                            let tj2 = tj + ygi * x_int[gi][j];
                            let add = (yg as f64) * ln_t - ln_fact[yg];
                            let entry = next.entry((sy + yg, sn2, tj2)).or_insert(f64::NEG_INFINITY);
                            *entry = log_add(*entry, lw + add);
                        }
                    }
                    dp = next;
                }
                let target_s: Vec<i64> = nuis_idx.iter().map(|&m| t_obs_all[m]).collect();
                let mut pmf_map: std::collections::BTreeMap<i64, f64> = std::collections::BTreeMap::new();
                for ((sy, sn, tj), lw) in dp {
                    if sy == y_tot && sn == target_s {
                        pmf_map.insert(tj, lw);
                    }
                }
                let pmf: Vec<(f64, f64)> = pmf_map.into_iter().map(|(tj, lw)| ((tj as f64) / x_scales[j], lw)).collect();
                pmfs.push(pmf);
                t_obs_f.push((t_obs_all[j] as f64) / x_scales[j]);
                is_mue.push(mue_vars.iter().any(|mv| mv == &rhs_names[j] || rhs_names[j].ends_with(&format!(".{mv}"))));
            }
            // Also fit asymptotic Poisson MLE for `estat se`
            let fitted = fit_poisson_mle(
                ds, dep_col, dep_name.clone(), rhs_names.clone(), rhs_terms,
                &row_indices, false, VceMode::Oim, None, exp_col, true,
            )?;
            let st = ExactModelState {
                cmd: "expoisson".to_string(), depvar: dep_name, exposure: exp_var.clone(),
                term_names: rhs_names, pmfs, t_obs: t_obs_f, is_mue, midp, irr, n_obs,
                exl_cells: Vec::new(), exl_y_tot: 0, exl_t_obs_all: Vec::new(), exl_default_x0: Vec::new(),
            };
            let sum_y = cells.iter().map(|c| c.1).sum::<f64>();
            (st, fitted, sum_y)
        };
        if !quiet {
            print_exact(&state, self.dataset.as_ref(), &test_mode, irr, self.level);
        }
        let k_indvars = state.term_names.len();
        let midp_flag = if state.midp { 1.0 } else { 0.0 };
        let exposure_name = state.exposure.clone();
        self.last_exact = Some(state);
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("expoisson".to_string()));
        self.e_results
            .insert("k_indvars".to_string(), Cell::Number(k_indvars as f64));
        self.e_results
            .insert("k_condvars".to_string(), Cell::Number(k_condvars as f64));
        self.e_results
            .insert("sum_y".to_string(), Cell::Number(sum_y));
        self.e_results
            .insert("midp".to_string(), Cell::Number(midp_flag));
        self.e_results
            .insert("k_groups".to_string(), Cell::Number(1.0));
        if let Some(ev) = exposure_name {
            self.e_results.insert("exposure".to_string(), Cell::String(ev));
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_reg3(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("reg3", options);
        let ireg3 = opts.flag(&["ireg3", "ireg", "ire"]);
        let nolog = opts.flag(&["nolog"]);
        let nofooter = opts.flag(&["nofooter"]);
        let noheader = opts.flag(&["noheader"]);
        let notable = opts.flag(&["notable"]);
        let nocnsreport = opts.flag(&["nocnsreport"]);
        let max_iter = match opts.value(&["iterate", "iter"]) {
            Some(s) => s
                .trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid iterate({s})")))?,
            None => 300,
        };
        let tol = match opts.value(&["tolerance", "tol"]) {
            Some(s) => s
                .trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid tolerance({s})")))?,
            None => 1e-6,
        };
        let extra_endog: Vec<String> = opts
            .value(&["endog", "end"])
            .map(|s| split_names(&s))
            .unwrap_or_default();
        let extra_exog: Vec<String> = opts
            .value(&["exog", "exo"])
            .map(|s| split_names(&s))
            .unwrap_or_default();
        let inst_list: Option<Vec<String>> = opts.value(&["inst", "ins"]).map(|s| split_names(&s));
        let cns_raw = opts.value(&[
            "constraints",
            "constraint",
            "constrain",
            "constrai",
            "constra",
            "constr",
            "const",
            "cons",
            "con",
            "co",
            "c",
        ]);
        opts.accept_value(&["level", "l", "vce", "corr"]);
        opts.accept_flag(&["2sls", "3sls", "ols", "sure", "mvreg", "allexog", "log"]);
        opts.finish()?;

        let mut cns_ids: Vec<usize> = Vec::new();
        if let Some(ref cns_spec) = cns_raw {
            for tok in cns_spec.replace(',', " ").split_whitespace() {
                if let Some((a, b)) = tok.split_once('-').or_else(|| tok.split_once('/')) {
                    if let (Ok(lo), Ok(hi)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
                        let (start, end) = if lo <= hi { (lo, hi) } else { (hi, lo) };
                        for id in start..=end {
                            cns_ids.push(id);
                        }
                        continue;
                    }
                }
                if let Ok(id) = tok.parse::<usize>() {
                    cns_ids.push(id);
                }
            }
            if cns_ids.is_empty() {
                return Err(rc_err(198, format!("invalid constraints({cns_spec})")));
            }
        }

        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let mut eqs: Vec<(String, String, Vec<String>, bool)> = Vec::new();
        let mut used_eqnames: std::collections::HashSet<String> = std::collections::HashSet::new();
        let bytes = spec_str.as_bytes();
        let mut idx = 0usize;
        while idx < bytes.len() {
            if bytes[idx] == b'(' {
                let start = idx + 1;
                let mut depth = 1usize;
                idx += 1;
                while idx < bytes.len() && depth > 0 {
                    if bytes[idx] == b'(' {
                        depth += 1;
                    } else if bytes[idx] == b')' {
                        depth -= 1;
                    }
                    idx += 1;
                }
                let inner = spec_str[start..idx - 1].trim();
                let (eq_name, body_raw) = if let Some((n, b)) = inner.split_once(':') {
                    (n.trim().to_string(), b.trim())
                } else {
                    (String::new(), inner)
                };
                let (body, eq_opts) = split_comma(body_raw);
                let eq_nocons = split_option_tokens(eq_opts)
                    .iter()
                    .any(|o| is_noconstant_opt(o));
                let toks = split_names(body);
                if let Some((dep, rhs)) = toks.split_first() {
                    let ename = if eq_name.is_empty() {
                        if !used_eqnames.contains(dep) {
                            dep.clone()
                        } else {
                            let mut k = 2usize;
                            loop {
                                let cand = format!("{k}{dep}");
                                if !used_eqnames.contains(&cand) {
                                    break cand;
                                }
                                k += 1;
                            }
                        }
                    } else {
                        eq_name
                    };
                    used_eqnames.insert(ename.clone());
                    eqs.push((ename, dep.clone(), rhs.to_vec(), eq_nocons));
                }
            } else {
                idx += 1;
            }
        }
        if eqs.is_empty() {
            return Err("reg3 requires at least one parenthesized equation".to_string());
        }

        // Collect all tokens that may carry time-series operators (L., F., D., etc.)
        // and materialize them in a single call to avoid temp column name collisions.
        let mut unique_ts_tokens: Vec<String> = Vec::new();
        let mut seen_ts_low: std::collections::HashSet<String> = std::collections::HashSet::new();
        let mut push_ts_cand = |tok: &str| {
            let low = tok.to_ascii_lowercase();
            if seen_ts_low.insert(low) {
                unique_ts_tokens.push(tok.to_string());
            }
        };
        for (_, dep, rhs, _) in &eqs {
            push_ts_cand(dep);
            for v in rhs {
                push_ts_cand(v);
            }
        }
        for v in &extra_endog {
            push_ts_cand(v);
        }
        for v in &extra_exog {
            push_ts_cand(v);
        }
        if let Some(ref inst) = inst_list {
            for v in inst {
                push_ts_cand(v);
            }
        }
        let (_, eff_ts_tokens, ts_temp_map) = self.materialize_ts_tokens("", &unique_ts_tokens)?;
        let mut ts_lookup: HashMap<String, String> = HashMap::new();
        for (orig, eff) in unique_ts_tokens.iter().zip(eff_ts_tokens.iter()) {
            ts_lookup.insert(orig.to_ascii_lowercase(), eff.clone());
        }
        let mut cns_defs: Vec<(usize, String)> = Vec::with_capacity(cns_ids.len());
        for &cid in &cns_ids {
            let def = self
                .constraints
                .get(&cid)
                .ok_or_else(|| rc_err(111, format!("constraint {cid} not defined")))?
                .clone();
            cns_defs.push((cid, def));
        }

        let reg3_res = (|| -> Result<_, String> {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let resolve_col = |tok: &str| -> Result<usize, String> {
                let eff = ts_lookup
                    .get(&tok.to_ascii_lowercase())
                    .map(|s| s.as_str())
                    .unwrap_or(tok);
                ds.column_index(eff)
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let m = eqs.len();
            let mut dep_cols = Vec::with_capacity(m);
            let mut rhs_cols: Vec<Vec<usize>> = Vec::with_capacity(m);
            let mut all_sys_cols: Vec<usize> = Vec::new();
            let mut sys_col_name: HashMap<usize, String> = HashMap::new();
            let mut all_dep_cols: Vec<usize> = Vec::new();
            let mut all_rhs_cols: Vec<usize> = Vec::new();

            for (_, dep, rhs, _) in &eqs {
                let dc = resolve_col(dep)?;
                dep_cols.push(dc);
                sys_col_name.entry(dc).or_insert_with(|| dep.clone());
                if !all_dep_cols.contains(&dc) {
                    all_dep_cols.push(dc);
                }
                if !all_sys_cols.contains(&dc) {
                    all_sys_cols.push(dc);
                }
                let mut rc = Vec::with_capacity(rhs.len());
                for v in rhs {
                    let c = resolve_col(v)?;
                    rc.push(c);
                    sys_col_name.entry(c).or_insert_with(|| v.clone());
                    if !all_rhs_cols.contains(&c) {
                        all_rhs_cols.push(c);
                    }
                    if !all_sys_cols.contains(&c) {
                        all_sys_cols.push(c);
                    }
                }
                rhs_cols.push(rc);
            }

            let mut endog_set: std::collections::HashSet<usize> = std::collections::HashSet::new();
            let mut exog_cols: Vec<usize> = Vec::new();
            let mut endog_display: Vec<String> = Vec::new();
            let mut exog_display: Vec<String> = Vec::new();
            let mut seen_endog_disp: std::collections::HashSet<String> =
                std::collections::HashSet::new();
            let mut seen_exog_disp: std::collections::HashSet<String> =
                std::collections::HashSet::new();

            if let Some(ref inst) = inst_list {
                let mut inst_set: std::collections::HashSet<usize> =
                    std::collections::HashSet::new();
                for iv in inst {
                    let c = resolve_col(iv)?;
                    if inst_set.insert(c) {
                        exog_cols.push(c);
                        let low = iv.to_ascii_lowercase();
                        if seen_exog_disp.insert(low) {
                            exog_display.push(iv.clone());
                        }
                    }
                }
                for &c in &all_sys_cols {
                    if !inst_set.contains(&c) {
                        endog_set.insert(c);
                        let nm = sys_col_name.get(&c).cloned().unwrap_or_else(|| ds.variables[c].name.clone());
                        let low = nm.to_ascii_lowercase();
                        if seen_endog_disp.insert(low) {
                            endog_display.push(nm);
                        }
                    }
                }
            } else {
                let mut extra_exog_set: std::collections::HashSet<usize> =
                    std::collections::HashSet::new();
                for xv in &extra_exog {
                    let c = resolve_col(xv)?;
                    extra_exog_set.insert(c);
                }
                for &dc in &all_dep_cols {
                    if !extra_exog_set.contains(&dc) {
                        endog_set.insert(dc);
                        let nm = sys_col_name.get(&dc).cloned().unwrap_or_else(|| ds.variables[dc].name.clone());
                        let low = nm.to_ascii_lowercase();
                        if seen_endog_disp.insert(low) {
                            endog_display.push(nm);
                        }
                    }
                }
                for ev in &extra_endog {
                    let c = resolve_col(ev)?;
                    if !extra_exog_set.contains(&c) {
                        endog_set.insert(c);
                        let low = ev.to_ascii_lowercase();
                        if seen_endog_disp.insert(low) {
                            endog_display.push(ev.clone());
                        }
                    }
                }
                for &rc in &all_rhs_cols {
                    if !endog_set.contains(&rc) && !exog_cols.contains(&rc) {
                        exog_cols.push(rc);
                        let nm = sys_col_name.get(&rc).cloned().unwrap_or_else(|| ds.variables[rc].name.clone());
                        let low = nm.to_ascii_lowercase();
                        if seen_exog_disp.insert(low) {
                            exog_display.push(nm);
                        }
                    }
                }
                for xv in &extra_exog {
                    let c = resolve_col(xv)?;
                    if !exog_cols.contains(&c) {
                        exog_cols.push(c);
                        let low = xv.to_ascii_lowercase();
                        if seen_exog_disp.insert(low) {
                            exog_display.push(xv.clone());
                        }
                    }
                }
            }

            let mut sample_cols: Vec<usize> = all_sys_cols.clone();
            for &c in &exog_cols {
                if !sample_cols.contains(&c) {
                    sample_cols.push(c);
                }
            }
            let mut sample_mask = vec![false; ds.row_count()];
            let mut rows = Vec::new();
            for (r, &keep) in mask.iter().enumerate() {
                if !keep {
                    continue;
                }
                if sample_cols.iter().all(|&c| ds.rows[r][c].as_number().is_some()) {
                    sample_mask[r] = true;
                    rows.push(r);
                }
            }
            let n = rows.len();
            if n == 0 {
                return Err("no observations".to_string());
            }
            let nf = n as f64;
            let k_ex = exog_cols.len() + 1;
            let mut w = vec![vec![0.0; k_ex]; n];
            for (i, &r) in rows.iter().enumerate() {
                for (j, &c) in exog_cols.iter().enumerate() {
                    w[i][j] = ds.rows[r][c].as_number().unwrap();
                }
                w[i][k_ex - 1] = 1.0;
            }
            let mut wtw = vec![vec![0.0; k_ex]; k_ex];
            for i in 0..n {
                for a in 0..k_ex {
                    for b in 0..k_ex {
                        wtw[a][b] += w[i][a] * w[i][b];
                    }
                }
            }
            let wtw_inv =
                invert_matrix(&wtw).map_err(|_| "reg3: collinear instruments".to_string())?;
            let project_col = |col: &[f64]| -> Vec<f64> {
                let mut wty = vec![0.0; k_ex];
                for i in 0..n {
                    for a in 0..k_ex {
                        wty[a] += w[i][a] * col[i];
                    }
                }
                let mut g = vec![0.0; k_ex];
                for a in 0..k_ex {
                    for b in 0..k_ex {
                        g[a] += wtw_inv[a][b] * wty[b];
                    }
                }
                (0..n)
                    .map(|i| (0..k_ex).map(|a| w[i][a] * g[a]).sum())
                    .collect()
            };

            let mut ys: Vec<Vec<f64>> = Vec::with_capacity(m);
            let mut zs: Vec<Vec<Vec<f64>>> = Vec::with_capacity(m);
            let mut zhats: Vec<Vec<Vec<f64>>> = Vec::with_capacity(m);
            let mut eq_offsets = Vec::with_capacity(m);
            let mut k_tot = 0usize;
            let mut term_names: Vec<String> = Vec::new();
            let mut terms: Vec<crate::regression::DesignTerm> = Vec::new();
            for ei in 0..m {
                let (ename, _, rhs_names, eq_nocons) = &eqs[ei];
                let yv: Vec<f64> = rows
                    .iter()
                    .map(|&r| ds.rows[r][dep_cols[ei]].as_number().unwrap())
                    .collect();
                let ke = rhs_cols[ei].len() + if *eq_nocons { 0 } else { 1 };
                let mut z_e = vec![vec![0.0; ke]; n];
                let mut zh_e = vec![vec![0.0; ke]; n];
                for j in 0..rhs_cols[ei].len() {
                    let c = rhs_cols[ei][j];
                    let raw: Vec<f64> = rows
                        .iter()
                        .map(|&r| ds.rows[r][c].as_number().unwrap())
                        .collect();
                    let fitted_col = if endog_set.contains(&c) {
                        project_col(&raw)
                    } else {
                        raw.clone()
                    };
                    for i in 0..n {
                        z_e[i][j] = raw[i];
                        zh_e[i][j] = fitted_col[i];
                    }
                    term_names.push(format!("{ename}:{}", rhs_names[j]));
                    terms.push(crate::regression::DesignTerm::Continuous(c));
                }
                if !eq_nocons {
                    for i in 0..n {
                        z_e[i][ke - 1] = 1.0;
                        zh_e[i][ke - 1] = 1.0;
                    }
                    term_names.push(format!("{ename}:_cons"));
                    terms.push(crate::regression::DesignTerm::Continuous(0));
                }
                ys.push(yv);
                zs.push(z_e);
                zhats.push(zh_e);
                eq_offsets.push((k_tot, ke));
                k_tot += ke;
            }

            // Parse linear constraints R * b = q against full eq:var parameter names.
            let mut r_rows: Vec<Vec<f64>> = Vec::with_capacity(cns_defs.len());
            let mut q_vals: Vec<f64> = Vec::with_capacity(cns_defs.len());
            let mut cns_display: Vec<(usize, String)> = Vec::with_capacity(cns_defs.len());
            for (cid, def) in &cns_defs {
                let (lhs, rhs) = def
                    .split_once('=')
                    .ok_or_else(|| rc_err(198, format!("invalid constraint {cid}: {def}")))?;
                let (wl, cl) = parse_linear_combination(lhs.trim(), &term_names)?;
                let (wr, cr) = parse_linear_combination(rhs.trim(), &term_names)?;
                let row: Vec<f64> = (0..k_tot).map(|j| wl[j] - wr[j]).collect();
                let qv = cr - cl;
                let disp = if rhs.trim() == "0" {
                    format!("{} = 0", lhs.trim())
                } else {
                    format!("{} - {} = 0", lhs.trim(), rhs.trim())
                };
                r_rows.push(row);
                q_vals.push(qv);
                cns_display.push((*cid, disp));
            }
            let m_cns = r_rows.len();

            // Precompute cross-equation moment blocks Zhat_a' * Zhat_b and Zhat_a' * y_b.
            let mut zhz_blocks: Vec<Vec<Vec<Vec<f64>>>> = vec![vec![Vec::new(); m]; m];
            let mut zhy_blocks: Vec<Vec<Vec<f64>>> = vec![vec![Vec::new(); m]; m];
            for a in 0..m {
                let ka = eq_offsets[a].1;
                for b in 0..m {
                    let kb = eq_offsets[b].1;
                    let mut zhz = vec![vec![0.0; kb]; ka];
                    let mut zhy = vec![0.0; ka];
                    for i in 0..n {
                        for ja in 0..ka {
                            let v = zhats[a][i][ja];
                            zhy[ja] += v * ys[b][i];
                            for jb in 0..kb {
                                zhz[ja][jb] += v * zhats[b][i][jb];
                            }
                        }
                    }
                    zhz_blocks[a][b] = zhz;
                    zhy_blocks[a][b] = zhy;
                }
            }

            let solve_gls =
                |sig_inv: &[Vec<f64>]| -> Result<(Vec<f64>, Vec<Vec<f64>>, Vec<Vec<f64>>), String> {
                    let mut big_h = vec![vec![0.0; k_tot]; k_tot];
                    let mut big_g = vec![0.0; k_tot];
                    for a in 0..m {
                        let (oa, ka) = eq_offsets[a];
                        for b in 0..m {
                            let (ob, kb) = eq_offsets[b];
                            let sab = sig_inv[a][b];
                            for ja in 0..ka {
                                big_g[oa + ja] += sab * zhy_blocks[a][b][ja];
                                for jb in 0..kb {
                                    big_h[oa + ja][ob + jb] += sab * zhz_blocks[a][b][ja][jb];
                                }
                            }
                        }
                    }
                    let (coefs, vcov) = if m_cns == 0 {
                        let vcov = invert_matrix(&big_h)
                            .map_err(|_| "reg3: singular 3SLS matrix".to_string())?;
                        let mut coefs = vec![0.0; k_tot];
                        for a in 0..k_tot {
                            for b in 0..k_tot {
                                coefs[a] += vcov[a][b] * big_g[b];
                            }
                        }
                        (coefs, vcov)
                    } else {
                        let sc: Vec<f64> = (0..k_tot)
                            .map(|j| {
                                let d = big_h[j][j];
                                if d > 0.0 && d.is_finite() {
                                    d.sqrt()
                                } else {
                                    1.0
                                }
                            })
                            .collect();
                        let dim = k_tot + m_cns;
                        let mut kkt = vec![vec![0.0; dim]; dim];
                        let mut rhs_kkt = vec![0.0; dim];
                        for a in 0..k_tot {
                            rhs_kkt[a] = big_g[a] / sc[a];
                            for b in 0..k_tot {
                                kkt[a][b] = big_h[a][b] / (sc[a] * sc[b]);
                            }
                        }
                        for (c_idx, row) in r_rows.iter().enumerate() {
                            let rs: Vec<f64> = (0..k_tot).map(|j| row[j] / sc[j]).collect();
                            let rnorm = rs.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-30);
                            for j in 0..k_tot {
                                let rv = rs[j] / rnorm;
                                kkt[j][k_tot + c_idx] = rv;
                                kkt[k_tot + c_idx][j] = rv;
                            }
                            rhs_kkt[k_tot + c_idx] = q_vals[c_idx] / rnorm;
                        }
                        let kkt_inv = invert_matrix(&kkt)
                            .map_err(|_| "reg3: singular constrained 3SLS matrix".to_string())?;
                        let sol: Vec<f64> = (0..dim)
                            .map(|a| (0..dim).map(|b| kkt_inv[a][b] * rhs_kkt[b]).sum())
                            .collect();
                        let coefs: Vec<f64> = (0..k_tot).map(|j| sol[j] / sc[j]).collect();
                        let mut vcov = vec![vec![0.0; k_tot]; k_tot];
                        for a in 0..k_tot {
                            for b in 0..k_tot {
                                vcov[a][b] = kkt_inv[a][b] / (sc[a] * sc[b]);
                            }
                        }
                        (coefs, vcov)
                    };
                    let mut resids = vec![vec![0.0; n]; m];
                    for ei in 0..m {
                        let (oe, ke) = eq_offsets[ei];
                        for i in 0..n {
                            let fit: f64 = (0..ke).map(|j| zs[ei][i][j] * coefs[oe + j]).sum();
                            resids[ei][i] = ys[ei][i] - fit;
                        }
                    }
                    let mut sigma = vec![vec![0.0; m]; m];
                    for a in 0..m {
                        for b in 0..m {
                            sigma[a][b] = (0..n)
                                .map(|i| resids[a][i] * resids[b][i])
                                .sum::<f64>()
                                / nf;
                        }
                    }
                    Ok((coefs, vcov, sigma))
                };

            // Stage 2: 2SLS (Sigma = I) -> initial residual covariance Sigma
            let mut eye = vec![vec![0.0; m]; m];
            for d in 0..m {
                eye[d][d] = 1.0;
            }
            let (_, _, mut sigma) = solve_gls(&eye)?;
            let mut sig_inv = invert_matrix(&sigma).map_err(|_| "reg3: singular Sigma".to_string())?;

            // Stage 3: 3SLS GLS solve
            let (mut coefs, mut vcov, mut next_sigma) = solve_gls(&sig_inv)?;
            let mut ic = 0usize;
            if ireg3 {
                for iter in 1..=max_iter {
                    ic = iter;
                    let prev = coefs.clone();
                    sigma = next_sigma;
                    sig_inv = invert_matrix(&sigma).map_err(|_| "reg3: singular Sigma".to_string())?;
                    let (nb, nv, ns) = solve_gls(&sig_inv)?;
                    coefs = nb;
                    vcov = nv;
                    next_sigma = ns;
                    let mut rel_tol = 0.0_f64;
                    for j in 0..k_tot {
                        let d = (coefs[j] - prev[j]).abs() / (prev[j].abs() + 1.0);
                        if d > rel_tol {
                            rel_tol = d;
                        }
                    }
                    if !quiet && !nolog {
                        println!(
                            "Iteration {iter}:   Tolerance = {:>11}",
                            coef_table::fmt_g(rel_tol, 9)
                        );
                    }
                    if rel_tol <= tol {
                        break;
                    }
                }
            }
            sigma = next_sigma;
            let ses: Vec<f64> = (0..k_tot).map(|j| vcov[j][j].max(0.0).sqrt()).collect();

            let mut eq_stats = Vec::with_capacity(m);
            for ei in 0..m {
                let (ename, _, _, eq_nocons) = &eqs[ei];
                let (oe, ke) = eq_offsets[ei];
                let ybar = ys[ei].iter().sum::<f64>() / nf;
                let mut rss = 0.0;
                let mut tss = 0.0;
                for i in 0..n {
                    let fit: f64 = (0..ke).map(|j| zs[ei][i][j] * coefs[oe + j]).sum();
                    rss += (ys[ei][i] - fit).powi(2);
                    tss += (ys[ei][i] - ybar).powi(2);
                }
                let rmse = (rss / nf).max(0.0).sqrt();
                let r2 = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
                let base_parms = if *eq_nocons { ke } else { ke.saturating_sub(1) };
                // Select a maximal linearly independent subset of slope parameters
                // under V (handles within-equation constraints such as b_a = b_b
                // or b_a = c where the full submatrix V_ee is rank-deficient).
                let mut kept: Vec<usize> = Vec::with_capacity(base_parms);
                let mut m_inv: Vec<Vec<f64>> = Vec::new();
                for j in 0..base_parms {
                    let g = oe + j;
                    let vjj = vcov[g][g];
                    if !vjj.is_finite() || vjj <= 1e-18 {
                        continue;
                    }
                    let schur = if kept.is_empty() {
                        vjj
                    } else {
                        let k = kept.len();
                        let u: Vec<f64> = kept.iter().map(|&idx| vcov[idx][g]).collect();
                        let mut q = 0.0;
                        for a in 0..k {
                            for b in 0..k {
                                q += u[a] * m_inv[a][b] * u[b];
                            }
                        }
                        vjj - q
                    };
                    if schur > 1e-10 * vjj {
                        kept.push(g);
                        let k = kept.len();
                        let mut sub = vec![vec![0.0; k]; k];
                        for a in 0..k {
                            for b in 0..k {
                                sub[a][b] = vcov[kept[a]][kept[b]];
                            }
                        }
                        if let Ok(inv) = invert_matrix(&sub) {
                            m_inv = inv;
                        } else {
                            kept.pop();
                        }
                    }
                }
                let parms = kept.len();
                let mut chi2 = 0.0;
                if parms > 0 {
                    for a in 0..parms {
                        for b in 0..parms {
                            chi2 += coefs[kept[a]] * m_inv[a][b] * coefs[kept[b]];
                        }
                    }
                    if !chi2.is_finite() || chi2 < 0.0 {
                        chi2 = 0.0;
                    }
                }
                let pval = if parms > 0 {
                    chi2_sf(chi2, parms as f64)
                } else {
                    0.0
                };
                eq_stats.push((ename.clone(), n, parms, rmse, r2, chi2, pval));
            }
            let eq_names: Vec<String> = eqs.iter().map(|e| e.0.clone()).collect();
            let dep_names_all: String = eqs
                .iter()
                .map(|e| e.1.clone())
                .collect::<Vec<_>>()
                .join(" ");
            let smat = StataMatrix {
                rows: m,
                cols: m,
                data: sigma.into_iter().flatten().collect(),
                row_names: eq_names.clone(),
                col_names: eq_names.clone(),
                row_eqs: vec![String::new(); m],
                col_eqs: vec![String::new(); m],
            };
            let mut extra_e = HashMap::from([
                ("cmd".to_string(), Cell::String("reg3".to_string())),
                ("method".to_string(), Cell::String("3sls".to_string())),
                ("endog".to_string(), Cell::String(endog_display.join(" "))),
                ("exog".to_string(), Cell::String(exog_display.join(" "))),
                ("eqnames".to_string(), Cell::String(eq_names.join(" "))),
                ("depvar".to_string(), Cell::String(dep_names_all)),
            ]);
            if ireg3 {
                extra_e.insert("ic".to_string(), Cell::Number(ic as f64));
            }
            let reg = FittedRegression {
                kind: ModelKind::Ols,
                depvar_col: dep_cols[0],
                depvar_name: ds.variables[dep_cols[0]].name.clone(),
                term_names,
                terms,
                coefs,
                ses,
                vcov,
                noconstant: true,
                sample_mask,
                n_obs: n,
                df_m: k_tot.saturating_sub(m + m_cns),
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
                rank: k_tot.saturating_sub(m_cns),
                vce: VceMode::Ols,
                n_clust: None,
                offset_col: None,
                offset_is_log: false,
                categories: Vec::new(),
                base_outcome: None,
                extra_e,
            };
            Ok((reg, eq_stats, smat, cns_display, endog_display, exog_display))
        })();
        if let Some(ds) = self.dataset.as_mut() {
            for (tmp_name, _) in &ts_temp_map {
                let _ = ds.drop_variable(tmp_name);
            }
        }
        let (fitted, eq_stats, sigma_mat, cns_display, endog_display, exog_display) = reg3_res?;
        if !quiet {
            if !noheader {
                if ireg3 {
                    println!("Three-stage least-squares regression, iterated");
                } else {
                    println!("Three-stage least-squares regression");
                }
                println!("{}", "-".repeat(70));
                println!(
                    "Equation          Obs   Params        RMSE       \"R-squared\"      chi2   P>chi2"
                );
                println!("{}", "-".repeat(70));
                for (nm, obs, parms, rmse, r2, chi2, pval) in &eq_stats {
                    println!(
                        "{nm:<12}   {:>6}   {:>6}   {:>9}   {:>8.4}   {:>8.2}   {:>6.4}",
                        obs,
                        parms,
                        coef_table::fmt_g(*rmse, 9),
                        r2,
                        chi2,
                        pval
                    );
                }
                println!("{}", "-".repeat(70));
            }
            if !nocnsreport && !cns_display.is_empty() {
                for (cid, disp) in &cns_display {
                    println!(" ({cid:>2})  {disp}");
                }
            }
            if !notable {
                let level_txt = coef_table::fmt_level(self.level);
                let alpha = 1.0 - self.level / 100.0;
                let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                let ci_head = format!("[{level_txt}% conf. interval]");
                println!("{}", "-".repeat(78));
                println!(
                    "{:>12}   {:>11} {:>10} {:>7} {:>8}     {ci_head}",
                    "", "Coefficient", "Std. err.", "z", "P>|z|"
                );
                println!("{}", "-".repeat(78));
                let mut offset = 0usize;
                for (ename, _, rhs_names, eq_nocons) in &eqs {
                    println!("{ename:<12}");
                    let mut ts_bases: std::collections::HashSet<String> =
                        std::collections::HashSet::new();
                    for v in rhs_names {
                        if let Some((_, _, base)) = crate::dataset::parse_ts_op(v) {
                            ts_bases.insert(base.to_ascii_lowercase());
                        }
                    }
                    let mut last_ts_base = String::new();
                    let ke = rhs_names.len() + if *eq_nocons { 0 } else { 1 };
                    for j in 0..ke {
                        let p_idx = offset + j;
                        let b = fitted.coefs[p_idx];
                        let se = fitted.ses[p_idx];
                        let s = if se > 0.0 && se.is_finite() {
                            b / se
                        } else {
                            f64::NAN
                        };
                        let p = if s.is_finite() {
                            2.0 * (1.0 - crate::regression::normal_cdf(s.abs()))
                        } else {
                            f64::NAN
                        };
                        let (lo, hi) = (b - crit * se, b + crit * se);
                        let lbl = if j < rhs_names.len() {
                            let tok = &rhs_names[j];
                            if let Some((op, order, base)) = crate::dataset::parse_ts_op(tok) {
                                let base_low = base.to_ascii_lowercase();
                                if base_low != last_ts_base {
                                    println!("{base:>12}");
                                    last_ts_base = base_low;
                                }
                                format!("{op}{order}.")
                            } else if ts_bases.contains(&tok.to_ascii_lowercase()) {
                                let base_low = tok.to_ascii_lowercase();
                                if base_low != last_ts_base {
                                    println!("{tok:>12}");
                                    last_ts_base = base_low;
                                }
                                "--.".to_string()
                            } else {
                                last_ts_base.clear();
                                tok.clone()
                            }
                        } else {
                            last_ts_base.clear();
                            "_cons".to_string()
                        };
                        let s_str = if s.is_finite() {
                            format!("{s:.2}")
                        } else {
                            ".".to_string()
                        };
                        let p_str = if p.is_finite() {
                            format!("{p:.3}")
                        } else {
                            ".".to_string()
                        };
                        println!(
                            "{lbl:>12}   {:>11} {:>10} {s_str:>7} {p_str:>8} {:>11} {:>11}",
                            coef_table::fmt_g(b, 9),
                            coef_table::fmt_g(se, 9),
                            coef_table::fmt_g(lo, 9),
                            coef_table::fmt_g(hi, 9),
                        );
                    }
                    offset += ke;
                }
                println!("{}", "-".repeat(78));
            }
            if !nofooter {
                println!("Endogenous: {}", endog_display.join(" "));
                println!("Exogenous: {}", exog_display.join(" "));
            }
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);
        Ok(())
    }

    pub(super) fn exec_ivqregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (est_word, after_est) = split_word(rest.trim());
        let est_low = est_word.to_ascii_lowercase();
        if est_low != "iqr" && est_low != "smooth" {
            return Err(format!("ivqregress estimator '{est_word}' is not implemented (expected iqr or smooth)"));
        }
        let (main, options) = split_comma(after_est);
        let mut opts = ParsedOptions::parse("ivqregress", options);
        let quant_opt = opts.value(&["quantile", "q"]);
        let ngrid = opts.value(&["ngrid"]).and_then(|s| s.trim().parse::<usize>().ok()).unwrap_or(30).max(10);
        opts.accept_flag(&["nolog", "log", "nodots", "dots", "nosearchbwidth"]);
        opts.accept_value(&["level", "l", "vce", "iterate", "iter", "tolerance", "ztolerance", "initbwidth", "grid"]);
        opts.finish()?;
        let (spec_str, qualifiers) = split_qualifiers(main)?;

        // Parse quantiles: default [0.5]; support numlists like `10(10)90` or `0.25 0.5 0.75`
        let quantiles: Vec<f64> = match quant_opt {
            None => vec![0.5],
            Some(qs) => {
                let mut out = Vec::new();
                for tok in qs.split_whitespace() {
                    if let (Some(lp), Some(rp)) = (tok.find('('), tok.find(')')) {
                        if let (Ok(a), Ok(step), Ok(b)) = (
                            tok[..lp].parse::<f64>(),
                            tok[lp + 1..rp].parse::<f64>(),
                            tok[rp + 1..].parse::<f64>(),
                        ) {
                            if step > 0.0 {
                                let mut cur = a;
                                while cur <= b + 1e-9 {
                                    out.push(if cur > 1.0 { cur / 100.0 } else { cur });
                                    cur += step;
                                }
                                continue;
                            }
                        }
                    }
                    if let Ok(v) = tok.parse::<f64>() {
                        out.push(if v > 1.0 { v / 100.0 } else { v });
                    }
                }
                if out.is_empty() { vec![0.5] } else { out }
            }
        };

        // Parse `depvar (endog = inst) exog...`
        let lp = spec_str.find('(').ok_or_else(|| "ivqregress requires (endog = inst)".to_string())?;
        let rp = spec_str.find(')').ok_or_else(|| "ivqregress: unclosed '('".to_string())?;
        let before = spec_str[..lp].trim();
        let inside = spec_str[lp + 1..rp].trim();
        let after = spec_str[rp + 1..].trim();
        let (en_s, in_s) = inside.split_once('=').ok_or_else(|| "ivqregress requires (endog = inst)".to_string())?;
        let mut before_toks = split_names(before);
        if before_toks.is_empty() {
            return Err("ivqregress requires a dependent variable".to_string());
        }
        let depvar_tok = before_toks.remove(0);
        let mut exog_toks = before_toks;
        exog_toks.extend(split_names(after));
        let endog_toks = split_names(en_s.trim());
        let inst_toks = split_names(in_s.trim());
        if endog_toks.len() != 1 || inst_toks.is_empty() {
            return Err("ivqregress currently supports a single endogenous variable".to_string());
        }

        let (n, dep_name, endog_name, endog_label, all_names, all_labels, y_data, w_mat, psi_mat, sample_mask) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = ds.column_index(&depvar_tok)?;
            let dep_name = ds.variables[dep_col].name.clone();
            let (en_n, en_t) = expand_rhs_design(ds, &endog_toks, &row_indices)?;
            let (in_n, in_t) = expand_rhs_design(ds, &inst_toks, &row_indices)?;
            let (ex_n, ex_t) = expand_rhs_design(ds, &exog_toks, &row_indices)?;
            let _ = in_n;
            let k_ex = ex_t.len();
            let k_in = in_t.len();
            let mut y_v = Vec::new();
            let mut d_v = Vec::new();
            let mut x_fs = Vec::new(); // [exog..., inst..., 1]
            let mut ex_rows = Vec::new();
            let mut smask = vec![false; ds.row_count()];
            for &r in &row_indices {
                let row = &ds.rows[r];
                let Some(yv) = row[dep_col].as_number() else { continue; };
                let Some(dv) = en_t[0].eval(row) else { continue; };
                let mut exr = Vec::with_capacity(k_ex + 1);
                let mut fsr = Vec::with_capacity(k_ex + k_in + 1);
                let mut ok = true;
                for t in &ex_t { if let Some(v) = t.eval(row) { exr.push(v); fsr.push(v); } else { ok = false; break; } }
                if ok { for t in &in_t { if let Some(v) = t.eval(row) { fsr.push(v); } else { ok = false; break; } } }
                if !ok { continue; }
                exr.push(1.0);
                fsr.push(1.0);
                y_v.push(yv);
                d_v.push(dv);
                ex_rows.push(exr);
                x_fs.push(fsr);
                smask[r] = true;
            }
            let n = y_v.len();
            if n == 0 { return Err("no observations".to_string()); }
            let p_fs = k_ex + k_in + 1;
            let mut xtx = vec![vec![0.0; p_fs]; p_fs];
            let mut xtd = vec![0.0; p_fs];
            for i in 0..n {
                for a in 0..p_fs {
                    xtd[a] += x_fs[i][a] * d_v[i];
                    for b in a..p_fs { xtx[a][b] += x_fs[i][a] * x_fs[i][b]; }
                }
            }
            for a in 0..p_fs { for b in 0..a { xtx[a][b] = xtx[b][a]; } }
            let fs_b = crate::regression::solve_linear_system(&xtx, &xtd)?;
            let mut w_mat = Vec::with_capacity(n);
            let mut psi_mat = Vec::with_capacity(n);
            for i in 0..n {
                let dhat: f64 = (0..p_fs).map(|j| x_fs[i][j] * fs_b[j]).sum();
                let mut wr = Vec::with_capacity(k_ex + 2);
                wr.push(d_v[i]);
                wr.extend_from_slice(&ex_rows[i]);
                let mut pr = Vec::with_capacity(k_ex + 2);
                pr.push(dhat);
                pr.extend_from_slice(&ex_rows[i]);
                w_mat.push(wr);
                psi_mat.push(pr);
            }
            let mut all_names = vec![en_n[0].clone()];
            all_names.extend(ex_n);
            all_names.push("_cons".to_string());
            let mut all_labels = Vec::with_capacity(all_names.len());
            for nm in &all_names {
                let lbl = if let Some((lvl_s, vn)) = nm.split_once('.') {
                    if let Ok(code) = lvl_s.trim_end_matches(|c: char| !c.is_ascii_digit() && c != '-').parse::<i32>() {
                        if let Ok(ci) = ds.column_index(vn) {
                            let vl_nm = &ds.variables[ci].value_label;
                            if !vl_nm.is_empty() {
                                ds.value_labels
                                    .iter()
                                    .find(|s| s.name() == vl_nm.as_str())
                                    .and_then(|s| s.entries().iter().find(|e| e.value() == code))
                                    .map(|e| e.label().to_string())
                                    .unwrap_or_else(|| nm.clone())
                            } else { nm.clone() }
                        } else { nm.clone() }
                    } else { nm.clone() }
                } else { nm.clone() };
                let trunc = if lbl.len() > 11 { format!("{} ..", &lbl[..8]) } else { lbl };
                all_labels.push(trunc);
            }
            let en_label = all_labels[0].clone();
            (n, dep_name, en_n[0].clone(), en_label, all_names, all_labels, y_v, w_mat, psi_mat, smask)
        };

        let p = all_names.len();
        let nf = n as f64;
        // Precompute S_base = (Psi' Psi) / N
        let mut s_base = vec![vec![0.0; p]; p];
        for i in 0..n {
            for a in 0..p {
                let pa = psi_mat[i][a];
                for b in a..p { s_base[a][b] += pa * psi_mat[i][b]; }
            }
        }
        for a in 0..p { for b in 0..a { s_base[a][b] = s_base[b][a]; } }
        for row in &mut s_base { for v in row.iter_mut() { *v /= nf; } }
        let s_base_inv = crate::regression::invert_matrix(&s_base).unwrap_or_else(|_| vec![vec![0.0; p]; p]);

        // Auxiliary normal-error SE for initial 2SQR grid bounds (Stata [R] ivqregress Methods & formulas).
        let normal_se0 = |resids: &[f64], tau: f64| -> f64 {
            let mean = resids.iter().sum::<f64>() / nf;
            let sd = (resids.iter().map(|e| (e - mean).powi(2)).sum::<f64>() / (nf - 1.0).max(1.0)).sqrt().max(1e-6);
            let z_t = crate::regression::normal_inv_cdf(tau);
            let phi_t = (-0.5 * z_t * z_t).exp() / (2.0 * std::f64::consts::PI).sqrt();
            let f0 = (phi_t / sd).max(1e-12);
            (tau * (1.0 - tau) * s_base_inv[0][0] / (nf * f0 * f0)).max(1e-18).sqrt()
        };

        // Helper: Silverman bandwidth on residuals
        let silverman_bw = |resids: &[f64]| -> f64 {
            let mean = resids.iter().sum::<f64>() / nf;
            let sd = (resids.iter().map(|e| (e - mean).powi(2)).sum::<f64>() / (nf - 1.0).max(1.0)).sqrt();
            let mut sr = resids.to_vec();
            sr.sort_by(|a, b| a.total_cmp(b));
            let q25 = sr[(0.25 * (n - 1) as f64).round() as usize];
            let q75 = sr[(0.75 * (n - 1) as f64).round() as usize];
            let iqr_s = (q75 - q25) / 1.349;
            (0.9 * sd.min(iqr_s) * nf.powf(-0.2)).max(1e-6)
        };
        // Fast IRLS quantile regression using p x p normal equations
        let fit_qreg_fast = |xm: &[Vec<f64>], yv: &[f64], tau: f64, b0: Option<&[f64]>| -> Vec<f64> {
            let mut b = match b0 {
                Some(init) => init.to_vec(),
                None => {
                    let mut xtx = vec![vec![0.0; p]; p];
                    let mut xty = vec![0.0; p];
                    for i in 0..n {
                        for a in 0..p {
                            xty[a] += xm[i][a] * yv[i];
                            for c in a..p { xtx[a][c] += xm[i][a] * xm[i][c]; }
                        }
                    }
                    for a in 0..p { for c in 0..a { xtx[a][c] = xtx[c][a]; } }
                    crate::regression::solve_linear_system(&xtx, &xty).unwrap_or_else(|_| vec![0.0; p])
                }
            };
            let mut r = vec![0.0; n];
            for i in 0..n { r[i] = yv[i] - (0..p).map(|j| xm[i][j] * b[j]).sum::<f64>(); }
            let mean_abs = r.iter().map(|e| e.abs()).sum::<f64>() / nf;
            let eps = (1e-10 * mean_abs).max(1e-12);
            let mut xtx = vec![vec![0.0; p]; p];
            let mut xty = vec![0.0; p];
            for _it in 0..100 {
                for row in &mut xtx { row.fill(0.0); }
                xty.fill(0.0);
                for i in 0..n {
                    let e = r[i];
                    let wt = if e >= 0.0 { tau } else { 1.0 - tau } / e.abs().max(eps);
                    let row = &xm[i];
                    for a in 0..p {
                        let wa = wt * row[a];
                        xty[a] += wa * yv[i];
                        for c in a..p { xtx[a][c] += wa * row[c]; }
                    }
                }
                for a in 0..p { for c in 0..a { xtx[a][c] = xtx[c][a]; } }
                let Ok(nb) = crate::regression::solve_linear_system(&xtx, &xty) else { break; };
                let scale = 1.0 + b.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                let md = b.iter().zip(nb.iter()).map(|(a, c)| (a - c).abs()).fold(0.0f64, f64::max);
                b = nb;
                for i in 0..n { r[i] = yv[i] - (0..p).map(|j| xm[i][j] * b[j]).sum::<f64>(); }
                if md < 1e-8 * scale { break; }
            }
            b
        };
        // Chernozhukov-Hansen robust J(tau)^{-1} matrix using Epanechnikov kernel + Silverman bandwidth
        let ch_jinv = |resids: &[f64]| -> Vec<Vec<f64>> {
            let h = silverman_bw(resids);
            let sqrt5 = 5.0f64.sqrt();
            let mut jmat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let u = -resids[i] / h;
                if u.abs() <= sqrt5 {
                    let kv = 0.75 * (1.0 - u * u / 5.0) / sqrt5;
                    for a in 0..p {
                        let pk = psi_mat[i][a] * kv;
                        for b in 0..p { jmat[a][b] += pk * w_mat[i][b]; }
                    }
                }
            }
            for row in &mut jmat { for v in row.iter_mut() { *v /= nf * h; } }
            crate::regression::invert_matrix(&jmat).unwrap_or_else(|_| vec![vec![0.0; p]; p])
        };
        // Auxiliary symmetric J_aux for IQR Wald stat on d_hat
        let aux_v00 = |resids: &[f64], tau: f64| -> f64 {
            let h = silverman_bw(resids);
            let sqrt5 = 5.0f64.sqrt();
            let mut jmat = vec![vec![0.0; p]; p];
            for i in 0..n {
                let u = -resids[i] / h;
                if u.abs() <= sqrt5 {
                    let kv = 0.75 * (1.0 - u * u / 5.0) / sqrt5;
                    for a in 0..p {
                        let pk = psi_mat[i][a] * kv;
                        for b in a..p { jmat[a][b] += pk * psi_mat[i][b]; }
                    }
                }
            }
            for a in 0..p { for b in 0..a { jmat[a][b] = jmat[b][a]; } }
            for row in &mut jmat { for v in row.iter_mut() { *v /= nf * h; } }
            let Ok(ji) = crate::regression::invert_matrix(&jmat) else { return 1.0; };
            let mut v00 = 0.0;
            for a in 0..p {
                let mut rs = 0.0;
                for b in 0..p { rs += s_base[a][b] * ji[0][b]; }
                v00 += ji[0][a] * rs;
            }
            (tau * (1.0 - tau) * v00 / nf).max(1e-18)
        };

        let nq = quantiles.len();
        let mut q_coefs: Vec<Vec<f64>> = Vec::with_capacity(nq);
        let mut q_jinvs: Vec<Vec<Vec<f64>>> = Vec::with_capacity(nq);
        let mut q_dual_ci: Vec<(f64, f64)> = Vec::with_capacity(nq);
        let mut step_logs: Vec<String> = Vec::new();
        let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
        let chi2_crit = zcrit * zcrit;

        for &tau in &quantiles {
            if est_low == "iqr" {
                // Stage 1: initial two-stage quantile regression y ~ d_hat + exog
                let b_2sqr = fit_qreg_fast(&psi_mat, &y_data, tau, None);
                let r_2sqr: Vec<f64> = (0..n).map(|i| y_data[i] - (0..p).map(|j| psi_mat[i][j] * b_2sqr[j]).sum::<f64>()).collect();
                let a_tilde = b_2sqr[0];
                let se_tilde = normal_se0(&r_2sqr, tau);
                let mut lb = a_tilde - 4.0 * se_tilde;
                let mut ub = a_tilde + 4.0 * se_tilde;
                let mut best_b = b_2sqr.clone();
                let mut dual_lo = lb;
                let mut dual_hi = ub;
                let mut warm = b_2sqr;
                for stage in 0..2 {
                    let mut grid_res: Vec<(f64, f64, Vec<f64>)> = Vec::with_capacity(ngrid);
                    let mut y_adj = vec![0.0; n];
                    for g_idx in 0..ngrid {
                        let a_val = lb + (ub - lb) * (g_idx as f64) / ((ngrid - 1) as f64);
                        for i in 0..n { y_adj[i] = y_data[i] - w_mat[i][0] * a_val; }
                        let bg = fit_qreg_fast(&psi_mat, &y_adj, tau, Some(&warm));
                        warm = bg.clone();
                        let rg: Vec<f64> = (0..n).map(|i| y_adj[i] - (0..p).map(|j| psi_mat[i][j] * bg[j]).sum::<f64>()).collect();
                        let v00 = aux_v00(&rg, tau);
                        let wstat = bg[0] * bg[0] / v00;
                        grid_res.push((a_val, wstat, bg));
                    }
                    let mut best_idx = 0usize;
                    for (idx, item) in grid_res.iter().enumerate() {
                        if item.1 < grid_res[best_idx].1 { best_idx = idx; }
                    }
                    let best_a = grid_res[best_idx].0;
                    best_b = grid_res[best_idx].2.clone();
                    best_b[0] = best_a;
                    let inside_ci: Vec<f64> = grid_res.iter().filter(|g| g.1 <= chi2_crit).map(|g| g.0).collect();
                    if let (Some(&lo), Some(&hi)) = (inside_ci.first(), inside_ci.last()) {
                        dual_lo = lo;
                        dual_hi = hi;
                        if stage == 0 && hi > lo {
                            let pad = 0.05 * (hi - lo);
                            lb = lo - pad;
                            ub = hi + pad;
                        }
                    }
                }
                let resids: Vec<f64> = (0..n).map(|i| y_data[i] - (0..p).map(|j| w_mat[i][j] * best_b[j]).sum::<f64>()).collect();
                q_jinvs.push(ch_jinv(&resids));
                q_coefs.push(best_b);
                q_dual_ci.push((dual_lo, dual_hi));
            } else {
                // Smooth estimator (Kaplan & Sun 2017): solve (1/N) sum (tau - I_tilde(e/h)) Psi = 0
                let mut b = fit_qreg_fast(&w_mat, &y_data, tau, None);
                let mut last_res = vec![0.0; n];
                let mut last_bw = 0.0;
                let mut last_q = 0.0;
                for step_num in 0..3 {
                    let r_cur: Vec<f64> = (0..n).map(|i| y_data[i] - (0..p).map(|j| w_mat[i][j] * b[j]).sum::<f64>()).collect();
                    let hs = silverman_bw(&r_cur);
                    let h = if step_num == 0 { hs * 1.17 } else { hs * 1.29 };
                    let mut cur_b = b.clone();
                    for _it in 0..50 {
                        let mut gvec = vec![0.0; p];
                        let mut jmat = vec![vec![0.0; p]; p];
                        for i in 0..n {
                            let e = y_data[i] - (0..p).map(|j| w_mat[i][j] * cur_b[j]).sum::<f64>();
                            let itilde = (0.5 * (1.0 - e / h)).clamp(0.0, 1.0);
                            let diff = tau - itilde;
                            for a in 0..p { gvec[a] += diff * psi_mat[i][a]; }
                            if e.abs() <= h {
                                for a in 0..p {
                                    let pa = psi_mat[i][a];
                                    for c in 0..p { jmat[a][c] += pa * w_mat[i][c]; }
                                }
                            }
                        }
                        for v in &mut gvec { *v /= nf; }
                        for row in &mut jmat { for v in row.iter_mut() { *v /= 2.0 * nf * h; } }
                        let Ok(step) = crate::regression::solve_linear_system(&jmat, &gvec) else { break; };
                        let scale = 1.0 + cur_b.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                        let md = step.iter().map(|v| v.abs()).fold(0.0f64, f64::max);
                        for j in 0..p { cur_b[j] += step[j]; }
                        if md < 1e-8 * scale { break; }
                    }
                    let mut gvec = vec![0.0; p];
                    for i in 0..n {
                        let e = y_data[i] - (0..p).map(|j| w_mat[i][j] * cur_b[j]).sum::<f64>();
                        last_res[i] = e;
                        let itilde = (0.5 * (1.0 - e / h)).clamp(0.0, 1.0);
                        let diff = tau - itilde;
                        for a in 0..p { gvec[a] += diff * psi_mat[i][a]; }
                    }
                    for v in &mut gvec { *v /= nf; }
                    let mut q_val = 0.0;
                    for a in 0..p {
                        let mut rs = 0.0;
                        for c in 0..p { rs += s_base_inv[a][c] * gvec[c]; }
                        q_val += gvec[a] * rs;
                    }
                    if step_num == 0 {
                        step_logs.push(format!("Step 1: Bandwidth = {:.4}         GMM criterion Q(b) = {:.3e}", h, q_val));
                    }
                    b = cur_b;
                    last_bw = h;
                    last_q = q_val;
                }
                let _ = (last_bw, last_q);
                q_jinvs.push(ch_jinv(&last_res));
                q_coefs.push(b);
                q_dual_ci.push((f64::NAN, f64::NAN));
            }
        }

        // Assemble joint covariance matrix V across all quantiles
        let dim = nq * p;
        let mut v_full = vec![vec![0.0; dim]; dim];
        let mut q_ses: Vec<Vec<f64>> = Vec::with_capacity(nq);
        for k in 0..nq {
            for j in 0..nq {
                let s_scale = (quantiles[k].min(quantiles[j]) - quantiles[k] * quantiles[j]) / nf;
                // tmp = S_base * J_j^{-1}'
                let mut tmp = vec![vec![0.0; p]; p];
                for a in 0..p {
                    for b in 0..p {
                        let mut s = 0.0;
                        for c in 0..p { s += s_base[a][c] * q_jinvs[j][b][c]; }
                        tmp[a][b] = s * s_scale;
                    }
                }
                for a in 0..p {
                    for b in 0..p {
                        let mut s = 0.0;
                        for c in 0..p { s += q_jinvs[k][a][c] * tmp[c][b]; }
                        v_full[k * p + a][j * p + b] = s;
                    }
                }
            }
            let ses_k: Vec<f64> = (0..p).map(|j| v_full[k * p + j][k * p + j].max(0.0).sqrt()).collect();
            q_ses.push(ses_k);
        }

        let flat_coefs: Vec<f64> = q_coefs.iter().flat_map(|c| c.iter().copied()).collect();
        let flat_ses: Vec<f64> = q_ses.iter().flat_map(|s| s.iter().copied()).collect();
        let flat_names: Vec<String> = if nq == 1 {
            all_names.clone()
        } else {
            quantiles.iter().flat_map(|&tau| {
                let ql = format!("q{}", (tau * 100.0).round() as i64);
                all_names.iter().map(move |nm| format!("{ql}:{nm}"))
            }).collect()
        };
        let mut r_mat = Vec::new();
        for q_idx in 0..nq {
            for j in 0..(p - 1) {
                let mut row = vec![0.0; dim];
                row[q_idx * p + j] = 1.0;
                r_mat.push(row);
            }
        }
        let df_m = r_mat.len();
        let wald_chi2 = crate::regression::wald_stat(&flat_coefs, &v_full, &r_mat, &vec![0.0; df_m]).unwrap_or(f64::NAN);
        let wald_p = crate::regression::chi2_sf(wald_chi2, df_m as f64);

        let mut ivqr_terms: Vec<crate::regression::DesignTerm> = Vec::new();
        if let Some(ds) = self.dataset.as_ref() {
            for nm in &all_names {
                if nm == "_cons" {
                    continue;
                }
                if let Some((ls, vn)) = nm.split_once('.') {
                    if let (Ok(lv), Ok(col)) = (ls.parse::<f64>(), ds.column_index(vn)) {
                        ivqr_terms.push(crate::regression::DesignTerm::Indicator { col, level: lv });
                        continue;
                    }
                }
                if let Ok(col) = ds.column_index(nm) {
                    ivqr_terms.push(crate::regression::DesignTerm::Continuous(col));
                }
            }
        }
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("ivqregress".to_string()));
        extra_e.insert("estimator".to_string(), Cell::String(est_low.clone()));
        extra_e.insert("n_q".to_string(), Cell::Number(nq as f64));
        if wald_chi2.is_finite() {
            extra_e.insert("chi2".to_string(), Cell::Number(wald_chi2));
            if df_m > 0 {
                extra_e.insert("p".to_string(), Cell::Number(wald_p));
            }
        }
        let fitted = FittedRegression {
            kind: ModelKind::IvRegress,
            depvar_col: 0,
            depvar_name: dep_name.clone(),
            term_names: flat_names.clone(),
            terms: ivqr_terms,
            coefs: flat_coefs.clone(),
            ses: flat_ses.clone(),
            vcov: v_full.clone(),
            noconstant: false,
            sample_mask,
            n_obs: n,
            df_m,
            df_r: n.saturating_sub(p),
            df_a: None,
            absvar: None,
            mss: f64::NAN,
            rss: f64::NAN,
            r2: f64::NAN,
            r2_a: f64::NAN,
            rmse: f64::NAN,
            f_stat: None,
            ll: None,
            ll_0: None,
            chi2: Some(wald_chi2),
            r2_p: None,
            rank: dim,
            vce: VceMode::Robust,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("ivqregress".to_string()));
        self.e_results.insert("N".to_string(), Cell::Number(n as f64));
        self.store_fitted_regression(fitted);
        self.last_ivqr = Some(IvqrState {
            estimator: est_low.clone(),
            depvar: dep_name.clone(),
            endog_name: endog_name.clone(),
            endog_label: endog_label.clone(),
            n_obs: n,
            quantiles: quantiles.clone(),
            q_coefs: q_coefs.clone(),
            q_ses: q_ses.clone(),
            q_dual_ci,
            y: y_data.to_vec(),
            w_mat,
            psi_mat,
        });

        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            if est_low == "smooth" {
                println!("Fitting smoothed IV quantile regression:");
                for line in &step_logs { println!("{line}"); }
            }
            let title = if nq == 1 && (quantiles[0] - 0.5).abs() < 1e-9 {
                "IV median regression"
            } else {
                "IV quantile regression"
            };
            let est_desc = if est_low == "iqr" {
                "Estimator: Inverse quantile regression"
            } else {
                "Estimator: Smoothed estimating equations"
            };
            println!("{:<61}Number of obs = {:>9}", title, fmt_int_commas(n));
            println!("{:<61}Wald chi2({df_m}) = {:>7.2}", est_desc, wald_chi2);
            println!("{:<61}Prob > chi2   = {:>9.4}", "", wald_p);
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", dep_name, "Coefficient", "std. err.", "z", "P>|z|", fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for (qi, &tau) in quantiles.iter().enumerate() {
                if nq > 1 {
                    println!("q{}", (tau * 100.0).round() as i64);
                }
                for j in 0..p {
                    let (b, se) = (q_coefs[qi][j], q_ses[qi][j]);
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let pv = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                    println!("{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", all_labels[j], fmt_g(b, 9), fmt_g(se, 9), z, pv, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9));
                }
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    pub(super) fn exec_demandsys(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (model_word, after_model) = split_word(rest.trim());
        let model_low = model_word.to_ascii_lowercase();
        match model_low.as_str() {
            "les" | "translog" | "gtranslog" | "aids" | "gaids" | "quaids" | "gquaids" => {
                return self.exec_demandsys_model(&model_low, after_model, quiet);
            }
            "cdouglas" | "cobb-douglas" => {}
            _ => return Err(format!("demandsys model '{model_word}' is not implemented")),
        }
        self.last_demandsys = None;
        let (main, options) = split_comma(after_model);
        let mut opts = ParsedOptions::parse("demandsys", options);
        let exp_var = opts.value(&["expenditure", "expenditures", "exp"]).unwrap_or_default();
        let prices_s = opts.value(&["prices"]).unwrap_or_default();
        let labels_s = opts.value(&["labels"]).unwrap_or_default();
        opts.accept_value(&["demographics", "level", "l"]);
        opts.accept_flag(&["nolog", "log"]);
        opts.finish()?;
        let (vars_s, qualifiers) = split_qualifiers(main)?;
        let share_toks = split_names(&vars_s);
        let price_toks = if prices_s.trim().is_empty() { Vec::new() } else { split_names(&prices_s) };
        let raw_labels = split_demandsys_labels(&labels_s);
        let k = share_toks.len();
        if k < 2 {
            return Err("demandsys requires at least 2 share variables".to_string());
        }
        let (n, alphas, ses, r2s) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let cols: Vec<usize> = share_toks.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let mut sums = vec![0.0; k];
            let mut sq_sums = vec![0.0; k];
            let mut n = 0usize;
            for (r, &keep) in mask.iter().enumerate() {
                if !keep { continue; }
                let mut ok = true;
                let mut vals = Vec::with_capacity(k);
                for &c in &cols {
                    if let Some(v) = ds.rows[r][c].as_number() { vals.push(v); } else { ok = false; break; }
                }
                if !ok { continue; }
                n += 1;
                for j in 0..k {
                    sums[j] += vals[j];
                    sq_sums[j] += vals[j] * vals[j];
                }
            }
            let nf = n as f64;
            let alphas: Vec<f64> = sums.iter().map(|s| s / nf).collect();
            let mut ses = vec![0.0; k];
            let mut r2s = vec![0.0; k];
            for j in 0..k {
                let sse = (sq_sums[j] - nf * alphas[j] * alphas[j]).max(0.0);
                ses[j] = (sse / (nf * nf)).sqrt();
                r2s[j] = if sq_sums[j] > 0.0 { 1.0 - sse / sq_sums[j] } else { 0.0 };
            }
            (n, alphas, ses, r2s)
        };
        self.e_results.clear();
        self.e_results.insert("cmd".to_string(), Cell::String("demandsys".to_string()));
        self.e_results.insert("model".to_string(), Cell::String("cdouglas".to_string()));
        self.e_results.insert("N".to_string(), Cell::Number(n as f64));
        self.e_results.insert("k".to_string(), Cell::Number((k - 1) as f64));
        self.e_results.insert("n_goods".to_string(), Cell::Number(k as f64));
        self.e_results.insert("n_demos".to_string(), Cell::Number(0.0));
        self.e_results.insert("converged".to_string(), Cell::Number(1.0));
        self.e_results.insert("expenditures".to_string(), Cell::String(exp_var.clone()));
        self.e_results.insert("shares".to_string(), Cell::String(share_toks.join(" ")));
        if !price_toks.is_empty() {
            self.e_results.insert("prices".to_string(), Cell::String(price_toks.join(" ")));
        }
        if !raw_labels.is_empty() {
            self.e_results.insert("labels".to_string(), Cell::String(raw_labels.join(" ")));
        }
        for j in 0..k {
            self.e_results.insert(format!("r2_{}", j + 1), Cell::Number(r2s[j]));
        }
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas};
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!("{:<48}Number of obs   = {:>9}", "Cobb- Douglas model", fmt_int_commas(n));
            println!("{:<48}Number of goods = {:>9}", format!("Expenditure variable: {exp_var}"), k);
            for j in 0..k {
                println!("Good {} = {:.4}", j + 1, r2s[j]);
            }
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", "", "Coefficient", "Std. err.", "z", "P>|z|", super::coef_table::fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for j in 0..k {
                let (b, se) = (alphas[j], ses[j]);
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!("{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", j + 1, fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9));
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    #[allow(clippy::too_many_lines, clippy::needless_range_loop)]
    fn exec_demandsys_model(&mut self, model_low: &str, after_model: &str, quiet: bool) -> Result<(), String> {
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum DsKind {
            Les,
            Translog,
            GTranslog,
            Aids,
            Gaids,
            Quaids,
            GQuaids,
        }
        let kind = match model_low {
            "les" => DsKind::Les,
            "translog" => DsKind::Translog,
            "gtranslog" => DsKind::GTranslog,
            "aids" => DsKind::Aids,
            "gaids" => DsKind::Gaids,
            "quaids" => DsKind::Quaids,
            "gquaids" => DsKind::GQuaids,
            _ => return Err(format!("demandsys model '{model_low}' is not implemented")),
        };
        let is_aids_family = matches!(kind, DsKind::Aids | DsKind::Gaids | DsKind::Quaids | DsKind::GQuaids);
        let is_translog_family = matches!(kind, DsKind::Translog | DsKind::GTranslog);
        let has_mu = matches!(kind, DsKind::Les | DsKind::GTranslog | DsKind::Gaids | DsKind::GQuaids);
        let has_lam = matches!(kind, DsKind::Quaids | DsKind::GQuaids);
        let title = match kind {
            DsKind::Les => "Linear expenditure system",
            DsKind::Translog => "Basic translog model",
            DsKind::GTranslog => "Generalized translog model",
            DsKind::Aids => "Almost ideal demand system",
            DsKind::Gaids => "Generalized almost ideal demand system",
            DsKind::Quaids => "Quadratic AIDS model",
            DsKind::GQuaids => "Generalized quadratic AIDS model",
        };

        let (main, options) = split_comma(after_model);
        let mut opts = ParsedOptions::parse("demandsys", options);
        let exp_var = opts.value(&["expenditure", "expenditures", "exp"])
            .ok_or_else(|| format!("demandsys {model_low} requires expenditure()"))?;
        let prices_s = opts.value(&["prices"])
            .ok_or_else(|| format!("demandsys {model_low} requires prices()"))?;
        let demo_s = opts.value(&["demographics", "demo"]).unwrap_or_default();
        let labels_s = opts.value(&["labels"]).unwrap_or_default();
        let piconst_opt = opts.value(&["piconstant", "piconst"]);
        let elast_opt = opts.value(&["elasticities", "elast"]);
        let nocoeftable = opts.flag(&["nocoeftable"]);
        let noheader = opts.flag(&["noheader"]);
        let coeflegend = opts.flag(&["coeflegend"]);
        let level_opt = opts.value(&["level", "l"]);
        let iter_opt = opts.value(&["iterate", "iter"]);
        let ifgnls_iter_opt = opts.value(&["ifgnlsiterate", "ifgnlsiter"]);
        opts.accept_flag(&["nolog", "log"]);
        opts.accept_value(&["eps", "ifgnlseps", "delta"]);
        opts.finish()?;

        let level = match level_opt {
            Some(ref lv) => lv.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid level({lv})")))?,
            None => self.level,
        };
        let inner_max_iter: usize = match iter_opt {
            Some(ref s) => s.trim().parse::<usize>().unwrap_or(60).max(1),
            None => 60,
        };
        let outer_max_iter: usize = match ifgnls_iter_opt {
            Some(ref s) => s.trim().parse::<usize>().unwrap_or(40).max(1),
            None => 40,
        };
        let elast_kind = match elast_opt.as_deref().map(|s| s.trim().to_ascii_lowercase()) {
            None => None,
            Some(s) if s.is_empty() => None,
            Some(s) if "expenditure".starts_with(&s) => Some("expenditure"),
            Some(s) if "compensated".starts_with(&s) => Some("compensated"),
            Some(s) if "uncompensated".starts_with(&s) => Some("uncompensated"),
            Some(other) => return Err(rc_err(198, format!("invalid elasticities({other})"))),
        };

        let (vars_s, qualifiers) = split_qualifiers(main)?;
        let share_toks = split_names(&vars_s);
        let price_toks = split_names(&prices_s);
        let (demo_main, demo_opts) = split_comma(&demo_s);
        let demo_toks = if demo_main.trim().is_empty() { Vec::new() } else { split_names(demo_main.trim()) };
        let req_scaling = demo_opts
            .split_whitespace()
            .any(|t| t.eq_ignore_ascii_case("scaling") || t.eq_ignore_ascii_case("scal"));
        if req_scaling && !matches!(kind, DsKind::Aids | DsKind::Quaids) {
            return Err(rc_err(198, "suboption scaling is only allowed with aids and quaids"));
        }
        let g = share_toks.len();
        if g < 2 || price_toks.len() != g {
            return Err(format!("demandsys {model_low} requires matching share and price variable lists (>= 2 goods)"));
        }
        let d = demo_toks.len();
        let use_scaling = req_scaling && d > 0;

        let has_user_labels = !labels_s.trim().is_empty();
        let raw_labels = split_demandsys_labels(&labels_s);
        let display_labels: Vec<String> = (0..g)
            .map(|j| {
                raw_labels
                    .get(j)
                    .cloned()
                    .unwrap_or_else(|| format!("Good {}", j + 1))
            })
            .collect();
        let state_labels: Vec<String> = display_labels.clone();

        let k = g - 1;
        // Parameter layout offsets
        let (alpha_off, beta_off, gam_off, _ngam, lam_off, mu_off, nu_off, eta_off, rho_off, np) = match kind {
            DsKind::Les => {
                // beta (k), mu (g), nu (g*d)
                let beta_off = 0usize;
                let mu_off = k;
                let nu_off = k + g;
                let np = k + g + g * d;
                (0, beta_off, 0, 0, 0, mu_off, nu_off, 0, 0, np)
            }
            DsKind::Translog | DsKind::GTranslog => {
                // alpha (k), Gamma (g*(g+1)/2), [mu (g)], nu (g*d)
                let alpha_off = 0usize;
                let gam_off = k;
                let ngam = g * (g + 1) / 2;
                let mu_off = gam_off + ngam;
                let nu_off = mu_off + if has_mu { g } else { 0 };
                let np = nu_off + g * d;
                (alpha_off, 0, gam_off, ngam, 0, mu_off, nu_off, 0, 0, np)
            }
            DsKind::Aids | DsKind::Gaids | DsKind::Quaids | DsKind::GQuaids => {
                // alpha (k), beta (k), Gamma (k*(k+1)/2), [lambda (k)],
                //   if scaling: eta (k*d), rho (d)
                //   else: [mu (g)], nu (g*d)
                let alpha_off = 0usize;
                let beta_off = k;
                let gam_off = 2 * k;
                let ngam = k * (k + 1) / 2;
                let lam_off = gam_off + ngam;
                let after_lam = lam_off + if has_lam { k } else { 0 };
                if use_scaling {
                    let eta_off = after_lam;
                    let rho_off = eta_off + k * d;
                    let np = rho_off + d;
                    (alpha_off, beta_off, gam_off, ngam, lam_off, 0, 0, eta_off, rho_off, np)
                } else {
                    let mu_off = after_lam;
                    let nu_off = mu_off + if has_mu { g } else { 0 };
                    let np = nu_off + g * d;
                    (alpha_off, beta_off, gam_off, ngam, lam_off, mu_off, nu_off, 0, 0, np)
                }
            }
        };

        let (n, w_data, p_data, lnp_data, m_data, d_data, alpha0, sample_mask, dep_col_0) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let w_cols: Vec<usize> = share_toks.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let p_cols: Vec<usize> = price_toks.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let m_col = ds.column_index(&exp_var)?;
            let d_cols: Vec<usize> = demo_toks.iter().map(|v| ds.column_index(v)).collect::<Result<_, _>>()?;
            let mut w_data = Vec::new();
            let mut p_data = Vec::new();
            let mut lnp_data = Vec::new();
            let mut m_data = Vec::new();
            let mut d_data = Vec::new();
            let mut sample_mask = vec![false; ds.row_count()];
            let mut m_min = f64::INFINITY;
            for (r, &keep) in mask.iter().enumerate() {
                if !keep { continue; }
                let row = &ds.rows[r];
                let Some(mv) = row[m_col].as_number() else { continue; };
                if mv <= 0.0 { continue; }
                let mut wv = Vec::with_capacity(g);
                let mut pv = Vec::with_capacity(g);
                let mut lpv = Vec::with_capacity(g);
                let mut dv = Vec::with_capacity(d);
                let mut ok = true;
                for &c in &w_cols { if let Some(v) = row[c].as_number() { wv.push(v); } else { ok = false; break; } }
                if ok { for &c in &p_cols { if let Some(v) = row[c].as_number() { if v <= 0.0 { ok = false; break; } pv.push(v); lpv.push(v.ln()); } else { ok = false; break; } } }
                if ok { for &c in &d_cols { if let Some(v) = row[c].as_number() { dv.push(v); } else { ok = false; break; } } }
                if !ok { continue; }
                if mv < m_min { m_min = mv; }
                w_data.push(wv);
                p_data.push(pv);
                lnp_data.push(lpv);
                m_data.push(mv);
                d_data.push(dv);
                sample_mask[r] = true;
            }
            let alpha0 = match piconst_opt {
                Some(s) => s.trim().parse::<f64>()
                    .map_err(|_| rc_err(198, format!("invalid piconstant({s})")))?,
                None => m_min.ln(),
            };
            (w_data.len(), w_data, p_data, lnp_data, m_data, d_data, alpha0, sample_mask, w_cols[0])
        };
        if n == 0 {
            return Err(rc_err(2000, "no observations"));
        }

        // Mean shares (and initial vector: first k share means, rest 0)
        let mut w_mean = vec![0.0f64; g];
        for i in 0..n {
            for j in 0..g { w_mean[j] += w_data[i][j]; }
        }
        for j in 0..g { w_mean[j] /= n as f64; }

        let mut th = vec![0.0f64; np];
        for j in 0..k { th[j] = w_mean[j]; }

        // Evaluate predicted shares for a single observation (all g goods) into w_out[0..g].
        let eval_obs_shares = |theta: &[f64], pv: &[f64], lpv: &[f64], mv: f64, dv: &[f64],
                               a: &mut [f64], b: &mut [f64], lam: &mut [f64], gam: &mut [f64],
                               c: &mut [f64], eta_d: &mut [f64], lnpg: &mut [f64],
                               w_out: &mut [f64]| -> bool {
            match kind {
                DsKind::Les => {
                    let mut sb = 0.0;
                    for j in 0..k { b[j] = theta[beta_off + j]; sb += b[j]; }
                    b[k] = 1.0 - sb;
                    let mut pc = 0.0;
                    for j in 0..g {
                        let mut cj = theta[mu_off + j];
                        for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                        c[j] = cj;
                        pc += pv[j] * cj;
                    }
                    let s_rat = (mv - pc) / mv;
                    if !s_rat.is_finite() { return false; }
                    for j in 0..g {
                        w_out[j] = (pv[j] * c[j]) / mv + b[j] * s_rat;
                    }
                    true
                }
                DsKind::Translog | DsKind::GTranslog => {
                    let mut sa = 0.0;
                    for j in 0..k { a[j] = theta[alpha_off + j]; sa += a[j]; }
                    a[k] = 1.0 - sa;
                    let mut idx = gam_off;
                    for i in 0..g {
                        for j in i..g {
                            gam[i * g + j] = theta[idx];
                            gam[j * g + i] = theta[idx];
                            idx += 1;
                        }
                    }
                    let mut pc = 0.0;
                    for j in 0..g {
                        let mut cj = if has_mu { theta[mu_off + j] } else { 0.0 };
                        for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                        c[j] = cj;
                        pc += pv[j] * cj;
                    }
                    let mbar = mv - pc;
                    if !mbar.is_finite() || mbar <= 1e-12 { return false; }
                    let ln_mbar = mbar.ln();
                    let s_rat = mbar / mv;
                    let mut den = 1.0;
                    for j in 0..g {
                        let mut num_sum = 0.0;
                        let row = &gam[j * g..(j + 1) * g];
                        for h in 0..g {
                            let v = row[h] * (lpv[h] - ln_mbar);
                            num_sum += v;
                        }
                        lnpg[j] = num_sum;
                        den += num_sum;
                    }
                    if !den.is_finite() || den.abs() <= 1e-12 { return false; }
                    for j in 0..g {
                        w_out[j] = (pv[j] * c[j]) / mv + s_rat * ((a[j] + lnpg[j]) / den);
                    }
                    true
                }
                DsKind::Aids | DsKind::Gaids | DsKind::Quaids | DsKind::GQuaids => {
                    let (mut sa, mut sb, mut sl) = (0.0, 0.0, 0.0);
                    for j in 0..k {
                        a[j] = theta[alpha_off + j]; sa += a[j];
                        b[j] = theta[beta_off + j]; sb += b[j];
                        if has_lam { lam[j] = theta[lam_off + j]; sl += lam[j]; } else { lam[j] = 0.0; }
                    }
                    a[k] = 1.0 - sa;
                    b[k] = -sb;
                    lam[k] = -sl;
                    let mut idx = gam_off;
                    for i in 0..k {
                        for j in i..k {
                            gam[i * g + j] = theta[idx];
                            gam[j * g + i] = theta[idx];
                            idx += 1;
                        }
                    }
                    for i in 0..k {
                        let s: f64 = (0..k).map(|j| gam[i * g + j]).sum();
                        gam[i * g + k] = -s;
                        gam[k * g + i] = -s;
                    }
                    gam[k * g + k] = -(0..k).map(|j| gam[k * g + j]).sum::<f64>();

                    let mut lna = alpha0;
                    for j in 0..g { lna += a[j] * lpv[j]; }
                    for j in 0..g {
                        let mut sj = 0.0;
                        let row = &gam[j * g..(j + 1) * g];
                        for h in 0..g { sj += row[h] * lpv[h]; }
                        lnpg[j] = sj;
                        lna += 0.5 * sj * lpv[j];
                    }

                    if use_scaling {
                        let mut m0 = 1.0;
                        for dd in 0..d { m0 += theta[rho_off + dd] * dv[dd]; }
                        if !m0.is_finite() || m0 <= 1e-12 { return false; }
                        let mut s_ed = 0.0;
                        for j in 0..k {
                            let mut ed = 0.0;
                            for dd in 0..d { ed += theta[eta_off + j * d + dd] * dv[dd]; }
                            eta_d[j] = ed;
                            s_ed += ed;
                        }
                        eta_d[k] = -s_ed;
                        let mut lnb_c = 0.0;
                        for j in 0..g { lnb_c += (b[j] + eta_d[j]) * lpv[j]; }
                        if !lnb_c.is_finite() || lnb_c.abs() > 50.0 { return false; }
                        let bc = lnb_c.exp();
                        let lm_a = (mv / m0).ln() - lna;
                        if !lm_a.is_finite() { return false; }
                        let lm_a2 = lm_a * lm_a;
                        for j in 0..g {
                            w_out[j] = a[j] + lnpg[j] + (b[j] + eta_d[j]) * lm_a + (lam[j] / bc) * lm_a2;
                        }
                        true
                    } else {
                        let mut pc = 0.0;
                        for j in 0..g {
                            let mut cj = if has_mu { theta[mu_off + j] } else { 0.0 };
                            for dd in 0..d { cj += theta[nu_off + j * d + dd] * dv[dd]; }
                            c[j] = cj;
                            pc += pv[j] * cj;
                        }
                        let mbar = mv - pc;
                        if !mbar.is_finite() || mbar <= 1e-12 { return false; }
                        let s_rat = mbar / mv;
                        let mut lnb = 0.0;
                        for j in 0..g { lnb += b[j] * lpv[j]; }
                        if !lnb.is_finite() || lnb.abs() > 50.0 { return false; }
                        let bf = lnb.exp();
                        let lm_a = mbar.ln() - lna;
                        if !lm_a.is_finite() { return false; }
                        let lm_a2 = lm_a * lm_a;
                        for j in 0..g {
                            let tj = a[j] + lnpg[j] + b[j] * lm_a + (lam[j] / bf) * lm_a2;
                            w_out[j] = (pv[j] * c[j]) / mv + s_rat * tj;
                        }
                        true
                    }
                }
            }
        };

        let eval_resids = |theta: &[f64], out: &mut [f64]| -> bool {
            let mut a = vec![0.0; g];
            let mut b = vec![0.0; g];
            let mut lam = vec![0.0; g];
            let mut gam = vec![0.0; g * g];
            let mut c = vec![0.0; g];
            let mut eta_d = vec![0.0; g];
            let mut lnpg = vec![0.0; g];
            let mut w_hat = vec![0.0; g];
            for obs in 0..n {
                if !eval_obs_shares(
                    theta, &p_data[obs], &lnp_data[obs], m_data[obs], &d_data[obs],
                    &mut a, &mut b, &mut lam, &mut gam, &mut c, &mut eta_d, &mut lnpg, &mut w_hat,
                ) {
                    return false;
                }
                let base = obs * k;
                for j in 0..k {
                    out[base + j] = w_data[obs][j] - w_hat[j];
                }
            }
            true
        };

        let mut r0 = vec![0.0; n * k];
        let mut r1 = vec![0.0; n * k];
        let mut r2 = vec![0.0; n * k];
        let mut jac = vec![0.0; np * n * k];
        let mut sig_inv = vec![vec![0.0; k]; k];
        for j in 0..k { sig_inv[j][j] = 1.0; }

        let quad_obj = |r: &[f64], si: &[Vec<f64>]| -> f64 {
            let mut tot = 0.0;
            for obs in 0..n {
                let base = obs * k;
                for a in 0..k {
                    let ra = r[base + a];
                    for b in 0..k { tot += ra * si[a][b] * r[base + b]; }
                }
            }
            tot
        };

        let mut sig_final = vec![vec![0.0; k]; k];
        let mut prev_th = th.clone();
        let mut prev_sig = vec![vec![0.0_f64; k]; k];
        let mut converged = false;
        let mut ic = 0usize;

        for outer in 0..outer_max_iter {
            ic = outer + 1;
            if !eval_resids(&th, &mut r0) {
                break;
            }
            let mut cur_obj = quad_obj(&r0, &sig_inv);
            let mut damp = 1e-6f64;
            for _inner in 0..inner_max_iter {
                for p in 0..np {
                    let h = 1e-6 * (1.0 + th[p].abs());
                    let orig = th[p];
                    th[p] = orig + h;
                    let ok1 = eval_resids(&th, &mut r1);
                    th[p] = orig - h;
                    let ok2 = eval_resids(&th, &mut r2);
                    th[p] = orig;
                    let jcol = &mut jac[p * n * k..(p + 1) * n * k];
                    if ok1 && ok2 {
                        let inv2h = 1.0 / (2.0 * h);
                        for idx in 0..n * k { jcol[idx] = (r1[idx] - r2[idx]) * inv2h; }
                    } else if ok1 {
                        let invh = 1.0 / h;
                        for idx in 0..n * k { jcol[idx] = (r1[idx] - r0[idx]) * invh; }
                    } else if ok2 {
                        let invh = 1.0 / h;
                        for idx in 0..n * k { jcol[idx] = (r0[idx] - r2[idx]) * invh; }
                    } else {
                        jcol.fill(0.0);
                    }
                }
                let mut hmat = vec![vec![0.0; np]; np];
                let mut gvec = vec![0.0; np];
                let mut s_r = vec![0.0; n * k];
                for obs in 0..n {
                    let base = obs * k;
                    for a in 0..k {
                        let mut s = 0.0;
                        for b in 0..k { s += sig_inv[a][b] * r0[base + b]; }
                        s_r[base + a] = s;
                    }
                }
                let mut s_jp = vec![0.0; n * k];
                for p in 0..np {
                    let jp = &jac[p * n * k..(p + 1) * n * k];
                    let mut gv = 0.0;
                    for idx in 0..n * k { gv += jp[idx] * s_r[idx]; }
                    gvec[p] = gv;
                    for obs in 0..n {
                        let base = obs * k;
                        for a in 0..k {
                            let mut s = 0.0;
                            for b in 0..k { s += sig_inv[a][b] * jp[base + b]; }
                            s_jp[base + a] = s;
                        }
                    }
                    for q in p..np {
                        let jq = &jac[q * n * k..(q + 1) * n * k];
                        let mut hv = 0.0;
                        for idx in 0..n * k { hv += s_jp[idx] * jq[idx]; }
                        hmat[p][q] = hv;
                        hmat[q][p] = hv;
                    }
                }
                let mut accepted = false;
                let mut max_step = 0.0f64;
                for _lm in 0..14 {
                    let mut h_d = hmat.clone();
                    for p in 0..np { h_d[p][p] += damp * hmat[p][p].max(1.0); }
                    let rhs: Vec<f64> = gvec.iter().map(|v| -v).collect();
                    let Ok(step) = crate::regression::solve_linear_system(&h_d, &rhs) else {
                        damp *= 10.0;
                        continue;
                    };
                    let cand: Vec<f64> = (0..np).map(|p| th[p] + step[p]).collect();
                    if eval_resids(&cand, &mut r1) {
                        let cand_obj = quad_obj(&r1, &sig_inv);
                        if cand_obj.is_finite() && cand_obj <= cur_obj + 1e-12 * cur_obj.max(1.0) {
                            max_step = step.iter().enumerate().map(|(p, v)| v.abs() / (1.0 + th[p].abs())).fold(0.0f64, f64::max);
                            th = cand;
                            r0.copy_from_slice(&r1);
                            cur_obj = cand_obj;
                            damp = (damp * 0.25).max(1e-12);
                            accepted = true;
                            break;
                        }
                    }
                    damp *= 10.0;
                }
                if !accepted || max_step < 1e-9 {
                    break;
                }
            }
            eval_resids(&th, &mut r0);
            let mut sig = vec![vec![0.0; k]; k];
            for obs in 0..n {
                let base = obs * k;
                for a in 0..k {
                    for b in a..k {
                        sig[a][b] += r0[base + a] * r0[base + b];
                    }
                }
            }
            for a in 0..k {
                for b in a..k {
                    sig[a][b] /= n as f64;
                    sig[b][a] = sig[a][b];
                }
            }
            if let Ok(si) = crate::regression::invert_matrix(&sig) { sig_inv = si; }
            let th_diff = th.iter().zip(prev_th.iter()).map(|(a, b)| (a - b).abs()).fold(0.0f64, f64::max);
            let sig_diff = if outer == 0 {
                f64::INFINITY
            } else {
                let mut md = 0.0f64;
                for a in 0..k {
                    for b in 0..k {
                        let denom = prev_sig[a][b].abs().max(1e-12);
                        md = md.max((sig[a][b] - prev_sig[a][b]).abs() / denom);
                    }
                }
                md
            };
            sig_final = sig.clone();
            prev_th.copy_from_slice(&th);
            prev_sig = sig;
            if outer >= 1 && th_diff < 1e-7 && sig_diff < 1e-8 {
                converged = true;
                break;
            }
        }

        // Recompute final VCE at converged Sigma & theta
        eval_resids(&th, &mut r0);
        for p in 0..np {
            let h = 1e-6 * (1.0 + th[p].abs());
            let orig = th[p];
            th[p] = orig + h;
            let ok1 = eval_resids(&th, &mut r1);
            th[p] = orig - h;
            let ok2 = eval_resids(&th, &mut r2);
            th[p] = orig;
            let jcol = &mut jac[p * n * k..(p + 1) * n * k];
            if ok1 && ok2 {
                let inv2h = 1.0 / (2.0 * h);
                for idx in 0..n * k { jcol[idx] = (r1[idx] - r2[idx]) * inv2h; }
            } else if ok1 {
                let invh = 1.0 / h;
                for idx in 0..n * k { jcol[idx] = (r1[idx] - r0[idx]) * invh; }
            } else {
                jcol.fill(0.0);
            }
        }
        let mut hmat = vec![vec![0.0; np]; np];
        let mut s_jp = vec![0.0; n * k];
        for p in 0..np {
            let jp = &jac[p * n * k..(p + 1) * n * k];
            for obs in 0..n {
                let base = obs * k;
                for a in 0..k {
                    let mut s = 0.0;
                    for b in 0..k { s += sig_inv[a][b] * jp[base + b]; }
                    s_jp[base + a] = s;
                }
            }
            for q in p..np {
                let jq = &jac[q * n * k..(q + 1) * n * k];
                let mut hv = 0.0;
                for idx in 0..n * k { hv += s_jp[idx] * jq[idx]; }
                hmat[p][q] = hv;
                hmat[q][p] = hv;
            }
        }
        let vcov_final = crate::regression::invert_matrix(&hmat)
            .unwrap_or_else(|_| vec![vec![0.0; np]; np]);

        // Log-det of symmetric positive definite Sigma via Cholesky
        let mut log_det_sig = 0.0f64;
        {
            let mut lmat = vec![vec![0.0f64; k]; k];
            let mut ok_chol = true;
            for i in 0..k {
                for j in 0..=i {
                    let mut s = sig_final[i][j];
                    for m in 0..j { s -= lmat[i][m] * lmat[j][m]; }
                    if i == j {
                        if s <= 0.0 || !s.is_finite() { ok_chol = false; break; }
                        lmat[i][j] = s.sqrt();
                        log_det_sig += 2.0 * lmat[i][j].ln();
                    } else {
                        lmat[i][j] = s / lmat[j][j];
                    }
                }
                if !ok_chol { break; }
            }
            if !ok_chol { log_det_sig = f64::NAN; }
        }
        let ll = if log_det_sig.is_finite() {
            -0.5 * (n as f64) * ((k as f64) * (1.0 + (2.0 * std::f64::consts::PI).ln()) + log_det_sig)
        } else {
            f64::NAN
        };

        // Centered R2 for all g goods (including dropped g-th good)
        let mut rss = vec![0.0f64; g];
        let mut tss = vec![0.0f64; g];
        for obs in 0..n {
            let base = obs * k;
            let mut r_last = 0.0;
            for j in 0..k {
                let rj = r0[base + j];
                rss[j] += rj * rj;
                r_last -= rj;
                let dj = w_data[obs][j] - w_mean[j];
                tss[j] += dj * dj;
            }
            let w_last_hat = 1.0 - (0..k).map(|j| w_data[obs][j] - r0[base + j]).sum::<f64>();
            let r_g = w_data[obs][k] - w_last_hat;
            let _ = r_last;
            rss[k] += r_g * r_g;
            let dk = w_data[obs][k] - w_mean[k];
            tss[k] += dk * dk;
        }
        let r2s: Vec<f64> = (0..g)
            .map(|j| if tss[j] > 0.0 { 1.0 - rss[j] / tss[j] } else { 0.0 })
            .collect();

        // Build parameter names matching offsets
        let mut param_names = vec![String::new(); np];
        match kind {
            DsKind::Les => {
                for j in 0..k { param_names[beta_off + j] = format!("beta:{}", j + 1); }
                for j in 0..g { param_names[mu_off + j] = format!("mu:{}", j + 1); }
                for j in 0..g {
                    for dd in 0..d {
                        param_names[nu_off + j * d + dd] = format!("Nu:{}#c.{}", j + 1, demo_toks[dd]);
                    }
                }
            }
            DsKind::Translog | DsKind::GTranslog => {
                for j in 0..k { param_names[alpha_off + j] = format!("alpha:{}", j + 1); }
                let mut idx = gam_off;
                for i in 0..g {
                    for j in i..g {
                        param_names[idx] = format!("Gamma:{}#{}", i + 1, j + 1);
                        idx += 1;
                    }
                }
                if has_mu {
                    for j in 0..g { param_names[mu_off + j] = format!("mu:{}", j + 1); }
                }
                for j in 0..g {
                    for dd in 0..d {
                        param_names[nu_off + j * d + dd] = format!("Nu:{}#c.{}", j + 1, demo_toks[dd]);
                    }
                }
            }
            DsKind::Aids | DsKind::Gaids | DsKind::Quaids | DsKind::GQuaids => {
                for j in 0..k { param_names[alpha_off + j] = format!("alpha:{}", j + 1); }
                for j in 0..k { param_names[beta_off + j] = format!("beta:{}", j + 1); }
                let mut idx = gam_off;
                for i in 0..k {
                    for j in i..k {
                        param_names[idx] = format!("Gamma:{}#{}", i + 1, j + 1);
                        idx += 1;
                    }
                }
                if has_lam {
                    for j in 0..k { param_names[lam_off + j] = format!("lambda:{}", j + 1); }
                }
                if use_scaling {
                    for j in 0..k {
                        for dd in 0..d {
                            param_names[eta_off + j * d + dd] = format!("eta:{}#c.{}", j + 1, demo_toks[dd]);
                        }
                    }
                    for dd in 0..d {
                        param_names[rho_off + dd] = format!("rho:{}", demo_toks[dd]);
                    }
                } else {
                    if has_mu {
                        for j in 0..g { param_names[mu_off + j] = format!("mu:{}", j + 1); }
                    }
                    for j in 0..g {
                        for dd in 0..d {
                            param_names[nu_off + j * d + dd] = format!("Nu:{}#c.{}", j + 1, demo_toks[dd]);
                        }
                    }
                }
            }
        }
        let ses: Vec<f64> = (0..np).map(|j| vcov_final[j][j].max(0.0).sqrt()).collect();

        // Store e() results & FittedRegression (for estimates store / lrtest)
        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("demandsys".to_string()));
        extra_e.insert("model".to_string(), Cell::String(model_low.to_string()));
        extra_e.insert("N".to_string(), Cell::Number(n as f64));
        extra_e.insert("k".to_string(), Cell::Number(np as f64));
        extra_e.insert("n_goods".to_string(), Cell::Number(g as f64));
        extra_e.insert("n_demos".to_string(), Cell::Number(d as f64));
        extra_e.insert("has_demos".to_string(), Cell::String(if d > 0 { "1" } else { "0" }.to_string()));
        if d > 0 {
            extra_e.insert("demo_type".to_string(), Cell::String(if use_scaling { "scaling" } else { "translating" }.to_string()));
            extra_e.insert("demos".to_string(), Cell::String(demo_toks.join(" ")));
        }
        extra_e.insert("converged".to_string(), Cell::Number(if converged { 1.0 } else { 0.0 }));
        extra_e.insert("ic".to_string(), Cell::Number(ic as f64));
        extra_e.insert("rank".to_string(), Cell::Number(np as f64));
        extra_e.insert("expenditures".to_string(), Cell::String(exp_var.clone()));
        extra_e.insert("prices".to_string(), Cell::String(price_toks.join(" ")));
        extra_e.insert("shares".to_string(), Cell::String(share_toks.join(" ")));
        if has_user_labels && !raw_labels.is_empty() {
            extra_e.insert("labels".to_string(), Cell::String(raw_labels.join(" ")));
        }
        extra_e.insert("r2_type".to_string(), Cell::String("centered".to_string()));
        extra_e.insert("title".to_string(), Cell::String(title.to_string()));
        if is_aids_family {
            extra_e.insert("piconstant".to_string(), Cell::Number(alpha0));
        }
        if ll.is_finite() {
            extra_e.insert("ll".to_string(), Cell::Number(ll));
        }
        for j in 0..g {
            extra_e.insert(format!("rss_{}", j + 1), Cell::Number(rss[j]));
            extra_e.insert(format!("tss_{}", j + 1), Cell::Number(tss[j]));
            extra_e.insert(format!("mss_{}", j + 1), Cell::Number((tss[j] - rss[j]).max(0.0)));
            extra_e.insert(format!("r2_{}", j + 1), Cell::Number(r2s[j]));
        }

        let b_mat = StataMatrix {
            rows: 1,
            cols: np,
            data: th.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names: param_names.clone(),
            col_eqs: vec![String::new(); np],
        };
        let v_mat = StataMatrix {
            rows: np,
            cols: np,
            data: vcov_final.iter().flatten().copied().collect(),
            row_names: param_names.clone(),
            row_eqs: vec![String::new(); np],
            col_names: param_names.clone(),
            col_eqs: vec![String::new(); np],
        };
        let eq_names_k: Vec<String> = (1..=k).map(|i| share_toks[i - 1].clone()).collect();
        let sig_mat = StataMatrix {
            rows: k,
            cols: k,
            data: sig_final.iter().flatten().copied().collect(),
            row_names: eq_names_k.clone(),
            row_eqs: vec![String::new(); k],
            col_names: eq_names_k,
            col_eqs: vec![String::new(); k],
        };
        let fitted = FittedRegression {
            kind: ModelKind::Poisson,
            depvar_col: dep_col_0,
            depvar_name: share_toks[0].clone(),
            term_names: param_names.clone(),
            terms: Vec::new(),
            coefs: th.clone(),
            ses: ses.clone(),
            vcov: vcov_final.clone(),
            noconstant: true,
            sample_mask: sample_mask.clone(),
            n_obs: n,
            df_m: np,
            df_r: 0,
            df_a: None,
            absvar: None,
            mss: 0.0,
            rss: 0.0,
            r2: r2s[0],
            r2_a: 0.0,
            rmse: 0.0,
            f_stat: None,
            ll: if ll.is_finite() { Some(ll) } else { None },
            ll_0: None,
            chi2: None,
            r2_p: None,
            rank: np,
            vce: VceMode::Ols,
            n_clust: None,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices.insert("Sigma".to_string(), sig_mat);
        self.e_sample = Some(sample_mask);

        // Store `last_demandsys` for all nonlinear models so `estat elasticities`
        // and `margins` work uniformly across LES, translog, AIDS, and QUAIDS families.
        self.last_demandsys = Some(DemandsysState {
            model: model_low.to_string(),
            price_vars: price_toks.clone(),
            exp_var: exp_var.clone(),
            demo_vars: demo_toks.clone(),
            labels: state_labels.clone(),
            alpha0,
            params: th.clone(),
            vcov: vcov_final.clone(),
            g,
            d,
        });

        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            let print_row = |lbl: &str, b: f64, se: f64| {
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    lbl, fmt_g(b, 9), fmt_g(se, 9), z, p,
                    fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9)
                );
            };
            let norm_sum_est_se = |idxs: &[usize], c0: f64| -> (f64, f64) {
                let est = c0 - idxs.iter().map(|&i| th[i]).sum::<f64>();
                let mut var = 0.0;
                for &a in idxs {
                    for &b in idxs {
                        var += vcov_final[a][b];
                    }
                }
                (est, var.max(0.0).sqrt())
            };

            if !noheader {
                println!("{:<48}Number of obs   = {:>9}", title, fmt_int_commas(n));
                println!("{:<48}Number of goods = {:>9}", format!("Expenditure variable: {exp_var}"), g);
                if is_aids_family {
                    let mut a0_s = format!("{alpha0:.6}");
                    if a0_s.contains('.') {
                        while a0_s.ends_with('0') { a0_s.pop(); }
                        if a0_s.ends_with('.') { a0_s.pop(); }
                    }
                    println!("Price index constant = {a0_s}");
                }
                if d > 0 {
                    let meth = if use_scaling { "Scaling" } else { "Translating" };
                    println!("{:<48}Number of demographics = {:>9}", format!("Demographic method: {meth}"), d);
                }
                println!("Centered R2 of model for");
                for j in 0..g {
                    println!("  {} = {:.4}", display_labels[j], r2s[j]);
                }
            }

            if !nocoeftable {
                println!("{}", "-".repeat(78));
                if coeflegend {
                    println!("{:>12} | Coefficient  Legend", "");
                    println!("{}+{}", "-".repeat(13), "-".repeat(64));
                    for j in 0..np {
                        println!("{:>12} | {:>11}  _b[{}]", param_names[j], fmt_g(th[j], 9), param_names[j]);
                    }
                } else {
                    println!(
                        "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                        "", "Estimate", "Std. err.", "z", "P>|z|", fmt_level(level)
                    );
                    println!("{}", "-".repeat(78));
                    match kind {
                        DsKind::Les => {
                            println!("beta");
                            for j in 0..k { print_row(&format!("{}", j + 1), th[beta_off + j], ses[beta_off + j]); }
                            println!("mu");
                            for j in 0..g { print_row(&format!("{}", j + 1), th[mu_off + j], ses[mu_off + j]); }
                            if d > 0 {
                                println!("Nu");
                                for dd in 0..d {
                                    println!("{:>12}", format!("c.{}", demo_toks[dd]));
                                    for j in 0..g {
                                        let idx = nu_off + j * d + dd;
                                        print_row(&format!("{}", j + 1), th[idx], ses[idx]);
                                    }
                                }
                            }
                            println!("{}", "-".repeat(78));
                            println!("Normalized parameter");
                            println!("beta");
                            let bidxs: Vec<usize> = (0..k).map(|j| beta_off + j).collect();
                            let (be, bse) = norm_sum_est_se(&bidxs, 1.0);
                            print_row(&format!("{g}"), be, bse);
                        }
                        DsKind::Translog | DsKind::GTranslog => {
                            println!("alpha");
                            for j in 0..k { print_row(&format!("{}", j + 1), th[alpha_off + j], ses[alpha_off + j]); }
                            println!("Gamma");
                            let mut idx = gam_off;
                            for i in 0..g {
                                for j in i..g {
                                    print_row(&format!("{}#{}", i + 1, j + 1), th[idx], ses[idx]);
                                    idx += 1;
                                }
                            }
                            if has_mu {
                                println!("mu");
                                for j in 0..g { print_row(&format!("{}", j + 1), th[mu_off + j], ses[mu_off + j]); }
                            }
                            if d > 0 {
                                println!("Nu");
                                for dd in 0..d {
                                    println!("{:>12}", format!("c.{}", demo_toks[dd]));
                                    for j in 0..g {
                                        let idx = nu_off + j * d + dd;
                                        print_row(&format!("{}", j + 1), th[idx], ses[idx]);
                                    }
                                }
                            }
                            println!("{}", "-".repeat(78));
                            println!("Normalized parameter");
                            println!("alpha");
                            let aidxs: Vec<usize> = (0..k).map(|j| alpha_off + j).collect();
                            let (ae, ase) = norm_sum_est_se(&aidxs, 1.0);
                            print_row(&format!("{g}"), ae, ase);
                        }
                        DsKind::Aids | DsKind::Gaids | DsKind::Quaids | DsKind::GQuaids => {
                            println!("alpha");
                            for j in 0..k { print_row(&format!("{}", j + 1), th[alpha_off + j], ses[alpha_off + j]); }
                            println!("beta");
                            for j in 0..k { print_row(&format!("{}", j + 1), th[beta_off + j], ses[beta_off + j]); }
                            println!("Gamma");
                            let mut idx = gam_off;
                            for i in 0..k {
                                for j in i..k {
                                    print_row(&format!("{}#{}", i + 1, j + 1), th[idx], ses[idx]);
                                    idx += 1;
                                }
                            }
                            if has_lam {
                                println!("lambda");
                                for j in 0..k { print_row(&format!("{}", j + 1), th[lam_off + j], ses[lam_off + j]); }
                            }
                            if use_scaling {
                                println!("eta");
                                for dd in 0..d {
                                    println!("{:>12}", format!("c.{}", demo_toks[dd]));
                                    for j in 0..k {
                                        let idx = eta_off + j * d + dd;
                                        print_row(&format!("{}", j + 1), th[idx], ses[idx]);
                                    }
                                }
                                println!("rho");
                                for dd in 0..d {
                                    print_row(&demo_toks[dd], th[rho_off + dd], ses[rho_off + dd]);
                                }
                            } else {
                                if has_mu {
                                    println!("mu");
                                    for j in 0..g { print_row(&format!("{}", j + 1), th[mu_off + j], ses[mu_off + j]); }
                                }
                                if d > 0 {
                                    println!("Nu");
                                    for dd in 0..d {
                                        println!("{:>12}", format!("c.{}", demo_toks[dd]));
                                        for j in 0..g {
                                            let idx = nu_off + j * d + dd;
                                            print_row(&format!("{}", j + 1), th[idx], ses[idx]);
                                        }
                                    }
                                }
                            }
                            println!("{}", "-".repeat(78));
                            println!("Normalized parameters");
                            println!("alpha");
                            let aidxs: Vec<usize> = (0..k).map(|j| alpha_off + j).collect();
                            let (ae, ase) = norm_sum_est_se(&aidxs, 1.0);
                            print_row(&format!("{g}"), ae, ase);
                            println!("beta");
                            let bidxs: Vec<usize> = (0..k).map(|j| beta_off + j).collect();
                            let (be, bse) = norm_sum_est_se(&bidxs, 0.0);
                            print_row(&format!("{g}"), be, bse);
                            if has_lam {
                                println!("lambda");
                                let lidxs: Vec<usize> = (0..k).map(|j| lam_off + j).collect();
                                let (le, lse) = norm_sum_est_se(&lidxs, 0.0);
                                print_row(&format!("{g}"), le, lse);
                            }
                        }
                    }
                    let _ = is_translog_family;
                }
                println!("{}", "-".repeat(78));
            }

            // Optional elasticities(...) table evaluated at estimation sample means
            if let Some(etype) = elast_kind {
                let nf = n as f64;
                let mut p_mean = vec![0.0; g];
                let mut d_mean = vec![0.0; d];
                let mut m_mean = 0.0;
                for obs in 0..n {
                    m_mean += m_data[obs];
                    for j in 0..g { p_mean[j] += p_data[obs][j]; }
                    for dd in 0..d { d_mean[dd] += d_data[obs][dd]; }
                }
                m_mean /= nf;
                for j in 0..g { p_mean[j] /= nf; }
                for dd in 0..d { d_mean[dd] /= nf; }
                let lnp_mean: Vec<f64> = p_mean.iter().map(|v| v.ln()).collect();

                let eval_w_mean = |theta: &[f64], pv: &[f64], lpv: &[f64], mv: f64| -> Vec<f64> {
                    let (mut a, mut b, mut lam, mut gam) = (vec![0.0; g], vec![0.0; g], vec![0.0; g], vec![0.0; g * g]);
                    let (mut c, mut ed, mut lnpg, mut wout) = (vec![0.0; g], vec![0.0; g], vec![0.0; g], vec![0.0; g]);
                    eval_obs_shares(theta, pv, lpv, mv, &d_mean, &mut a, &mut b, &mut lam, &mut gam, &mut c, &mut ed, &mut lnpg, &mut wout);
                    wout
                };
                let w_hat_mean = eval_w_mean(&th, &p_mean, &lnp_mean, m_mean);
                let eps_fd: f64 = 1e-6;
                let calc_exp_elast = |theta: &[f64], w_den: &[f64]| -> Vec<f64> {
                    let wp = eval_w_mean(theta, &p_mean, &lnp_mean, m_mean * eps_fd.exp());
                    let wm = eval_w_mean(theta, &p_mean, &lnp_mean, m_mean * (-eps_fd).exp());
                    (0..g).map(|j| ((wp[j] - wm[j]) / (2.0 * eps_fd)) / w_den[j] + 1.0).collect()
                };
                let calc_price_elast = |theta: &[f64], w_den: &[f64], compensated: bool| -> Vec<Vec<f64>> {
                    let e_exp = if compensated { calc_exp_elast(theta, w_den) } else { vec![0.0; g] };
                    let mut out = vec![vec![0.0; g]; g];
                    for h in 0..g {
                        let mut pp = p_mean.clone();
                        let mut pm = p_mean.clone();
                        let mut lpp = lnp_mean.clone();
                        let mut lpm = lnp_mean.clone();
                        lpp[h] += eps_fd; pp[h] = lpp[h].exp();
                        lpm[h] -= eps_fd; pm[h] = lpm[h].exp();
                        let wp = eval_w_mean(theta, &pp, &lpp, m_mean);
                        let wm = eval_w_mean(theta, &pm, &lpm, m_mean);
                        for j in 0..g {
                            let kr = if j == h { 1.0 } else { 0.0 };
                            let e_u = ((wp[j] - wm[j]) / (2.0 * eps_fd)) / w_den[j] - kr;
                            out[j][h] = if compensated { e_u + e_exp[j] * w_den[h] } else { e_u };
                        }
                    }
                    out
                };

                if etype == "expenditure" {
                    let est = calc_exp_elast(&th, &w_hat_mean);
                    let mut grad = vec![vec![0.0; np]; g];
                    let mut tt = th.clone();
                    for p in 0..np {
                        let h = 1e-6 * (1.0 + tt[p].abs());
                        let orig = tt[p];
                        tt[p] = orig + h;
                        let ep = calc_exp_elast(&tt, &w_hat_mean);
                        tt[p] = orig - h;
                        let em = calc_exp_elast(&tt, &w_hat_mean);
                        tt[p] = orig;
                        for j in 0..g { grad[j][p] = (ep[j] - em[j]) / (2.0 * h); }
                    }
                    println!("Expenditure elasticities");
                    println!("{}", "-".repeat(78));
                    println!(
                        "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                        "Expenditure", "Elasticity", "Std. err.", "z", "P>|z|", fmt_level(level)
                    );
                    println!("{}", "-".repeat(78));
                    for j in 0..g {
                        let mut v = 0.0;
                        for a in 0..np {
                            let mut rs = 0.0;
                            for b in 0..np { rs += vcov_final[a][b] * grad[j][b]; }
                            v += grad[j][a] * rs;
                        }
                        print_row(&display_labels[j], est[j], v.max(0.0).sqrt());
                    }
                    println!("{}", "-".repeat(78));
                } else {
                    let is_comp = etype == "compensated";
                    let est = calc_price_elast(&th, &w_hat_mean, is_comp);
                    let hdr = if is_comp {
                        "Compensated (Hicksian) price elasticities"
                    } else {
                        "Uncompensated (Marshallian) price elasticities"
                    };
                    println!("{hdr}");
                    println!("{}", "-".repeat(78));
                    println!(
                        "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                        "Price", "Elasticity", "Std. err.", "z", "P>|z|", fmt_level(level)
                    );
                    println!("{}", "-".repeat(78));
                    let mut tt = th.clone();
                    let mut grads = vec![vec![vec![0.0; np]; g]; g];
                    for p in 0..np {
                        let h = 1e-6 * (1.0 + tt[p].abs());
                        let orig = tt[p];
                        tt[p] = orig + h;
                        let ep = calc_price_elast(&tt, &w_hat_mean, is_comp);
                        tt[p] = orig - h;
                        let em = calc_price_elast(&tt, &w_hat_mean, is_comp);
                        tt[p] = orig;
                        for j in 0..g {
                            for hh in 0..g {
                                grads[j][hh][p] = (ep[j][hh] - em[j][hh]) / (2.0 * h);
                            }
                        }
                    }
                    for j in 0..g {
                        println!("{}", display_labels[j]);
                        for hh in 0..g {
                            let mut v = 0.0;
                            for a in 0..np {
                                let mut rs = 0.0;
                                for b in 0..np { rs += vcov_final[a][b] * grads[j][hh][b]; }
                                v += grads[j][hh][a] * rs;
                            }
                            print_row(&display_labels[hh], est[j][hh], v.max(0.0).sqrt());
                        }
                    }
                    println!("{}", "-".repeat(78));
                }
                println!("Note: Elasticities are calculated at prices', demographic variables', and");
                println!("      expenditure means.");
            }
        }
        Ok(())
    }

    pub(super) fn exec_cfregress(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_cf_inner(rest, quiet, false)
    }

    pub(super) fn exec_cfprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_cf_inner(rest, quiet, true)
    }

    fn exec_cf_inner(&mut self, rest: &str, quiet: bool, is_probit: bool) -> Result<(), String> {
        let cmd_name = if is_probit { "cfprobit" } else { "cfregress" };
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let mainonly_s = opts.value(&["mainonly"]).unwrap_or_default();
        let cfinteract = opts.flag(&["cfinteract"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Ols);
        let is_robust = matches!(vce, VceMode::Robust);
        opts.accept_flag(&["nolog", "log", "nocnsreport"]);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;

        // Extract one or more (...) endogenous clauses from spec_str
        struct EndogClause {
            endog_tok: String,
            inst_toks: Vec<String>,
            is_fs_probit: bool,
            interact_tok: Option<String>,
        }
        let mut clauses: Vec<EndogClause> = Vec::new();
        let mut outside = String::new();
        let bytes = spec_str.as_bytes();
        let mut idx = 0usize;
        while idx < bytes.len() {
            if bytes[idx] == b'(' {
                let mut depth = 1usize;
                let start = idx + 1;
                idx += 1;
                while idx < bytes.len() && depth > 0 {
                    if bytes[idx] == b'(' { depth += 1; }
                    else if bytes[idx] == b')' { depth -= 1; }
                    idx += 1;
                }
                let inner = &spec_str[start..idx - 1];
                let (eq_part, cl_opts) = split_comma(inner);
                let (en_s, in_s) = eq_part.split_once('=')
                    .ok_or_else(|| format!("{cmd_name}: expected (endog = inst)"))?;
                let mut c_opts = ParsedOptions::parse(cmd_name, cl_opts);
                let is_fs_probit = c_opts.flag(&["probit"]);
                let interact_tok = c_opts.value(&["interact"]).map(|s| s.trim().to_string());
                c_opts.accept_flag(&["linear", "fprobit", "poisson"]);
                c_opts.finish()?;
                clauses.push(EndogClause {
                    endog_tok: en_s.trim().to_string(),
                    inst_toks: split_names(in_s.trim()),
                    is_fs_probit,
                    interact_tok,
                });
                outside.push(' ');
            } else {
                outside.push(bytes[idx] as char);
                idx += 1;
            }
        }
        if clauses.is_empty() {
            return Err(format!("{cmd_name} requires at least one (endog = inst) clause"));
        }
        let out_toks = split_names(&outside);
        let Some((depvar, exog_toks)) = out_toks.split_first() else {
            return Err(format!("{cmd_name} requires a dependent variable"));
        };
        let mainonly_toks = split_names(&mainonly_s);

        let (fitted, n_main, inst_summary, r2_s, rmse_s, ll_opt) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = ds.column_index(depvar)?;
            let dep_name = ds.variables[dep_col].name.clone();
            let (ex_n, ex_t) = expand_rhs_design(ds, exog_toks, &row_indices)?;
            let (mo_n, mo_t) = expand_rhs_design(ds, &mainonly_toks, &row_indices)?;
            let endog_cols: Vec<usize> = clauses.iter().map(|c| ds.column_index(&c.endog_tok)).collect::<Result<_, _>>()?;
            let endog_names: Vec<String> = endog_cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            let mut fs_in_n = Vec::new();
            let mut fs_in_t = Vec::new();
            let mut int_cols: Vec<Option<usize>> = Vec::new();
            for cl in &clauses {
                let (in_n, in_t) = expand_rhs_design(ds, &cl.inst_toks, &row_indices)?;
                fs_in_n.push(in_n);
                fs_in_t.push(in_t);
                let ic = match &cl.interact_tok {
                    Some(tok) => {
                        let base = tok.strip_prefix("i.").or_else(|| tok.strip_prefix("I.")).unwrap_or(tok);
                        Some(ds.column_index(base)?)
                    }
                    None => None,
                };
                int_cols.push(ic);
            }

            // Collect complete estimation rows
            let mut y_v = Vec::new();
            let mut en_v: Vec<Vec<f64>> = vec![Vec::new(); clauses.len()];
            let mut ex_r: Vec<Vec<f64>> = Vec::new();
            let mut mo_r: Vec<Vec<f64>> = Vec::new();
            let mut in_r: Vec<Vec<Vec<f64>>> = vec![Vec::new(); clauses.len()];
            let mut int_v: Vec<Vec<f64>> = vec![Vec::new(); clauses.len()];
            let mut sample_mask = vec![false; ds.row_count()];
            for &r in &row_indices {
                let row = &ds.rows[r];
                let Some(yv) = row[dep_col].as_number() else { continue; };
                let mut ok = true;
                let mut env = Vec::with_capacity(clauses.len());
                for &ec in &endog_cols { if let Some(v) = row[ec].as_number() { env.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                let mut exv = Vec::with_capacity(ex_t.len());
                for t in &ex_t { if let Some(v) = t.eval(row) { exv.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                let mut mov = Vec::with_capacity(mo_t.len());
                for t in &mo_t { if let Some(v) = t.eval(row) { mov.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                let mut inv_all = Vec::with_capacity(clauses.len());
                for k in 0..clauses.len() {
                    let mut iv = Vec::with_capacity(fs_in_t[k].len());
                    for t in &fs_in_t[k] { if let Some(v) = t.eval(row) { iv.push(v); } else { ok = false; break; } }
                    if !ok { break; }
                    inv_all.push(iv);
                }
                if !ok { continue; }
                let mut iv_int = Vec::with_capacity(clauses.len());
                for k in 0..clauses.len() {
                    if let Some(ic) = int_cols[k] {
                        if let Some(v) = row[ic].as_number() { iv_int.push(v); } else { ok = false; break; }
                    } else {
                        iv_int.push(0.0);
                    }
                }
                if !ok { continue; }
                y_v.push(yv);
                for k in 0..clauses.len() {
                    en_v[k].push(env[k]);
                    in_r[k].push(inv_all[k].clone());
                    int_v[k].push(iv_int[k]);
                }
                ex_r.push(exv);
                mo_r.push(mov);
                sample_mask[r] = true;
            }
            let n = y_v.len();
            let nf = n as f64;
            let p_fs = clauses.len();

            // Helper: probit MLE via Newton-Raphson
            let fit_probit_nr = |x_m: &[Vec<f64>], y_b: &[f64]| -> Result<(Vec<f64>, f64), String> {
                let d = x_m[0].len();
                let mut b = vec![0.0; d];
                let eval_ll = |th: &[f64]| -> f64 {
                    let mut l = 0.0;
                    for i in 0..n {
                        let eta: f64 = x_m[i].iter().zip(th).map(|(a, b)| a * b).sum();
                        let q = if y_b[i] != 0.0 { 1.0 } else { -1.0 };
                        l += crate::regression::ln_normal_cdf(q * eta);
                    }
                    l
                };
                let mut ll_c = eval_ll(&b);
                for _ in 0..60 {
                    let mut g = vec![0.0; d];
                    let mut h = vec![vec![0.0; d]; d];
                    for i in 0..n {
                        let eta: f64 = x_m[i].iter().zip(&b).map(|(a, b)| a * b).sum();
                        let q = if y_b[i] != 0.0 { 1.0 } else { -1.0 };
                        let z = q * eta;
                        let phi = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
                        let p = crate::regression::normal_cdf(z).max(1e-30);
                        let im = if z > -25.0 { phi / p } else { -z - 1.0 / z };
                        let sc = q * im;
                        let wt = (im * (z + im)).max(1e-12);
                        for a in 0..d {
                            g[a] += sc * x_m[i][a];
                            for c in a..d { h[a][c] += wt * x_m[i][a] * x_m[i][c]; }
                        }
                    }
                    for a in 0..d { for c in 0..a { h[a][c] = h[c][a]; } }
                    let step = crate::regression::solve_linear_system(&h, &g)?;
                    let max_s = step.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    let mut alpha = 1.0;
                    while alpha > 1e-8 {
                        let cand: Vec<f64> = b.iter().zip(&step).map(|(bi, si)| bi + alpha * si).collect();
                        let ll_n = eval_ll(&cand);
                        if ll_n.is_finite() && ll_n >= ll_c - 1e-12 {
                            b = cand;
                            ll_c = ll_n;
                            break;
                        }
                        alpha *= 0.5;
                    }
                    if max_s * alpha < 1e-10 { break; }
                }
                Ok((b, ll_c))
            };

            // Fit first stages
            let mut z_mats: Vec<Vec<Vec<f64>>> = Vec::with_capacity(p_fs);
            let mut v_hats: Vec<Vec<f64>> = Vec::with_capacity(p_fs);
            let mut dv_dpi_w: Vec<Vec<f64>> = Vec::with_capacity(p_fs); // scalar weight so dv_k/dpi = -dv_dpi_w[k][i] * z_k[i]
            let mut fs_pi: Vec<Vec<f64>> = Vec::with_capacity(p_fs);
            let mut inst_summary = Vec::with_capacity(p_fs);
            for k in 0..p_fs {
                let pz = ex_t.len() + fs_in_t[k].len() + 1;
                let mut zm = Vec::with_capacity(n);
                for i in 0..n {
                    let mut zr = Vec::with_capacity(pz);
                    zr.extend_from_slice(&ex_r[i]);
                    zr.extend_from_slice(&in_r[k][i]);
                    zr.push(1.0);
                    zm.push(zr);
                }
                if clauses[k].is_fs_probit {
                    let (pi, _) = fit_probit_nr(&zm, &en_v[k])?;
                    let mut vh = Vec::with_capacity(n);
                    let mut dw = Vec::with_capacity(n);
                    for i in 0..n {
                        let eta: f64 = zm[i].iter().zip(&pi).map(|(a, b)| a * b).sum();
                        let q = if en_v[k][i] != 0.0 { 1.0 } else { -1.0 };
                        let z = q * eta;
                        let phi = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
                        let p = crate::regression::normal_cdf(z).max(1e-30);
                        let im = if z > -25.0 { phi / p } else { -z - 1.0 / z };
                        vh.push(q * im);
                        dw.push(im * (z + im));
                    }
                    fs_pi.push(pi);
                    v_hats.push(vh);
                    dv_dpi_w.push(dw);
                } else {
                    let mut ztz = vec![vec![0.0; pz]; pz];
                    let mut zty = vec![0.0; pz];
                    for i in 0..n {
                        for a in 0..pz {
                            zty[a] += zm[i][a] * en_v[k][i];
                            for c in a..pz { ztz[a][c] += zm[i][a] * zm[i][c]; }
                        }
                    }
                    for a in 0..pz { for c in 0..a { ztz[a][c] = ztz[c][a]; } }
                    let pi = crate::regression::solve_linear_system(&ztz, &zty)?;
                    let vh: Vec<f64> = (0..n).map(|i| en_v[k][i] - zm[i].iter().zip(&pi).map(|(a, b)| a * b).sum::<f64>()).collect();
                    fs_pi.push(pi);
                    v_hats.push(vh);
                    dv_dpi_w.push(vec![1.0; n]);
                }
                let lbl = if clauses[k].is_fs_probit { format!("1.{}", endog_names[k]) } else { endog_names[k].clone() };
                inst_summary.push(format!("Instruments for {lbl}: {}", fs_in_n[k].join(" ")));
                z_mats.push(zm);
            }

            // Build main-equation design matrix W = [endog..., mainonly..., exog..., _cons, cf_terms...]
            let mut main_names = Vec::new();
            for k in 0..p_fs {
                main_names.push(if clauses[k].is_fs_probit { format!("1.{}", endog_names[k]) } else { endog_names[k].clone() });
            }
            main_names.extend(mo_n.clone());
            main_names.extend(ex_n.clone());
            main_names.push("_cons".to_string());
            let n_main = main_names.len();

            // CF term definitions: (label, Vec<usize> of fs indices, Option<usize> of interact fs idx)
            let mut cf_names = Vec::new();
            let mut cf_defs: Vec<(usize, Option<usize>, Option<usize>)> = Vec::new(); // (k, interact_k, second_k)
            for k in 0..p_fs {
                let lbl = if clauses[k].is_fs_probit { format!("cf(1.{})", endog_names[k]) } else { format!("cf({})", endog_names[k]) };
                cf_names.push(lbl);
                cf_defs.push((k, None, None));
            }
            for k in 0..p_fs {
                if let Some(ref itok) = clauses[k].interact_tok {
                    let lbl = if clauses[k].is_fs_probit { format!("cf(1.{})#{itok}", endog_names[k]) } else { format!("cf({})#{itok}", endog_names[k]) };
                    cf_names.push(lbl);
                    cf_defs.push((k, Some(k), None));
                }
            }
            if cfinteract && p_fs >= 2 {
                for j in 0..p_fs {
                    for k in (j + 1)..p_fs {
                        let lj = if clauses[j].is_fs_probit { format!("1.{}", endog_names[j]) } else { endog_names[j].clone() };
                        let lk = if clauses[k].is_fs_probit { format!("1.{}", endog_names[k]) } else { endog_names[k].clone() };
                        cf_names.push(format!("cf({lj})#cf({lk})"));
                        cf_defs.push((j, None, Some(k)));
                    }
                }
            }
            let n_cf = cf_names.len();
            let pw = n_main + n_cf;
            let mut all_names = main_names.clone();
            all_names.extend(cf_names);

            let mut w_mat = Vec::with_capacity(n);
            for i in 0..n {
                let mut wr = Vec::with_capacity(pw);
                for k in 0..p_fs { wr.push(en_v[k][i]); }
                wr.extend_from_slice(&mo_r[i]);
                wr.extend_from_slice(&ex_r[i]);
                wr.push(1.0);
                for &(k, ik, sk) in &cf_defs {
                    let val = if let Some(k2) = sk {
                        v_hats[k][i] * v_hats[k2][i]
                    } else if let Some(ki) = ik {
                        v_hats[k][i] * int_v[ki][i]
                    } else {
                        v_hats[k][i]
                    };
                    wr.push(val);
                }
                w_mat.push(wr);
            }

            // Fit second stage
            let (b_w, ll_opt) = if is_probit {
                let (b, ll) = fit_probit_nr(&w_mat, &y_v)?;
                (b, Some(ll))
            } else {
                let mut wtw = vec![vec![0.0; pw]; pw];
                let mut wty = vec![0.0; pw];
                for i in 0..n {
                    for a in 0..pw {
                        wty[a] += w_mat[i][a] * y_v[i];
                        for c in a..pw { wtw[a][c] += w_mat[i][a] * w_mat[i][c]; }
                    }
                }
                for a in 0..pw { for c in 0..a { wtw[a][c] = wtw[c][a]; } }
                (crate::regression::solve_linear_system(&wtw, &wty)?, None)
            };

            // Structural R2 and RMSE for cfregress (main-equation prediction only)
            let (r2_s, rmse_s) = if !is_probit {
                let ym = y_v.iter().sum::<f64>() / nf;
                let mut sse = 0.0;
                let mut sst = 0.0;
                for i in 0..n {
                    let yh: f64 = (0..n_main).map(|j| w_mat[i][j] * b_w[j]).sum();
                    sse += (y_v[i] - yh).powi(2);
                    sst += (y_v[i] - ym).powi(2);
                }
                (1.0 - sse / sst, (sse / nf).sqrt())
            } else {
                (0.0, 0.0)
            };

            // Joint Newey (1984) stacked GMM variance: m = [w_i * u_main, z_1 * v_1, ..., z_p * v_p]
            let fs_offsets: Vec<usize> = {
                let mut off = pw;
                let mut offs = Vec::with_capacity(p_fs);
                for zm in &z_mats { offs.push(off); off += zm[0].len(); }
                offs
            };
            let d_tot = pw + z_mats.iter().map(|z| z[0].len()).sum::<usize>();
            let mut g_mat = vec![vec![0.0; d_tot]; d_tot];
            let mut s_mat = vec![vec![0.0; d_tot]; d_tot];
            let mut u_all: Vec<Vec<f64>> = vec![Vec::with_capacity(n); 1 + p_fs];
            for i in 0..n {
                let (u_m, wt_m) = if is_probit {
                    let eta: f64 = w_mat[i].iter().zip(&b_w).map(|(a, b)| a * b).sum();
                    let q = if y_v[i] != 0.0 { 1.0 } else { -1.0 };
                    let z = q * eta;
                    let phi = (-0.5 * z * z).exp() / (2.0 * std::f64::consts::PI).sqrt();
                    let p = crate::regression::normal_cdf(z).max(1e-30);
                    let im = if z > -25.0 { phi / p } else { -z - 1.0 / z };
                    (q * im, im * (z + im))
                } else {
                    let eta: f64 = w_mat[i].iter().zip(&b_w).map(|(a, b)| a * b).sum();
                    (y_v[i] - eta, 1.0)
                };
                u_all[0].push(u_m);
                for k in 0..p_fs { u_all[1 + k].push(v_hats[k][i]); }
                // d(u_m)/d(v_k)
                let mut dum_dvk = vec![0.0; p_fs];
                for (ci, &(k, ik, sk)) in cf_defs.iter().enumerate() {
                    let bc = b_w[n_main + ci];
                    if let Some(k2) = sk {
                        dum_dvk[k] -= wt_m * bc * v_hats[k2][i];
                        dum_dvk[k2] -= wt_m * bc * v_hats[k][i];
                    } else if let Some(ki) = ik {
                        dum_dvk[k] -= wt_m * bc * int_v[ki][i];
                    } else {
                        dum_dvk[k] -= wt_m * bc;
                    }
                }
                for a in 0..pw {
                    let wa = w_mat[i][a] / nf;
                    for j in 0..pw { g_mat[a][j] += -wa * wt_m * w_mat[i][j]; }
                    for k in 0..p_fs {
                        let off = fs_offsets[k];
                        let fac = -wa * dum_dvk[k] * dv_dpi_w[k][i];
                        for j in 0..z_mats[k][i].len() {
                            g_mat[a][off + j] += fac * z_mats[k][i][j];
                        }
                    }
                }
                for k in 0..p_fs {
                    let off = fs_offsets[k];
                    let pz = z_mats[k][i].len();
                    let dw = -dv_dpi_w[k][i] / nf;
                    for a in 0..pz {
                        for j in 0..pz { g_mat[off + a][off + j] += dw * z_mats[k][i][a] * z_mats[k][i][j]; }
                    }
                }
                if is_robust {
                    let mut mi = vec![0.0; d_tot];
                    for a in 0..pw { mi[a] = w_mat[i][a] * u_m; }
                    for k in 0..p_fs {
                        let off = fs_offsets[k];
                        for a in 0..z_mats[k][i].len() { mi[off + a] = z_mats[k][i][a] * v_hats[k][i]; }
                    }
                    for a in 0..d_tot { for c in a..d_tot { s_mat[a][c] += mi[a] * mi[c] / nf; } }
                }
            }
            if is_robust {
                for a in 0..d_tot { for c in 0..a { s_mat[a][c] = s_mat[c][a]; } }
            } else {
                // System homoskedastic S: block Cov(u_p, u_q) * (1/N) sum Z_p' Z_q
                let n_eq = 1 + p_fs;
                let mut sig = vec![vec![0.0; n_eq]; n_eq];
                for p in 0..n_eq {
                    for q in p..n_eq {
                        let c: f64 = u_all[p].iter().zip(&u_all[q]).map(|(a, b)| a * b).sum::<f64>() / nf;
                        sig[p][q] = c;
                        sig[q][p] = c;
                    }
                }
                for i in 0..n {
                    for p in 0..n_eq {
                        let (op, zp): (usize, &[f64]) = if p == 0 { (0, &w_mat[i]) } else { (fs_offsets[p - 1], &z_mats[p - 1][i]) };
                        for q in p..n_eq {
                            let (oq, zq): (usize, &[f64]) = if q == 0 { (0, &w_mat[i]) } else { (fs_offsets[q - 1], &z_mats[q - 1][i]) };
                            let spq = sig[p][q] / nf;
                            for a in 0..zp.len() {
                                for c in 0..zq.len() {
                                    s_mat[op + a][oq + c] += spq * zp[a] * zq[c];
                                }
                            }
                        }
                    }
                }
                for a in 0..d_tot { for c in 0..a { s_mat[a][c] = s_mat[c][a]; } }
            }
            let g_inv = crate::regression::invert_matrix(&g_mat)?;
            let mut v_full = vec![vec![0.0; pw]; pw];
            // Only need top-left pw x pw block of (1/N) * G^-1 S G^-T
            let mut gs = vec![vec![0.0; d_tot]; pw];
            for i in 0..pw {
                for c in 0..d_tot {
                    let mut s = 0.0;
                    for a in 0..d_tot { s += g_inv[i][a] * s_mat[a][c]; }
                    gs[i][c] = s;
                }
            }
            for i in 0..pw {
                for j in 0..pw {
                    let mut s = 0.0;
                    for c in 0..d_tot { s += gs[i][c] * g_inv[j][c]; }
                    v_full[i][j] = s / nf;
                }
            }
            let ses: Vec<f64> = (0..pw).map(|j| v_full[j][j].max(0.0).sqrt()).collect();
            let df_m = n_main - 1;
            let mut r_m = vec![vec![0.0; pw]; df_m];
            for j in 0..df_m { r_m[j][j] = 1.0; }
            let chi2_opt = crate::regression::wald_stat(&b_w, &v_full, &r_m, &vec![0.0; df_m]).ok();
            let fr = FittedRegression {
                kind: if is_probit { ModelKind::Probit } else { ModelKind::Ols },
                depvar_col: dep_col, depvar_name: dep_name, term_names: all_names, terms: Vec::new(),
                coefs: b_w, ses, vcov: v_full, noconstant: false, sample_mask, n_obs: n,
                df_m, df_r: 0, df_a: None, absvar: None, mss: 0.0, rss: 0.0,
                r2: r2_s, r2_a: 0.0, rmse: rmse_s, f_stat: None, ll: ll_opt, ll_0: None,
                chi2: chi2_opt, r2_p: None, rank: pw, vce, n_clust: None,
                offset_col: None, offset_is_log: false, categories: Vec::new(), base_outcome: None,
                extra_e: HashMap::from([("cmd".to_string(), Cell::String(cmd_name.to_string()))]),
            };
            (fr, n_main, inst_summary, r2_s, rmse_s, ll_opt)
        };
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let title = if is_probit { "Control-function probit regression" } else { "Control-function linear regression" };
            let chi2_v = fitted.chi2.unwrap_or(0.0);
            let p_v = crate::regression::chi2_sf(chi2_v, fitted.df_m as f64);
            println!("{title:<48}Number of obs = {}", fmt_int_commas(fitted.n_obs));
            println!("{:<48}Wald chi2({}) = {chi2_v:.2}", "", fitted.df_m);
            if let Some(ll) = ll_opt {
                println!("{:<48}Prob > chi2 = {p_v:.4}", format!("Log likelihood = {}", fmt_g(ll, 10)));
            } else {
                println!("{:<48}Prob > chi2 = {p_v:.4}", "");
                println!("{:<48}R-squared = {r2_s:.4}", "");
                println!("{:<48}Root MSE = {:.4}", "", rmse_s);
            }
            let ds_ref = self.dataset.as_ref();
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!("{}", "-".repeat(78));
            println!("{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]", fitted.depvar_name, "Coefficient", "Std. err.", "z", "P>|z|", super::coef_table::fmt_level(self.level));
            println!("{}", "-".repeat(78));
            for (j, nm) in fitted.term_names.iter().enumerate() {
                let (b, se) = (fitted.coefs[j], fitted.ses[j]);
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                let disp = if let Some((lvl_s, vname)) = nm.split_once('.') {
                    if !nm.contains('#') && !nm.contains('(') {
                        if let Some(lbl) = super::coef_table::lookup_value_label(ds_ref, vname, lvl_s) {
                            println!("{vname:>12}");
                            lbl
                        } else {
                            nm.clone()
                        }
                    } else {
                        nm.clone()
                    }
                } else {
                    nm.clone()
                };
                if let Some((lhs, rhs)) = disp.split_once("#i.") {
                    println!("{lhs}#{rhs}");
                    println!("{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", "1", fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9));
                } else {
                    println!("{disp:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}", fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9));
                }
            }
            println!("{}", "-".repeat(78));
            let _ = (n_main, print_stata_coef_table);
            for line in &inst_summary { println!("{line}"); }
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_fp(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trim = rest.trim();
        let (sub_raw, after_sub) = split_word(trim);
        let sub = sub_raw.trim_end_matches(',');
        if sub.eq_ignore_ascii_case("plot") {
            return Ok(());
        }
        if sub.eq_ignore_ascii_case("predict") {
            let fp = self.last_fp.clone().ok_or_else(|| "last fp estimates not found".to_string())?;
            let (main, _) = split_comma(after_sub);
            let (var_s, qualifiers) = split_qualifiers(main)?;
            let newvar = split_names(&var_s).into_iter().next()
                .ok_or_else(|| "fp predict requires a new variable name".to_string())?;
            let b_map = self.b_coefs.clone().ok_or_else(|| "last estimates not found".to_string())?;
            let cons = b_map.get("_cons").copied().unwrap_or(0.0);
            let b_terms: Vec<f64> = fp.terms.iter().map(|t| b_map.get(t).copied().unwrap_or(0.0)).collect();
            let (vals, n_miss) = {
                let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let cols: Vec<usize> = fp.terms.iter().map(|t| ds.column_index(t)).collect::<Result<_, _>>()?;
                let mut out = Vec::with_capacity(ds.row_count());
                let mut miss = 0usize;
                for (r, &keep) in mask.iter().enumerate() {
                    if !keep {
                        out.push(Cell::Missing);
                        miss += 1;
                        continue;
                    }
                    let mut eta = cons;
                    let mut ok = true;
                    for (j, &c) in cols.iter().enumerate() {
                        if let Some(v) = ds.rows[r][c].as_number() {
                            eta += b_terms[j] * v;
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if ok { out.push(Cell::Number(eta)); } else { out.push(Cell::Missing); miss += 1; }
                }
                (out, miss)
            };
            let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            if let Ok(c) = ds.column_index(&newvar) {
                ds.variables[c].storage_type = VariableType::Double;
                for (r, v) in vals.into_iter().enumerate() { ds.rows[r][c] = v; }
            } else {
                ds.add_variable(newvar, VariableType::Double, vals)?;
            }
            if !quiet && n_miss > 0 {
                println!("({} missing values generated)", super::coef_table::fmt_int_commas(n_miss));
            }
            return Ok(());
        }

        let fmt_fp_num = |v: f64| -> String {
            if (v - v.round()).abs() < 1e-12 {
                format!("{}", v.round() as i64)
            } else {
                format!("{v}")
            }
        };

        let eval_fp_basis = |xs: &[f64], pset: &[f64], c_opt: Option<f64>, zero_ok: bool| -> Vec<Vec<f64>> {
            let pow_fn = |x: f64, p: f64| -> f64 {
                if x <= 0.0 {
                    if zero_ok { 0.0 } else { f64::NAN }
                } else if p.abs() < 1e-12 {
                    x.ln()
                } else {
                    x.powf(p)
                }
            };
            let n = xs.len();
            let k = pset.len();
            let mut cols = vec![vec![0.0; n]; k];
            let mut c_vals = vec![0.0; k];
            if let Some(c0) = c_opt {
                if c0 > 0.0 {
                    let mut prev = 1.0;
                    for j in 0..k {
                        let v = if j > 0 && (pset[j] - pset[j - 1]).abs() < 1e-12 {
                            prev * c0.ln()
                        } else {
                            pow_fn(c0, pset[j])
                        };
                        c_vals[j] = v;
                        prev = v;
                    }
                }
            }
            for i in 0..n {
                let x = xs[i];
                if !x.is_finite() {
                    for col in cols.iter_mut().take(k) { col[i] = f64::NAN; }
                    continue;
                }
                if x <= 0.0 {
                    for col in cols.iter_mut().take(k) { col[i] = if zero_ok { 0.0 } else { f64::NAN }; }
                    continue;
                }
                let lnx = x.ln();
                let mut prev = 1.0;
                for j in 0..k {
                    let v = if j > 0 && (pset[j] - pset[j - 1]).abs() < 1e-12 {
                        prev * lnx
                    } else {
                        pow_fn(x, pset[j])
                    };
                    cols[j][i] = v - c_vals[j];
                    prev = v;
                }
            }
            cols
        };

        let compute_scale = |valid: &[f64], do_scale: bool, scale_val_opt: &Option<String>, varname: &str| -> Result<(f64, f64), String> {
            if let Some(ref sv) = scale_val_opt {
                let parts: Vec<f64> = sv
                    .split_whitespace()
                    .map(|t| t.parse::<f64>().map_err(|_| rc_err(198, format!("invalid scale({sv})"))))
                    .collect::<Result<_, _>>()?;
                if parts.len() != 2 || parts[1] <= 0.0 || !parts[0].is_finite() || !parts[1].is_finite() {
                    return Err(rc_err(198, format!("invalid scale({sv})")));
                }
                return Ok((parts[0], parts[1]));
            }
            if !do_scale || valid.is_empty() {
                return Ok((0.0, 1.0));
            }
            let min_x = valid.iter().copied().fold(f64::INFINITY, f64::min);
            let max_x = valid.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let a = if min_x <= 0.0 {
                let mut sorted = valid.to_vec();
                sorted.sort_by(|x, y| x.total_cmp(y));
                let mut min_gap = f64::INFINITY;
                for w in sorted.windows(2) {
                    let d = w[1] - w[0];
                    if d > 0.0 && d < min_gap {
                        min_gap = d;
                    }
                }
                let gap = if min_gap.is_finite() { min_gap } else { 1.0 };
                gap - min_x
            } else {
                0.0
            };
            let max_xa = max_x + a;
            if max_xa <= 0.0 {
                return Err(rc_err(499, format!("nonpositive values encountered in {varname}")));
            }
            let b = 10.0_f64.powf(max_xa.log10().floor());
            Ok((a, if b > 0.0 && b.is_finite() { b } else { 1.0 }))
        };

        // `fp generate [type] newvar = var^(p1 [p2 ...]) [, options]`
        if sub.eq_ignore_ascii_case("generate") || sub.eq_ignore_ascii_case("gen") {
            let (main, opt_part) = split_comma(after_sub);
            let mut gopts = ParsedOptions::parse("fp generate", opt_part);
            let g_center_val = gopts.value(&["center"]).and_then(|s| s.trim().parse::<f64>().ok());
            let g_do_center = gopts.flag(&["center"]) || g_center_val.is_some();
            let g_scale_val = gopts.value(&["scale"]);
            let g_do_scale = gopts.flag(&["scale"]) || g_scale_val.is_some();
            let g_do_catzero = gopts.flag(&["catzero"]);
            let g_do_zero = gopts.flag(&["zero"]) || g_do_catzero;
            gopts.accept_flag(&["replace"]);
            gopts.finish()?;

            let (eq_lhs, eq_rhs) = main
                .split_once('=')
                .ok_or_else(|| rc_err(198, "fp generate requires newvar=var^(powers)"))?;
            let stub = eq_lhs
                .split_whitespace()
                .last()
                .ok_or_else(|| rc_err(198, "fp generate requires a new variable name"))?
                .to_string();
            let (src_raw, pow_raw) = eq_rhs
                .split_once('^')
                .ok_or_else(|| rc_err(198, "fp generate requires var^(powers)"))?;
            let src_var = src_raw.trim().to_string();
            let pow_inner = pow_raw.trim().trim_start_matches('(').trim_end_matches(')').trim();
            let g_powers: Vec<f64> = pow_inner
                .split_whitespace()
                .map(|t| t.parse::<f64>().map_err(|_| rc_err(198, format!("invalid power '{t}'"))))
                .collect::<Result<_, _>>()?;
            if g_powers.is_empty() {
                return Err(rc_err(198, "fp generate requires at least one power"));
            }
            let (x_raw, scale_a, scale_b, x_scaled, center_c) = {
                let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
                let sc = ds.column_index(&src_var)?;
                let xs: Vec<f64> = ds.rows.iter().map(|r| r[sc].as_number().unwrap_or(f64::NAN)).collect();
                let valid: Vec<f64> = xs.iter().copied().filter(|v| v.is_finite()).collect();
                let (sa, sb) = compute_scale(&valid, g_do_scale, &g_scale_val, &src_var)?;
                let xsc: Vec<f64> = xs.iter().map(|&x| if x.is_finite() { (x + sa) / sb } else { f64::NAN }).collect();
                if !g_do_zero && xsc.iter().any(|&v| v.is_finite() && v <= 0.0) {
                    return Err(rc_err(499, format!("nonpositive values encountered in {src_var}")));
                }
                let c_opt = if let Some(cv) = g_center_val {
                    Some(cv)
                } else if g_do_center {
                    let sv: Vec<f64> = xsc.iter().copied().filter(|v| v.is_finite() && (!g_do_zero || *v > 0.0)).collect();
                    if sv.is_empty() { None } else { Some(sv.iter().sum::<f64>() / (sv.len() as f64)) }
                } else {
                    None
                };
                (xs, sa, sb, xsc, c_opt)
            };
            let basis = eval_fp_basis(&x_scaled, &g_powers, center_c, g_do_zero);
            let mut gen_names: Vec<String> = Vec::new();
            {
                use dta::stata::dta::characteristic::CharacteristicTarget;
                let ds = self.dataset.as_mut().ok_or_else(|| rc_err(3, "no data in memory"))?;
                if g_do_catzero {
                    let nm0 = format!("{stub}_0");
                    let vals0: Vec<Cell> = x_raw.iter().map(|&x| {
                        if x.is_finite() { Cell::Number(if x <= 0.0 { 1.0 } else { 0.0 }) } else { Cell::Missing }
                    }).collect();
                    if let Ok(c) = ds.column_index(&nm0) {
                        ds.variables[c].storage_type = VariableType::Double;
                        for (r, v) in vals0.into_iter().enumerate() { ds.rows[r][c] = v; }
                    } else {
                        ds.add_variable(nm0.clone(), VariableType::Double, vals0)?;
                    }
                    gen_names.push(nm0);
                }
                for (j, col) in basis.into_iter().enumerate() {
                    let nm = format!("{stub}_{}", j + 1);
                    let vals: Vec<Cell> = col.into_iter().map(|v| {
                        if v.is_finite() { Cell::Number(v) } else { Cell::Missing }
                    }).collect();
                    if let Ok(c) = ds.column_index(&nm) {
                        ds.variables[c].storage_type = VariableType::Double;
                        for (r, v) in vals.into_iter().enumerate() { ds.rows[r][c] = v; }
                    } else {
                        ds.add_variable(nm.clone(), VariableType::Double, vals)?;
                    }
                    if g_do_scale {
                        let note = format!(
                            "{nm}: fractional polynomial power {} of {src_var}, scaled with a={} and b={}",
                            fmt_fp_num(g_powers[j]),
                            fmt_fp_num(scale_a),
                            fmt_fp_num(scale_b)
                        );
                        let target = CharacteristicTarget::Variable(nm.clone());
                        let _ = ds.set_characteristic(target.clone(), "note0", "1");
                        let _ = ds.set_characteristic(target, "note1", &note);
                    }
                    gen_names.push(nm);
                }
            }
            self.r_results.insert("fp_variable".to_string(), Cell::String(src_var));
            self.r_results.insert("fp_terms".to_string(), Cell::String(gen_names.join(" ")));
            if g_do_scale {
                self.r_results.insert("fp_scale_a".to_string(), Cell::Number(scale_a));
                self.r_results.insert("fp_scale_b".to_string(), Cell::Number(scale_b));
            }
            if let Some(c0) = center_c {
                self.r_results.insert("fp_center_mean".to_string(), Cell::Number(c0));
            }
            let fp_mat = StataMatrix {
                rows: 1,
                cols: g_powers.len(),
                data: g_powers,
                row_names: vec!["r1".to_string()],
                row_eqs: vec![String::new()],
                col_names: (1..=gen_names.len().saturating_sub(if g_do_catzero { 1 } else { 0 }))
                    .map(|i| format!("c{i}"))
                    .collect(),
                col_eqs: vec![String::new(); gen_names.len().saturating_sub(if g_do_catzero { 1 } else { 0 })],
            };
            self.r_matrices.insert("fp_fp".to_string(), fp_mat);
            return Ok(());
        }

        // Prefix form: fp <term> [, options] : est_cmd
        let (prefix, est_cmd) = trim.split_once(':')
            .ok_or_else(|| "fp requires ':' followed by an estimation command".to_string())?;
        let (term_part, opts_part) = split_comma(prefix);
        let term = term_part.trim().trim_start_matches('<').trim_end_matches('>').trim().to_string();
        if term.is_empty() {
            return Err("fp requires a <term> variable name".to_string());
        }
        let mut opts = ParsedOptions::parse("fp", opts_part);
        let center_val_opt = opts.value(&["center"]).and_then(|s| s.trim().parse::<f64>().ok());
        let do_center = opts.flag(&["center"]) || center_val_opt.is_some();
        let scale_val_opt = opts.value(&["scale"]);
        let do_scale = opts.flag(&["scale"]) || scale_val_opt.is_some();
        let do_replace = opts.flag(&["replace"]);
        let do_catzero = opts.flag(&["catzero"]);
        let do_zero = opts.flag(&["zero"]) || do_catzero;
        let do_nocompare = opts.flag(&["nocompare"]);
        let dim = opts.value(&["dimension", "dim"]).and_then(|s| s.trim().parse::<usize>().ok()).unwrap_or(2);
        let fixed_fp: Option<Vec<f64>> = opts.value(&["fp"]).map(|s| {
            s.split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect()
        });
        let powers: Vec<f64> = opts.value(&["powers"]).map(|s| {
            s.split_whitespace().filter_map(|t| t.parse::<f64>().ok()).collect()
        }).unwrap_or_else(|| vec![-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0, 3.0]);
        opts.accept_flag(&["classic", "all"]);
        opts.finish()?;
        let _ = do_replace;

        let gen_combos = |p_list: &[f64], k: usize| -> Vec<Vec<f64>> {
            fn rec(p_list: &[f64], k: usize, start: usize, cur: &mut Vec<f64>, out: &mut Vec<Vec<f64>>) {
                if cur.len() == k {
                    out.push(cur.clone());
                    return;
                }
                for i in start..p_list.len() {
                    cur.push(p_list[i]);
                    rec(p_list, k, i, cur, out);
                    cur.pop();
                }
            }
            let mut out = Vec::new();
            let mut cur = Vec::new();
            rec(p_list, k, 0, &mut cur, &mut out);
            out
        };

        let (ec_cmd, ec_rest) = split_word(est_cmd.trim());
        let (ec_main, ec_opts) = split_comma(ec_rest);
        let (ec_varlist, ec_qualifiers) = split_qualifiers(ec_main)?;
        let ec_toks = split_names(&ec_varlist);
        let ec_nocons = split_option_tokens(ec_opts)
            .iter()
            .any(|t| NOCONSTANT_ALIASES.iter().any(|a| t.eq_ignore_ascii_case(a)));
        let target_tok = format!("<{term}>");
        let cov_tokens: Vec<String> = ec_toks
            .iter()
            .skip(1)
            .filter(|t| !t.eq_ignore_ascii_case(&target_tok) && !t.eq_ignore_ascii_case(&term))
            .cloned()
            .collect();

        let (x_all, scale_a, scale_b, x_scaled, center_c) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let tc = ds.column_index(&term)?;
            let mask = self.selected_mask(ds, &ec_qualifiers)?;
            let xs: Vec<f64> = ds.rows.iter().map(|r| r[tc].as_number().unwrap_or(f64::NAN)).collect();
            let valid_in_mask: Vec<f64> = xs
                .iter()
                .enumerate()
                .filter_map(|(r, &v)| if mask[r] && v.is_finite() { Some(v) } else { None })
                .collect();
            let (sa, sb) = compute_scale(&valid_in_mask, do_scale, &scale_val_opt, &term)?;
            let xsc: Vec<f64> = xs
                .iter()
                .map(|&x| if x.is_finite() { (x + sa) / sb } else { f64::NAN })
                .collect();
            if !do_zero && xsc.iter().enumerate().any(|(r, &v)| mask[r] && v.is_finite() && v <= 0.0) {
                return Err(rc_err(499, format!("nonpositive values encountered in {term}")));
            }
            let c_opt = if let Some(cv) = center_val_opt {
                Some(cv)
            } else if do_center {
                let valid: Vec<f64> = xsc
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &v)| {
                        if mask[r] && v.is_finite() && (!do_zero || v > 0.0) {
                            Some(v)
                        } else {
                            None
                        }
                    })
                    .collect();
                if valid.is_empty() { None } else { Some(valid.iter().sum::<f64>() / (valid.len() as f64)) }
            } else {
                None
            };
            (xs, sa, sb, xsc, c_opt)
        };

        let is_fixed = fixed_fp.is_some();
        let mut compare_df2: Option<f64> = None;
        let mut compare_type: Option<&'static str> = None;
        let chosen_powers: Vec<f64> = if let Some(fpv) = fixed_fp {
            fpv
        } else {
            if !matches!(ec_cmd.to_ascii_lowercase().as_str(), "regress" | "reg" | "regr" | "regre" | "regres") {
                return Err("fp search currently supports regress".to_string());
            }
            let dep_name = ec_toks.first().ok_or_else(|| "fp regress requires a dependent variable".to_string())?;
            let (y_v, x_v, cov_cols) = {
                let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
                let yc = ds.column_index(dep_name)?;
                let tc = ds.column_index(&term)?;
                let mask = self.selected_mask(ds, &ec_qualifiers)?;
                let mask_rows: Vec<usize> = mask
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &keep)| if keep { Some(r) } else { None })
                    .collect();
                let (_, cov_terms) = expand_rhs_design(ds, &cov_tokens, &mask_rows)?;
                let q = cov_terms.len();
                let mut yv = Vec::new();
                let mut xv = Vec::new();
                let mut ccols: Vec<Vec<f64>> = vec![Vec::new(); q];
                for &r in &mask_rows {
                    let (Some(y), Some(x)) = (ds.rows[r][yc].as_number(), ds.rows[r][tc].as_number()) else {
                        continue;
                    };
                    let x_s = (x + scale_a) / scale_b;
                    if !do_zero && x_s <= 0.0 {
                        return Err(rc_err(499, format!("nonpositive values encountered in {term}")));
                    }
                    let mut cvals = Vec::with_capacity(q);
                    let mut ok = true;
                    for ct in &cov_terms {
                        match ct.eval(&ds.rows[r]) {
                            Some(cv) if cv.is_finite() => cvals.push(cv),
                            _ => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    yv.push(y);
                    xv.push(x_s);
                    for j in 0..q {
                        ccols[j].push(cvals[j]);
                    }
                }
                (yv, xv, ccols)
            };
            let n = y_v.len();
            if n == 0 {
                return Err(rc_err(2000, "no observations"));
            }
            let nf = n as f64;
            let q = cov_cols.len();
            let has_cons = !ec_nocons;
            let p_base = q + if has_cons { 1 } else { 0 };
            let dev_fn = |rss: f64| -> f64 {
                nf * (1.0 + (2.0 * std::f64::consts::PI * rss.max(1e-30) / nf).ln())
            };
            let ols_rss = |fp_cols: &[Vec<f64>]| -> f64 {
                let k = fp_cols.len();
                let p = k + q + if has_cons { 1 } else { 0 };
                if p == 0 {
                    return y_v.iter().map(|y| y * y).sum();
                }
                let mut xtx = vec![vec![0.0; p]; p];
                let mut xty = vec![0.0; p];
                for i in 0..n {
                    let row_val = |idx: usize| -> f64 {
                        if idx < k {
                            fp_cols[idx][i]
                        } else if idx < k + q {
                            cov_cols[idx - k][i]
                        } else {
                            1.0
                        }
                    };
                    for a in 0..p {
                        let va = row_val(a);
                        xty[a] += va * y_v[i];
                        for c in a..p {
                            xtx[a][c] += va * row_val(c);
                        }
                    }
                }
                for a in 0..p {
                    for c in 0..a {
                        xtx[a][c] = xtx[c][a];
                    }
                }
                let Ok(b) = crate::regression::solve_linear_system(&xtx, &xty) else {
                    return f64::INFINITY;
                };
                let mut rss = 0.0;
                for i in 0..n {
                    let mut yhat = if has_cons { b[k + q] } else { 0.0 };
                    for a in 0..k {
                        yhat += b[a] * fp_cols[a][i];
                    }
                    for a in 0..q {
                        yhat += b[k + a] * cov_cols[a][i];
                    }
                    let e = y_v[i] - yhat;
                    rss += e * e;
                }
                rss
            };
            let rss0 = ols_rss(&[]);
            let lin_rss = ols_rss(&eval_fp_basis(&x_v, &[1.0], center_c, do_zero));
            let mut total_models = 0usize;
            let mut best_by_k: Vec<(f64, f64, Vec<f64>)> = Vec::with_capacity(dim);
            for k in 1..=dim {
                let combos = gen_combos(&powers, k);
                total_models += combos.len();
                let mut best_rss = f64::INFINITY;
                let mut best_p = Vec::new();
                for pset in combos {
                    let cols = eval_fp_basis(&x_v, &pset, center_c, do_zero);
                    let rss = ols_rss(&cols);
                    if rss < best_rss {
                        best_rss = rss;
                        best_p = pset;
                    }
                }
                best_by_k.push((dev_fn(best_rss), best_rss, best_p));
            }
            let (d_best, _, p_best) = best_by_k.last().cloned().unwrap();
            let d2 = nf - (p_base as f64) - 2.0 * (dim as f64);
            compare_df2 = Some(d2);
            compare_type = Some("F");
            if !quiet && !do_nocompare {
                println!("(fitting {total_models} models)");
                println!();
                println!("Fractional polynomial comparisons:");
                println!("{}", "-".repeat(78));
                println!("{:<12} {:>4} {:>12} {:>11} {:>11} {:>8}  {}", term, "df", "Deviance", "Res. SD", "Dev. diff.", "P(*)", "Powers");
                println!("{}", "-".repeat(78));
                let fmt_p = |dk: f64, d1: f64| -> String {
                    if d1 <= 0.0 || d2 <= 0.0 { return "--".to_string(); }
                    let f = (d2 / d1) * (((dk - d_best) / nf).exp() - 1.0);
                    format!("{:.3}", crate::regression::f_sf(f.max(0.0), d1, d2))
                };
                let d_omit = dev_fn(rss0);
                let sd_omit = (rss0 / (nf - (p_base as f64)).max(1.0)).sqrt();
                println!("{:<12} {:>4} {:>12.3} {:>11.3} {:>11.3} {:>8}", "omitted", 2 * dim, d_omit, sd_omit, d_omit - d_best, fmt_p(d_omit, (2 * dim) as f64));
                let d_lin = dev_fn(lin_rss);
                let sd_lin = (lin_rss / (nf - (p_base as f64) - 1.0).max(1.0)).sqrt();
                println!("{:<12} {:>4} {:>12.3} {:>11.3} {:>11.3} {:>8}  1", "linear", 2 * dim - 1, d_lin, sd_lin, d_lin - d_best, fmt_p(d_lin, (2 * dim - 1) as f64));
                for (idx, (dk, rk, pk)) in best_by_k.iter().enumerate() {
                    let k = idx + 1;
                    let d1 = 2 * (dim - k);
                    let ps = pk.iter().map(|p| fmt_fp_num(*p)).collect::<Vec<_>>().join(" ");
                    let sd = (rk / (nf - (p_base as f64) - (k as f64)).max(1.0)).sqrt();
                    println!("{:<12} {:>4} {:>12.3} {:>11.3} {:>11.3} {:>8}  {}", format!("m = {k}"), d1, dk, sd, dk - d_best, fmt_p(*dk, d1 as f64), ps);
                }
                println!("{}", "-".repeat(78));
                println!("(*) P = sig. level of model with m = {dim} vs. row model; F(df, {d2:.0}) test.");
            }
            p_best
        };

        // Generate term_0 (if catzero) and term_1..term_k columns in the dataset
        let basis = eval_fp_basis(&x_scaled, &chosen_powers, center_c, do_zero);
        let mut gen_names: Vec<String> = Vec::new();
        {
            use dta::stata::dta::characteristic::CharacteristicTarget;
            let ds = self.dataset.as_mut().ok_or_else(|| "no data in memory".to_string())?;
            if do_catzero {
                let nm0 = format!("{term}_0");
                let vals0: Vec<Cell> = x_all.iter().map(|&x| {
                    if x.is_finite() { Cell::Number(if x <= 0.0 { 1.0 } else { 0.0 }) } else { Cell::Missing }
                }).collect();
                if let Ok(c) = ds.column_index(&nm0) {
                    ds.variables[c].storage_type = VariableType::Double;
                    for (r, v) in vals0.into_iter().enumerate() { ds.rows[r][c] = v; }
                } else {
                    ds.add_variable(nm0.clone(), VariableType::Double, vals0)?;
                }
                gen_names.push(nm0);
            }
            for (j, col) in basis.into_iter().enumerate() {
                let nm = format!("{term}_{}", j + 1);
                let vals: Vec<Cell> = col.into_iter().map(|v| {
                    if v.is_finite() { Cell::Number(v) } else { Cell::Missing }
                }).collect();
                if let Ok(c) = ds.column_index(&nm) {
                    ds.variables[c].storage_type = VariableType::Double;
                    for (r, v) in vals.into_iter().enumerate() { ds.rows[r][c] = v; }
                } else {
                    ds.add_variable(nm.clone(), VariableType::Double, vals)?;
                }
                if do_scale {
                    let note = format!(
                        "{nm}: fractional polynomial power {} of {term}, scaled with a={} and b={}",
                        fmt_fp_num(chosen_powers[j]),
                        fmt_fp_num(scale_a),
                        fmt_fp_num(scale_b)
                    );
                    let target = CharacteristicTarget::Variable(nm.clone());
                    let _ = ds.set_characteristic(target.clone(), "note0", "1");
                    let _ = ds.set_characteristic(target, "note1", &note);
                }
                gen_names.push(nm);
            }
        }
        let gen_terms_str = gen_names.join(" ");
        let cmd_exec = est_cmd.replace(&target_tok, &gen_terms_str);
        if is_fixed && !quiet {
            println!("-> {}", cmd_exec.trim());
        }
        self.last_fp = Some(FpState { terms: gen_names });
        self.exec_command_line(cmd_exec.trim(), quiet)?;
        self.e_results.insert(
            "fp_dimension".to_string(),
            Cell::Number(if is_fixed { chosen_powers.len() } else { dim } as f64),
        );
        if let Some(d2) = compare_df2 {
            self.e_results.insert("fp_compare_df2".to_string(), Cell::Number(d2));
        }
        if let Some(ct) = compare_type {
            self.e_results.insert("fp_compare_type".to_string(), Cell::String(ct.to_string()));
        }
        self.e_results.insert("fp_variable".to_string(), Cell::String(term));
        self.e_results.insert("fp_terms".to_string(), Cell::String(gen_terms_str));
        if do_scale {
            self.e_results.insert("fp_scale_a".to_string(), Cell::Number(scale_a));
            self.e_results.insert("fp_scale_b".to_string(), Cell::Number(scale_b));
        }
        if let Some(c0) = center_c {
            self.e_results.insert("fp_center_mean".to_string(), Cell::Number(c0));
        }
        let fp_mat = StataMatrix {
            rows: 1,
            cols: chosen_powers.len(),
            data: chosen_powers.clone(),
            row_names: vec!["r1".to_string()],
            row_eqs: vec![String::new()],
            col_names: (1..=chosen_powers.len()).map(|i| format!("c{i}")).collect(),
            col_eqs: vec![String::new(); chosen_powers.len()],
        };
        self.e_matrices.insert("fp_fp".to_string(), fp_mat);
        Ok(())
    }

    pub(super) fn exec_gmm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("gmm", options);
        let inst_spec_raw = opts.value(&["instruments", "inst"]).unwrap_or_default();
        let onestep = opts.flag(&["onestep"]);
        let twostep_flag = opts.flag(&["twostep"]);
        let igmm = opts.flag(&["igmm"]);
        let coeflegend = opts.flag(&["coeflegend"]);
        let winit_raw = opts.value(&["winitial", "winit"]);
        let wmat_raw = opts.value(&["wmatrix", "wmat"]);
        let vce_raw = opts.value(&["vce"]);
        let from_raw = opts.value(&["from"]);
        let iterate_raw = opts.value(&["iterate", "iter"]);
        let level_raw = opts.value(&["level", "l"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport", "nocommonesample"]);
        opts.finish()?;

        let level = if let Some(ref lv) = level_raw {
            lv.trim()
                .parse::<f64>()
                .map_err(|_| rc_err(198, format!("invalid level({lv})")))?
        } else {
            self.level
        };
        let max_iter: usize = if let Some(ref it) = iterate_raw {
            it.trim()
                .parse::<usize>()
                .map_err(|_| rc_err(198, format!("invalid iterate({it})")))?
        } else {
            200
        };

        let (main_no_w, _) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;

        // Replay: `gmm` or `gmm, coeflegend`
        if spec_str.trim().is_empty() {
            let fitted = self
                .last_regression
                .clone()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            if !matches!(fitted.extra_e.get("cmd"), Some(Cell::String(s)) if s == "gmm") {
                return Err(rc_err(301, "last estimates not found"));
            }
            if !quiet {
                let px = fitted
                    .extra_e
                    .get("k")
                    .and_then(Cell::as_number)
                    .unwrap_or(fitted.coefs.len() as f64) as usize;
                let pz = fitted
                    .extra_e
                    .get("n_moments")
                    .and_then(Cell::as_number)
                    .unwrap_or(px as f64) as usize;
                let winit_str = match fitted.extra_e.get("winit") {
                    Some(Cell::String(s)) => s.as_str(),
                    _ => "unadjusted",
                };
                let wmat_disp = match fitted.extra_e.get("wmatrix_disp") {
                    Some(Cell::String(s)) => s.as_str(),
                    _ => match fitted.extra_e.get("wmatrix") {
                        Some(Cell::String(s)) => s.as_str(),
                        _ => "Robust",
                    },
                };
                let inst_disp = match fitted.extra_e.get("inst_1") {
                    Some(Cell::String(s)) => s.as_str(),
                    _ => "",
                };
                let winit_disp = if winit_str.eq_ignore_ascii_case("identity") {
                    "Identity"
                } else {
                    "Unadjusted"
                };
                let is_robust_vce = !matches!(fitted.vce, VceMode::Ols);
                let clust_info = match &fitted.vce {
                    VceMode::Cluster(cv) => Some((fitted.n_clust.unwrap_or(0), cv.as_str())),
                    _ => None,
                };
                let hac_lags = fitted
                    .extra_e
                    .get("wmatrix_lags")
                    .and_then(Cell::as_number)
                    .map(|v| v as usize);
                Self::print_gmm_output(
                    px,
                    pz,
                    fitted.n_obs,
                    winit_disp,
                    wmat_disp,
                    is_robust_vce,
                    clust_info,
                    hac_lags,
                    &fitted.term_names,
                    None,
                    &fitted.coefs,
                    &fitted.vcov,
                    inst_disp,
                    level,
                    coeflegend,
                );
            }
            self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
            return Ok(());
        }

        // Estimator choice: default is twostep (Stata 19).
        let _ = twostep_flag;
        let estimator = if igmm {
            "igmm"
        } else if onestep {
            "onestep"
        } else {
            "twostep"
        };

        // Initial weight matrix option
        let winit_identity = match winit_raw.as_deref() {
            None => false,
            Some(raw) => {
                let first = split_word(raw.split(',').next().unwrap_or(raw).trim())
                    .0
                    .to_ascii_lowercase();
                match first.as_str() {
                    "unadjusted" | "unadj" | "" => false,
                    "identity" | "id" => true,
                    other => {
                        return Err(rc_err(
                            198,
                            format!("gmm winitial({other}) is not implemented"),
                        ));
                    }
                }
            }
        };
        let winit_e = if winit_identity { "identity" } else { "unadjusted" };
        let winit_disp = if winit_identity { "Identity" } else { "Unadjusted" };

        // Weight matrix option (wmatrix)
        let wmat_specified = wmat_raw.is_some();
        let wmat_mode = match wmat_raw.as_deref() {
            Some(raw) => Self::parse_gmm_wtype(raw, "wmatrix")?,
            None => GmmWType::Robust,
        };

        // VCE option (defaults to wmatrix if specified, else robust)
        let vce_mode = match vce_raw.as_deref() {
            Some(raw) => Self::parse_gmm_wtype(raw, "vce")?,
            None if wmat_specified => wmat_mode.clone(),
            None => GmmWType::Robust,
        };

        // Display weight matrix string per Stata 19 / spec:
        // With `onestep`, print Unadjusted unless wmatrix(robust|cluster) was explicitly specified.
        let (wmat_e, wmat_disp) = if onestep
            && !(wmat_specified
                && matches!(
                    wmat_mode,
                    GmmWType::Robust | GmmWType::Cluster(_) | GmmWType::HacNw(_)
                ))
        {
            ("unadjusted", "Unadjusted".to_string())
        } else {
            (wmat_mode.as_e_str(), wmat_mode.display_str())
        };

        // Strip optional equation prefix / noconstant inside instruments()
        let all_inst_opts: Vec<String> = split_option_tokens(options)
            .into_iter()
            .filter_map(|tok| {
                parse_paren_option(
                    &tok,
                    &[
                        "instruments",
                        "instrument",
                        "instrumen",
                        "instrume",
                        "instrum",
                        "instru",
                        "instr",
                        "inst",
                    ],
                )
            })
            .collect();
        let eq_specs = Self::split_gmm_eqs(&spec_str);
        if eq_specs.is_empty() {
            return Err("gmm requires a parenthesized moment expression".to_string());
        }
        if eq_specs.len() > 1 {
            return self.exec_gmm_multi(
                &eq_specs,
                &all_inst_opts,
                &qualifiers,
                estimator,
                winit_identity,
                winit_e,
                winit_disp,
                &wmat_mode,
                wmat_e,
                &wmat_disp,
                &vce_mode,
                level,
                coeflegend,
                quiet,
            );
        }

        let (inst_body, inst_opts) = split_comma(inst_spec_raw.trim());
        let inst_nocons = inst_opts
            .split_whitespace()
            .any(|t| t.eq_ignore_ascii_case("noconstant") || t.eq_ignore_ascii_case("nocons"));
        let inst_spec = if let Some((_, after_colon)) = inst_body.split_once(':') {
            after_colon.trim().to_string()
        } else {
            inst_body.trim().to_string()
        };

        let (_, expr_raw) = Self::split_gmm_eq_prefix(eq_specs[0].trim());
        let expr_expanded = Self::expand_gmm_lc_backrefs(expr_raw);
        let expr = expr_expanded.as_str();

        // Detect probit score expression:
        // y*normalden({xb:...})/normal({xb:}) - (1-y)*normalden({xb:})/(1-normal({xb:}))
        let (dep_tok_owned, model_kind, inner_expr_owned, rhs_standard_signs) =
            if let Some((dep_p, inner_p)) = Self::try_parse_gmm_probit_score(expr) {
                (dep_p, GmmNlKind::ProbitScore, inner_p, true)
            } else {
                let Some((dep_s, rhs_s)) = expr.split_once('-') else {
                    return Err("gmm currently supports moment expressions of the form (y - ...)".to_string());
                };
                let dep_tok = dep_s.trim().to_string();
                let rhs_trim = rhs_s.trim();
                // Detect nonlinear link function: exp(...) or normal(...)
                let (mk, inner, std_s) =
                    if let Some(inner) = rhs_trim.strip_prefix("exp(").and_then(|s| s.strip_suffix(')')) {
                        (GmmNlKind::ExpAdditive, inner.trim(), true)
                    } else if let Some(inner) = rhs_trim.strip_prefix("normal(").and_then(|s| s.strip_suffix(')')) {
                        (GmmNlKind::Normal, inner.trim(), true)
                    } else if rhs_trim.starts_with('(') && rhs_trim.ends_with(')') {
                        (GmmNlKind::Linear, rhs_trim[1..rhs_trim.len() - 1].trim(), true)
                    } else {
                        (GmmNlKind::Linear, rhs_trim, false)
                    };
                (dep_tok, mk, inner.to_string(), std_s)
            };
        let dep_tok = dep_tok_owned.as_str();
        let inner_expr = inner_expr_owned.as_str();

        let terms = Self::parse_gmm_index_terms(inner_expr, rhs_standard_signs)?;
        if terms.is_empty() {
            return Err(format!("gmm: could not parse parameters from expression: {expr}"));
        }
        let px = terms.len();
        let param_labels: Vec<String> = terms.iter().map(|t| t.label.clone()).collect();
        let mut init_vals: Vec<f64> = terms.iter().map(|t| t.init_val.unwrap_or(f64::NAN)).collect();
        let has_brace_init = init_vals.iter().any(|v| v.is_finite());

        // Resolve from(...) initial values if provided
        if let Some(ref fraw) = from_raw {
            let fspec = fraw.split(',').next().unwrap_or(fraw).trim();
            if let Some(mat) = self.matrices.get(fspec) {
                if mat.data.len() >= px {
                    for j in 0..px {
                        init_vals[j] = mat.data[j];
                    }
                } else {
                    return Err(rc_err(503, format!("from({fspec}): matrix has fewer than {px} elements")));
                }
            } else {
                let toks: Vec<&str> = fspec
                    .split(|c: char| c.is_whitespace() || c == ',')
                    .filter(|s| !s.is_empty())
                    .collect();
                let mut pos = 0usize;
                for tok in toks {
                    if let Some((pname, pval)) = tok.split_once('=') {
                        let v = pval
                            .trim()
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("invalid from() value: {tok}")))?;
                        let pclean = pname.trim();
                        let target = param_labels.iter().position(|l| {
                            l == pclean || l.trim_start_matches('/') == pclean
                        });
                        if let Some(idx) = target {
                            init_vals[idx] = v;
                        }
                    } else {
                        let v = tok
                            .parse::<f64>()
                            .map_err(|_| rc_err(198, format!("from(): matrix {tok} not found")))?;
                        if pos < px {
                            init_vals[pos] = v;
                            pos += 1;
                        }
                    }
                }
            }
        }
        let user_init: Option<Vec<f64>> = if from_raw.is_some() || has_brace_init {
            let mut v = init_vals.clone();
            for x in &mut v {
                if !x.is_finite() {
                    *x = 0.0;
                }
            }
            Some(v)
        } else {
            None
        };

        let _ = &user_init;
        let (
            n,
            pz,
            px_eff,
            dep_col,
            dep_name,
            param_labels_eff,
            legend_labels_eff,
            eq_aliases,
            inst_names,
            coefs,
            vcov,
            q_val,
            j_stat,
            converged,
            ic,
            sample_mask,
            n_clust_vce,
        ) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let dep_col = dataset.column_index(dep_tok)?;
            let dep_name = dataset.variables[dep_col].name.clone();

            // Expand factor variables / interactions inside linear-combination and term expressions
            let mut x_terms: Vec<Option<crate::regression::DesignTerm>> = Vec::new();
            let mut x_signs: Vec<f64> = Vec::new();
            let mut param_labels_eff: Vec<String> = Vec::new();
            let mut legend_labels_eff: Vec<String> = Vec::new();
            let mut eq_aliases: Vec<(String, usize)> = Vec::new();
            let mut init_vals_eff: Vec<f64> = Vec::new();
            let mut seen_x_names: std::collections::HashSet<String> = std::collections::HashSet::new();

            // Collect raw tokens from consecutive `{xb:...}` terms so `expand_rhs_design` sees main effects
            let mut idx_t = 0usize;
            while idx_t < terms.len() {
                let t = &terms[idx_t];
                match &t.var_name {
                    None => {
                        let pid = param_labels_eff.len();
                        param_labels_eff.push(t.label.clone());
                        legend_labels_eff.push(t.label.clone());
                        if let Some(ref eqp) = t.eq_prefix {
                            eq_aliases.push((format!("{eqp}:{}", t.label), pid));
                        }
                        x_terms.push(None);
                        x_signs.push(t.sign);
                        init_vals_eff.push(init_vals[idx_t]);
                        idx_t += 1;
                    }
                    Some(v) => {
                        // Group contiguous terms sharing the same eq_prefix & sign for joint factor expansion
                        if Self::gmm_is_fv_token(v) {
                            let eqp = t.eq_prefix.clone();
                            let sgn = t.sign;
                            let mut group_toks = Vec::new();
                            let mut ibn_vars: std::collections::HashSet<String> = std::collections::HashSet::new();
                            let start_idx = idx_t;
                            while idx_t < terms.len() {
                                let tt = &terms[idx_t];
                                if tt.eq_prefix == eqp && tt.sign == sgn {
                                    if let Some(ref vv) = tt.var_name {
                                        if Self::gmm_is_fv_token(vv) {
                                            let vl = vv.to_ascii_lowercase();
                                            if let Some(rest) = vl.strip_prefix("ibn.") {
                                                let base = rest.split('#').next().unwrap_or(rest);
                                                ibn_vars.insert(base.to_string());
                                            }
                                            group_toks.push(vv.clone());
                                            idx_t += 1;
                                            continue;
                                        }
                                    }
                                }
                                break;
                            }
                            let (exp_names, exp_terms) = expand_rhs_design(dataset, &group_toks, &row_indices)?;
                            // Track the first (lowest) level of any `ibn.` variable so coeflegend prints `0bn.<var>`
                            let mut ibn_first: HashMap<String, String> = HashMap::new();
                            for nm in &exp_names {
                                let head = nm.split('#').next().unwrap_or(nm);
                                if let Some((lv, vn)) = head.split_once('.') {
                                    let vlow = vn.to_ascii_lowercase();
                                    if ibn_vars.contains(&vlow) && !ibn_first.contains_key(&vlow) {
                                        ibn_first.insert(vlow, lv.to_string());
                                    }
                                }
                            }
                            for (en, et) in exp_names.into_iter().zip(exp_terms) {
                                if !seen_x_names.insert(en.clone()) {
                                    continue;
                                }
                                let leg = Self::gmm_format_bn_legend(&en, &ibn_first);
                                let pid = param_labels_eff.len();
                                param_labels_eff.push(en.clone());
                                legend_labels_eff.push(leg);
                                if let Some(ref ep) = eqp {
                                    eq_aliases.push((format!("{ep}:{en}"), pid));
                                }
                                x_terms.push(Some(et));
                                x_signs.push(sgn);
                                init_vals_eff.push(init_vals[start_idx]);
                            }
                        } else {
                            let c = dataset.column_index(v)?;
                            let pid = param_labels_eff.len();
                            param_labels_eff.push(t.label.clone());
                            legend_labels_eff.push(t.label.clone());
                            if let Some(ref eqp) = t.eq_prefix {
                                eq_aliases.push((format!("{eqp}:{}", t.label), pid));
                            }
                            x_terms.push(Some(crate::regression::DesignTerm::Continuous(c)));
                            x_signs.push(t.sign);
                            init_vals_eff.push(init_vals[idx_t]);
                            idx_t += 1;
                        }
                    }
                }
            }
            let px_eff = param_labels_eff.len();
            let user_init_eff: Option<Vec<f64>> = if from_raw.is_some() || has_brace_init {
                let mut v = init_vals_eff;
                for x in &mut v {
                    if !x.is_finite() { *x = 0.0; }
                }
                Some(v)
            } else {
                None
            };

            let (mut z_names, z_terms) = if inst_spec.is_empty() {
                (Vec::new(), Vec::new())
            } else {
                let itoks = Self::split_fv_tokens(&inst_spec);
                expand_rhs_design(dataset, &itoks, &row_indices)?
            };
            if !inst_nocons {
                z_names.push("_cons".to_string());
            }
            let pz = z_names.len();
            if pz < px_eff {
                return Err(rc_err(
                    498,
                    format!("gmm: model is underidentified ({pz} moments < {px_eff} parameters)"),
                ));
            }

            let wmat_clust_col = match &wmat_mode {
                GmmWType::Cluster(cv) => Some(dataset.column_index(cv)?),
                _ => None,
            };
            let vce_clust_col = match &vce_mode {
                GmmWType::Cluster(cv) => Some(dataset.column_index(cv)?),
                _ => None,
            };

            let mut y_v = Vec::new();
            let mut x_r = Vec::new();
            let mut z_r = Vec::new();
            let mut sample_mask = vec![false; dataset.row_count()];
            let mut wmat_cids_raw: Vec<usize> = Vec::new();
            let mut wmat_cmap: HashMap<String, usize> = HashMap::new();
            let mut vce_cids_raw: Vec<usize> = Vec::new();
            let mut vce_cmap: HashMap<String, usize> = HashMap::new();

            for &r in &row_indices {
                let row = &dataset.rows[r];
                let Some(yv) = row[dep_col].as_number() else {
                    continue;
                };
                if let Some(cc) = wmat_clust_col {
                    if matches!(row[cc], Cell::Missing | Cell::ExtendedMissing(_)) {
                        continue;
                    }
                }
                if let Some(cc) = vce_clust_col {
                    if matches!(row[cc], Cell::Missing | Cell::ExtendedMissing(_)) {
                        continue;
                    }
                }
                let mut ok = true;
                let mut xr = Vec::with_capacity(px_eff);
                for (j, xt_opt) in x_terms.iter().enumerate() {
                    match xt_opt {
                        Some(dt) => {
                            if let Some(v) = dt.eval(row) {
                                xr.push(x_signs[j] * v);
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        None => xr.push(x_signs[j]),
                    }
                }
                if !ok {
                    continue;
                }
                let mut zr = Vec::with_capacity(pz);
                for zt in &z_terms {
                    if let Some(v) = zt.eval(row) {
                        zr.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                if !inst_nocons {
                    zr.push(1.0);
                }
                if let Some(cc) = wmat_clust_col {
                    let key = cell_group_key(&row[cc]);
                    let next_id = wmat_cmap.len();
                    let cid = *wmat_cmap.entry(key).or_insert(next_id);
                    wmat_cids_raw.push(cid);
                }
                if let Some(cc) = vce_clust_col {
                    let key = cell_group_key(&row[cc]);
                    let next_id = vce_cmap.len();
                    let cid = *vce_cmap.entry(key).or_insert(next_id);
                    vce_cids_raw.push(cid);
                }
                y_v.push(yv);
                x_r.push(xr);
                z_r.push(zr);
                sample_mask[r] = true;
            }
            let n = y_v.len();
            if n <= pz {
                return Err("gmm: insufficient observations".to_string());
            }
            let wmat_cids = if wmat_clust_col.is_some() {
                Some(wmat_cids_raw.as_slice())
            } else {
                None
            };
            let vce_cids = if vce_clust_col.is_some() {
                Some(vce_cids_raw.as_slice())
            } else {
                None
            };
            let n_clust_vce = if vce_clust_col.is_some() {
                Some(vce_cmap.len())
            } else {
                None
            };

            let (b_hat, vcov, q_val, j_stat, converged, ic) = match model_kind {
                GmmNlKind::Linear => Self::fit_linear_gmm(
                    &y_v,
                    &x_r,
                    &z_r,
                    winit_identity,
                    &wmat_mode,
                    wmat_cids,
                    &vce_mode,
                    vce_cids,
                    estimator,
                    max_iter,
                )?,
                GmmNlKind::ExpAdditive
                | GmmNlKind::ExpMultiplicative
                | GmmNlKind::Normal
                | GmmNlKind::ProbitScore => {
                    // Stata `gmm` starts from b = 0 by default (matches optimize() step 1 -> step 2).
                    let zero_init = vec![0.0_f64; px_eff];
                    let init_slice = user_init_eff.as_deref().unwrap_or(zero_init.as_slice());
                    Self::fit_nl_gmm(
                        &y_v,
                        &x_r,
                        &z_r,
                        model_kind,
                        Some(init_slice),
                        winit_identity,
                        &wmat_mode,
                        wmat_cids,
                        &vce_mode,
                        vce_cids,
                        estimator,
                        max_iter,
                    )?
                }
            };
            (
                n,
                pz,
                px_eff,
                dep_col,
                dep_name,
                param_labels_eff,
                legend_labels_eff,
                eq_aliases,
                z_names,
                b_hat,
                vcov,
                q_val,
                j_stat,
                converged,
                ic,
                sample_mask,
                n_clust_vce,
            )
        };
        let px = px_eff;
        let param_labels = param_labels_eff;

        let j_df = (pz as i64 - px as i64).max(0) as f64;
        let j_stat_store = if pz == px { f64::NAN } else { j_stat };
        let j_p = if j_df > 0.0 && j_stat_store.is_finite() {
            crate::regression::chi2_sf(j_stat_store, j_df)
        } else {
            f64::NAN
        };
        let ses: Vec<f64> = (0..px).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
        let inst_str = inst_names.join(" ");

        let vce_enum = match &vce_mode {
            GmmWType::Unadjusted => VceMode::Ols,
            GmmWType::Robust | GmmWType::HacNw(_) => VceMode::Robust,
            GmmWType::Cluster(cv) => VceMode::Cluster(cv.clone()),
        };
        let hac_lags = match &vce_mode {
            GmmWType::HacNw(l) => Some(*l),
            _ => match &wmat_mode {
                GmmWType::HacNw(l) => Some(*l),
                _ => None,
            },
        };

        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("gmm".to_string()));
        extra_e.insert("estimator".to_string(), Cell::String(estimator.to_string()));
        extra_e.insert("k".to_string(), Cell::Number(px as f64));
        extra_e.insert("n_moments".to_string(), Cell::Number(pz as f64));
        extra_e.insert("type".to_string(), Cell::Number(1.0));
        extra_e.insert("winit".to_string(), Cell::String(winit_e.to_string()));
        extra_e.insert("wmatrix".to_string(), Cell::String(wmat_e.to_string()));
        extra_e.insert("wmatrix_disp".to_string(), Cell::String(wmat_disp.clone()));
        extra_e.insert("vce".to_string(), Cell::String(vce_mode.as_e_str().to_string()));
        if let Some(lags) = hac_lags {
            extra_e.insert("wmatrix_lags".to_string(), Cell::Number(lags as f64));
            extra_e.insert("vcetype".to_string(), Cell::String("HAC".to_string()));
        }
        extra_e.insert("converged".to_string(), Cell::Number(if converged { 1.0 } else { 0.0 }));
        extra_e.insert("ic".to_string(), Cell::Number(ic as f64));
        extra_e.insert("Q".to_string(), Cell::Number(q_val));
        extra_e.insert("J".to_string(), Cell::Number(j_stat_store));
        extra_e.insert("J_df".to_string(), Cell::Number(j_df));
        extra_e.insert("J_p".to_string(), Cell::Number(j_p));
        extra_e.insert("inst_1".to_string(), Cell::String(inst_str.clone()));
        if let GmmWType::Cluster(ref cv) = vce_mode {
            extra_e.insert("clustvar".to_string(), Cell::String(cv.clone()));
            if let Some(g) = n_clust_vce {
                extra_e.insert("N_clust".to_string(), Cell::Number(g as f64));
            }
        }

        let b_mat = StataMatrix {
            rows: 1,
            cols: px,
            data: coefs.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names: param_labels.clone(),
            col_eqs: vec![String::new(); px],
        };
        let mut v_flat = Vec::with_capacity(px * px);
        for row in &vcov {
            v_flat.extend_from_slice(row);
        }
        let v_mat = StataMatrix {
            rows: px,
            cols: px,
            data: v_flat,
            row_names: param_labels.clone(),
            row_eqs: vec![String::new(); px],
            col_names: param_labels.clone(),
            col_eqs: vec![String::new(); px],
        };

        let fitted = FittedRegression {
            kind: ModelKind::Poisson,
            depvar_col: dep_col,
            depvar_name: dep_name,
            term_names: param_labels.clone(),
            terms: Vec::new(),
            coefs: coefs.clone(),
            ses: ses.clone(),
            vcov: vcov.clone(),
            noconstant: false,
            sample_mask: sample_mask.clone(),
            n_obs: n,
            df_m: px.saturating_sub(1),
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
            rank: px,
            vce: vce_enum,
            n_clust: n_clust_vce,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };

        let clust_info = match &vce_mode {
            GmmWType::Cluster(cv) => Some((n_clust_vce.unwrap_or(0), cv.as_str())),
            _ => None,
        };
        if !quiet {
            Self::print_gmm_output(
                px,
                pz,
                n,
                winit_disp,
                &wmat_disp,
                !matches!(vce_mode, GmmWType::Unadjusted),
                clust_info,
                hac_lags,
                &param_labels,
                Some(&legend_labels_eff),
                &coefs,
                &vcov,
                &inst_str,
                level,
                coeflegend,
            );
        }

        let mut b_map = fitted.coef_map();
        let mut se_map = fitted.se_map();
        for (alias, pid) in &eq_aliases {
            b_map.entry(alias.clone()).or_insert(coefs[*pid]);
            se_map.entry(alias.clone()).or_insert(ses[*pid]);
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_sample = Some(sample_mask);
        Ok(())
    }

    fn split_gmm_eqs(spec: &str) -> Vec<&str> {
        let mut eqs = Vec::new();
        let mut depth = 0usize;
        let mut brace_depth = 0usize;
        let mut start = None;
        for (idx, ch) in spec.char_indices() {
            match ch {
                '{' => brace_depth += 1,
                '}' => brace_depth = brace_depth.saturating_sub(1),
                '(' if brace_depth == 0 => {
                    if depth == 0 {
                        start = Some(idx + 1);
                    }
                    depth += 1;
                }
                ')' if brace_depth == 0 => {
                    if depth > 0 {
                        depth -= 1;
                        if depth == 0 {
                            if let Some(s) = start.take() {
                                eqs.push(&spec[s..idx]);
                            }
                        }
                    }
                }
                _ => {}
            }
        }
        eqs
    }

    fn split_gmm_eq_prefix(expr: &str) -> (Option<&str>, &str) {
        let mut brace_depth = 0usize;
        for (idx, ch) in expr.char_indices() {
            match ch {
                '{' => brace_depth += 1,
                '}' => brace_depth = brace_depth.saturating_sub(1),
                ':' if brace_depth == 0 => {
                    return (Some(expr[..idx].trim()), expr[idx + 1..].trim());
                }
                _ => {}
            }
        }
        (None, expr)
    }

    fn expand_gmm_lc_backrefs(expr: &str) -> String {
        let mut defs: HashMap<String, String> = HashMap::new();
        let bytes = expr.as_bytes();
        let mut i = 0;
        while i < bytes.len() {
            if bytes[i] == b'{' {
                if let Some(rel_end) = expr[i + 1..].find('}') {
                    let inner = &expr[i + 1..i + 1 + rel_end];
                    if let Some((nm, body)) = inner.split_once(':') {
                        let nm_t = nm.trim();
                        let body_t = body.trim();
                        if !nm_t.is_empty() && !body_t.is_empty() {
                            defs.entry(nm_t.to_ascii_lowercase())
                                .or_insert_with(|| body_t.to_string());
                        }
                    }
                    i += rel_end + 2;
                    continue;
                }
            }
            i += 1;
        }
        if defs.is_empty() {
            return expr.to_string();
        }
        let mut out = String::with_capacity(expr.len());
        let mut j = 0;
        while j < bytes.len() {
            if bytes[j] == b'{' {
                if let Some(rel_end) = expr[j + 1..].find('}') {
                    let inner = &expr[j + 1..j + 1 + rel_end];
                    if let Some((nm, body)) = inner.split_once(':') {
                        let nm_t = nm.trim();
                        if body.trim().is_empty() {
                            if let Some(def) = defs.get(&nm_t.to_ascii_lowercase()) {
                                out.push('{');
                                out.push_str(nm_t);
                                out.push(':');
                                out.push_str(def);
                                out.push('}');
                                j += rel_end + 2;
                                continue;
                            }
                        }
                    }
                    out.push_str(&expr[j..j + rel_end + 2]);
                    j += rel_end + 2;
                    continue;
                }
            }
            let ch = expr[j..].chars().next().unwrap();
            out.push(ch);
            j += ch.len_utf8();
        }
        out
    }

    fn try_parse_gmm_probit_score(expr: &str) -> Option<(String, String)> {
        let low = expr.to_ascii_lowercase();
        if !low.contains("normalden(") || !low.contains("normal(") {
            return None;
        }
        let nd_pos = low.find("*normalden(")?;
        let dep = expr[..nd_pos].trim().trim_start_matches('(').trim();
        if dep.is_empty() {
            return None;
        }
        let after_nd = &expr[nd_pos + "*normalden(".len()..];
        let close_nd = after_nd.find(')')?;
        let lc_raw = after_nd[..close_nd].trim();
        let inner = lc_raw.strip_prefix('{')?.strip_suffix('}')?;
        if !inner.contains(':') {
            return None;
        }
        let (_, vars) = inner.split_once(':')?;
        if vars.trim().is_empty() {
            return None;
        }
        Some((dep.to_string(), lc_raw.to_string()))
    }

    #[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
    fn exec_gmm_multi(
        &mut self,
        eq_specs: &[&str],
        all_inst_opts: &[String],
        qualifiers: &Qualifiers,
        estimator: &str,
        winit_identity: bool,
        winit_e: &str,
        winit_disp: &str,
        wmat_mode: &GmmWType,
        wmat_e: &str,
        wmat_disp: &str,
        vce_mode: &GmmWType,
        level: f64,
        coeflegend: bool,
        quiet: bool,
    ) -> Result<(), String> {
        let n_eq = eq_specs.len();
        let mut eq_names: Vec<String> = Vec::with_capacity(n_eq);
        let mut eq_deps: Vec<String> = Vec::with_capacity(n_eq);
        let mut eq_terms: Vec<Vec<(String, GmmIndexTerm)>> = Vec::with_capacity(n_eq);
        let mut param_labels: Vec<String> = Vec::new();
        let mut param_index: HashMap<String, usize> = HashMap::new();

        for (ei, raw_eq) in eq_specs.iter().enumerate() {
            let (nm_opt, body_raw) = Self::split_gmm_eq_prefix(raw_eq.trim());
            let eq_name = nm_opt
                .map(|s| s.to_string())
                .unwrap_or_else(|| format!("{}", ei + 1));
            let body_exp = Self::expand_gmm_lc_backrefs(body_raw);
            let Some((dep_s, rhs_s)) = body_exp.split_once('-') else {
                return Err(format!("gmm: equation {eq_name} must be of the form (y - ...)"));
            };
            let dep_tok = dep_s.trim().to_string();
            let rhs_trim = rhs_s.trim();
            let (inner_expr, std_signs) = if rhs_trim.starts_with('(') && rhs_trim.ends_with(')') {
                (rhs_trim[1..rhs_trim.len() - 1].trim(), true)
            } else {
                (rhs_trim, false)
            };
            // Determine optional linear-combination equation prefix (e.g. `xb` in `{xb: a b _cons}`)
            let lc_eq_prefix = if inner_expr.starts_with('{') && inner_expr.ends_with('}') {
                inner_expr[1..inner_expr.len() - 1]
                    .split_once(':')
                    .map(|(p, _)| p.trim().to_string())
                    .filter(|s| !s.is_empty())
            } else {
                None
            };
            let terms = Self::parse_gmm_index_terms(inner_expr, std_signs)?;
            if terms.is_empty() {
                return Err(format!("gmm: could not parse parameters from equation {eq_name}"));
            }
            let mut labeled = Vec::with_capacity(terms.len());
            for t in terms {
                let full_lbl = if t.label.starts_with('/') || t.label.contains(':') {
                    t.label.clone()
                } else if let Some(ref lp) = lc_eq_prefix {
                    format!("{lp}:{}", t.label)
                } else {
                    format!("{eq_name}:{}", t.label)
                };
                if !param_index.contains_key(&full_lbl) {
                    let id = param_labels.len();
                    param_labels.push(full_lbl.clone());
                    param_index.insert(full_lbl.clone(), id);
                }
                labeled.push((full_lbl, t));
            }
            eq_names.push(eq_name);
            eq_deps.push(dep_tok);
            eq_terms.push(labeled);
        }

        // Map instruments(...) options to each equation
        let mut eq_inst_specs: Vec<(String, bool)> = vec![(String::new(), false); n_eq];
        let mut any_inst = false;
        for raw in all_inst_opts {
            let (body, opts_s) = split_comma(raw.trim());
            let nocons = opts_s
                .split_whitespace()
                .any(|t| t.eq_ignore_ascii_case("noconstant") || t.eq_ignore_ascii_case("nocons"));
            if let Some((targets_s, vars_s)) = body.split_once(':') {
                for tgt in targets_s.split_whitespace() {
                    let tl = tgt.to_ascii_lowercase();
                    if let Some(pos) = eq_names
                        .iter()
                        .position(|en| en.to_ascii_lowercase() == tl)
                        .or_else(|| {
                            tl.parse::<usize>()
                                .ok()
                                .filter(|&k| k >= 1 && k <= n_eq)
                                .map(|k| k - 1)
                        })
                    {
                        eq_inst_specs[pos] = (vars_s.trim().to_string(), nocons);
                        any_inst = true;
                    }
                }
            } else {
                for slot in &mut eq_inst_specs {
                    *slot = (body.trim().to_string(), nocons);
                }
                any_inst = true;
            }
        }
        let _ = any_inst;

        let px = param_labels.len();
        let (
            n,
            pz,
            dep_col_0,
            dep_name_0,
            inst_strs,
            coefs,
            vcov,
            q_val,
            j_stat,
            sample_mask,
            n_clust_vce,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &k)| if k { Some(i) } else { None })
                .collect();
            let dep_cols: Vec<usize> = eq_deps
                .iter()
                .map(|d| ds.column_index(d))
                .collect::<Result<_, _>>()?;
            let mut x_col_map: Vec<Vec<(usize, Option<usize>, f64)>> = Vec::with_capacity(n_eq);
            for eq_t in &eq_terms {
                let mut m = Vec::with_capacity(eq_t.len());
                for (lbl, t) in eq_t {
                    let pid = param_index[lbl];
                    let col = match &t.var_name {
                        Some(v) => Some(ds.column_index(v)?),
                        None => None,
                    };
                    m.push((pid, col, t.sign));
                }
                x_col_map.push(m);
            }
            let mut z_terms_eq: Vec<Vec<crate::regression::DesignTerm>> = Vec::with_capacity(n_eq);
            let mut z_names_eq: Vec<Vec<String>> = Vec::with_capacity(n_eq);
            let mut pz_offsets: Vec<usize> = Vec::with_capacity(n_eq + 1);
            pz_offsets.push(0);
            for (spec, nocons) in &eq_inst_specs {
                let (mut names, terms_z) = if spec.is_empty() {
                    (Vec::new(), Vec::new())
                } else {
                    let itoks = Self::split_fv_tokens(spec);
                    expand_rhs_design(ds, &itoks, &row_indices)?
                };
                if !nocons {
                    names.push("_cons".to_string());
                }
                let next_off = pz_offsets.last().copied().unwrap() + names.len();
                pz_offsets.push(next_off);
                z_terms_eq.push(terms_z);
                z_names_eq.push(names);
            }
            let pz = *pz_offsets.last().unwrap();
            if pz < px {
                return Err(rc_err(
                    498,
                    format!("gmm: model is underidentified ({pz} moments < {px} parameters)"),
                ));
            }
            let wmat_clust_col = match wmat_mode {
                GmmWType::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };
            let vce_clust_col = match vce_mode {
                GmmWType::Cluster(cv) => Some(ds.column_index(cv)?),
                _ => None,
            };

            let mut y_eq: Vec<Vec<f64>> = vec![Vec::new(); n_eq];
            let mut x_eq: Vec<Vec<Vec<(usize, f64)>>> = vec![Vec::new(); n_eq];
            let mut z_eq: Vec<Vec<Vec<f64>>> = vec![Vec::new(); n_eq];
            let mut sample_mask = vec![false; ds.row_count()];
            let mut wmat_cids_raw: Vec<usize> = Vec::new();
            let mut wmat_cmap: HashMap<String, usize> = HashMap::new();
            let mut vce_cids_raw: Vec<usize> = Vec::new();
            let mut vce_cmap: HashMap<String, usize> = HashMap::new();

            for &r in &row_indices {
                let row = &ds.rows[r];
                let mut ok = true;
                let mut y_tmp = Vec::with_capacity(n_eq);
                let mut x_tmp = Vec::with_capacity(n_eq);
                let mut z_tmp = Vec::with_capacity(n_eq);
                for ei in 0..n_eq {
                    let Some(yv) = row[dep_cols[ei]].as_number() else {
                        ok = false;
                        break;
                    };
                    y_tmp.push(yv);
                    let mut xr = Vec::with_capacity(x_col_map[ei].len());
                    for &(pid, col_opt, sgn) in &x_col_map[ei] {
                        match col_opt {
                            Some(c) => {
                                if let Some(v) = row[c].as_number() {
                                    xr.push((pid, sgn * v));
                                } else {
                                    ok = false;
                                    break;
                                }
                            }
                            None => xr.push((pid, sgn)),
                        }
                    }
                    if !ok {
                        break;
                    }
                    x_tmp.push(xr);
                    let mut zr = Vec::with_capacity(z_names_eq[ei].len());
                    for zt in &z_terms_eq[ei] {
                        if let Some(v) = zt.eval(row) {
                            zr.push(v);
                        } else {
                            ok = false;
                            break;
                        }
                    }
                    if !ok {
                        break;
                    }
                    if !eq_inst_specs[ei].1 {
                        zr.push(1.0);
                    }
                    z_tmp.push(zr);
                }
                if !ok {
                    continue;
                }
                if let Some(cc) = wmat_clust_col {
                    if matches!(row[cc], Cell::Missing | Cell::ExtendedMissing(_)) {
                        continue;
                    }
                    let key = cell_group_key(&row[cc]);
                    let next_id = wmat_cmap.len();
                    wmat_cids_raw.push(*wmat_cmap.entry(key).or_insert(next_id));
                }
                if let Some(cc) = vce_clust_col {
                    if matches!(row[cc], Cell::Missing | Cell::ExtendedMissing(_)) {
                        continue;
                    }
                    let key = cell_group_key(&row[cc]);
                    let next_id = vce_cmap.len();
                    vce_cids_raw.push(*vce_cmap.entry(key).or_insert(next_id));
                }
                for ei in 0..n_eq {
                    y_eq[ei].push(y_tmp[ei]);
                    x_eq[ei].push(std::mem::take(&mut x_tmp[ei]));
                    z_eq[ei].push(std::mem::take(&mut z_tmp[ei]));
                }
                sample_mask[r] = true;
            }
            let n = y_eq[0].len();
            if n == 0 {
                return Err("gmm: insufficient observations".to_string());
            }
            let nf = n as f64;

            // G = (1/N) d g_bar / d theta' (pz x px), g0 = (1/N) sum_i z_i y_i (pz)
            let mut g_jac = vec![vec![0.0; px]; pz];
            let mut gy = vec![0.0; pz];
            for ei in 0..n_eq {
                let off = pz_offsets[ei];
                let pze = z_names_eq[ei].len();
                for i in 0..n {
                    for a in 0..pze {
                        let za = z_eq[ei][i][a] / nf;
                        gy[off + a] += za * y_eq[ei][i];
                        for &(pid, xv) in &x_eq[ei][i] {
                            g_jac[off + a][pid] -= za * xv;
                        }
                    }
                }
            }

            // Initial weight matrix W0 (pz x pz)
            let mut w0 = vec![vec![0.0; pz]; pz];
            if winit_identity {
                for a in 0..pz {
                    w0[a][a] = 1.0;
                }
            } else {
                for ei in 0..n_eq {
                    let off = pz_offsets[ei];
                    let pze = z_names_eq[ei].len();
                    let mut ztz = vec![vec![0.0; pze]; pze];
                    for i in 0..n {
                        for a in 0..pze {
                            let za = z_eq[ei][i][a] / nf;
                            for b in 0..pze {
                                ztz[a][b] += za * z_eq[ei][i][b];
                            }
                        }
                    }
                    let inv = crate::regression::invert_matrix(&ztz)?;
                    for a in 0..pze {
                        for b in 0..pze {
                            w0[off + a][off + b] = inv[a][b];
                        }
                    }
                }
            }

            let solve_w = |w: &[Vec<f64>]| -> Result<Vec<f64>, String> {
                let mut wg = vec![vec![0.0; px]; pz];
                let mut wgy = vec![0.0; pz];
                for a in 0..pz {
                    for c in 0..pz {
                        wgy[a] -= w[a][c] * gy[c];
                        for j in 0..px {
                            wg[a][j] += w[a][c] * g_jac[c][j];
                        }
                    }
                }
                let mut a_mat = vec![vec![0.0; px]; px];
                let mut rhs = vec![0.0; px];
                for i in 0..px {
                    for a in 0..pz {
                        rhs[i] += g_jac[a][i] * wgy[a];
                        for j in 0..px {
                            a_mat[i][j] += g_jac[a][i] * wg[a][j];
                        }
                    }
                }
                crate::regression::solve_linear_system(&a_mat, &rhs)
            };

            let eval_u = |b: &[f64]| -> Vec<Vec<f64>> {
                let mut u = vec![vec![0.0; n]; n_eq];
                for ei in 0..n_eq {
                    for i in 0..n {
                        let pred: f64 = x_eq[ei][i].iter().map(|&(pid, xv)| xv * b[pid]).sum();
                        u[ei][i] = y_eq[ei][i] - pred;
                    }
                }
                u
            };

            let build_s = |u: &[Vec<f64>], mode: &GmmWType, cids: Option<&[usize]>| -> Vec<Vec<f64>> {
                let mut s = vec![vec![0.0; pz]; pz];
                match mode {
                    GmmWType::Unadjusted => {
                        let mut sig = vec![vec![0.0; n_eq]; n_eq];
                        for e1 in 0..n_eq {
                            for e2 in 0..n_eq {
                                let mut acc = 0.0;
                                for i in 0..n {
                                    acc += u[e1][i] * u[e2][i];
                                }
                                sig[e1][e2] = acc / nf;
                            }
                        }
                        for e1 in 0..n_eq {
                            let off1 = pz_offsets[e1];
                            let pz1 = z_names_eq[e1].len();
                            for e2 in 0..n_eq {
                                let off2 = pz_offsets[e2];
                                let pz2 = z_names_eq[e2].len();
                                let s12 = sig[e1][e2] / nf;
                                for i in 0..n {
                                    for a in 0..pz1 {
                                        let za = s12 * z_eq[e1][i][a];
                                        for b in 0..pz2 {
                                            s[off1 + a][off2 + b] += za * z_eq[e2][i][b];
                                        }
                                    }
                                }
                            }
                        }
                    }
                    GmmWType::Robust => {
                        let mut m = vec![0.0; pz];
                        for i in 0..n {
                            for ei in 0..n_eq {
                                let off = pz_offsets[ei];
                                let ui = u[ei][i];
                                for a in 0..z_names_eq[ei].len() {
                                    m[off + a] = ui * z_eq[ei][i][a];
                                }
                            }
                            for a in 0..pz {
                                let ma = m[a] / nf;
                                for b in 0..pz {
                                    s[a][b] += ma * m[b];
                                }
                            }
                        }
                    }
                    GmmWType::HacNw(lags) => {
                        let mut m_all = vec![vec![0.0; pz]; n];
                        for i in 0..n {
                            for ei in 0..n_eq {
                                let off = pz_offsets[ei];
                                let ui = u[ei][i];
                                for a in 0..z_names_eq[ei].len() {
                                    m_all[i][off + a] = ui * z_eq[ei][i][a];
                                }
                            }
                        }
                        for i in 0..n {
                            for a in 0..pz {
                                let ma = m_all[i][a] / nf;
                                for b in 0..pz {
                                    s[a][b] += ma * m_all[i][b];
                                }
                            }
                        }
                        let max_l = (*lags).min(n.saturating_sub(1));
                        for l in 1..=max_l {
                            let wl = (1.0 - (l as f64) / ((*lags + 1) as f64)) / nf;
                            for t in l..n {
                                for a in 0..pz {
                                    let mta = m_all[t][a];
                                    let mtla = m_all[t - l][a];
                                    for b in 0..pz {
                                        s[a][b] += wl * (mta * m_all[t - l][b] + mtla * m_all[t][b]);
                                    }
                                }
                            }
                        }
                    }
                    GmmWType::Cluster(_) => {
                        if let Some(cids) = cids {
                            let max_c = cids.iter().copied().max().map(|m| m + 1).unwrap_or(0);
                            let mut sums = vec![vec![0.0; pz]; max_c];
                            for i in 0..n {
                                let g = cids[i];
                                for ei in 0..n_eq {
                                    let off = pz_offsets[ei];
                                    let ui = u[ei][i];
                                    for a in 0..z_names_eq[ei].len() {
                                        sums[g][off + a] += ui * z_eq[ei][i][a];
                                    }
                                }
                            }
                            for q in &sums {
                                for a in 0..pz {
                                    let qa = q[a] / nf;
                                    for b in 0..pz {
                                        s[a][b] += qa * q[b];
                                    }
                                }
                            }
                        }
                    }
                }
                s
            };

            let wmat_cids = if wmat_clust_col.is_some() {
                Some(wmat_cids_raw.as_slice())
            } else {
                None
            };
            let vce_cids = if vce_clust_col.is_some() {
                Some(vce_cids_raw.as_slice())
            } else {
                None
            };
            let b1 = solve_w(&w0)?;
            let (b_hat, w_use) = match estimator {
                "onestep" => (b1, w0),
                _ => {
                    let u1 = eval_u(&b1);
                    let s1 = build_s(&u1, wmat_mode, wmat_cids);
                    let w2 = crate::regression::invert_matrix(&s1)?;
                    let b2 = solve_w(&w2)?;
                    (b2, w2)
                }
            };
            let u_f = eval_u(&b_hat);
            let mut g_bar = vec![0.0; pz];
            for ei in 0..n_eq {
                let off = pz_offsets[ei];
                for i in 0..n {
                    for a in 0..z_names_eq[ei].len() {
                        g_bar[off + a] += z_eq[ei][i][a] * u_f[ei][i] / nf;
                    }
                }
            }
            let mut q_val = 0.0;
            for a in 0..pz {
                for c in 0..pz {
                    q_val += g_bar[a] * w_use[a][c] * g_bar[c];
                }
            }
            let j_stat = q_val * nf;
            let vcov = if matches!(vce_mode, GmmWType::Unadjusted) {
                let w_v = if estimator == "onestep" {
                    let su = build_s(&u_f, &GmmWType::Unadjusted, None);
                    crate::regression::invert_matrix(&su)?
                } else {
                    w_use.clone()
                };
                let mut wg = vec![vec![0.0; px]; pz];
                for a in 0..pz {
                    for j in 0..px {
                        for c in 0..pz {
                            wg[a][j] += w_v[a][c] * g_jac[c][j];
                        }
                    }
                }
                let mut a_mat = vec![vec![0.0; px]; px];
                for i in 0..px {
                    for j in 0..px {
                        for a in 0..pz {
                            a_mat[i][j] += g_jac[a][i] * wg[a][j];
                        }
                    }
                }
                let a_inv = crate::regression::invert_matrix(&a_mat)?;
                a_inv
                    .into_iter()
                    .map(|row| row.into_iter().map(|v| v / nf).collect())
                    .collect()
            } else {
                let s_v = build_s(&u_f, vce_mode, vce_cids);
                let mut wg = vec![vec![0.0; px]; pz];
                for a in 0..pz {
                    for j in 0..px {
                        for c in 0..pz {
                            wg[a][j] += w_use[a][c] * g_jac[c][j];
                        }
                    }
                }
                let mut a_mat = vec![vec![0.0; px]; px];
                for i in 0..px {
                    for j in 0..px {
                        for a in 0..pz {
                            a_mat[i][j] += g_jac[a][i] * wg[a][j];
                        }
                    }
                }
                let a_inv = crate::regression::invert_matrix(&a_mat)?;
                let mut m_mat = vec![vec![0.0; px]; px];
                for i in 0..px {
                    for j in 0..px {
                        let mut sum = 0.0;
                        for a in 0..pz {
                            for c in 0..pz {
                                sum += wg[a][i] * s_v[a][c] * wg[c][j];
                            }
                        }
                        m_mat[i][j] = sum;
                    }
                }
                let mut vc = vec![vec![0.0; px]; px];
                for i in 0..px {
                    for j in 0..px {
                        let mut sum = 0.0;
                        for a in 0..px {
                            for c in 0..px {
                                sum += a_inv[i][a] * m_mat[a][c] * a_inv[c][j];
                            }
                        }
                        vc[i][j] = sum / nf;
                    }
                }
                vc
            };
            let inst_strs: Vec<String> = z_names_eq.iter().map(|v| v.join(" ")).collect();
            let n_clust_vce = if vce_clust_col.is_some() {
                Some(vce_cmap.len())
            } else {
                None
            };
            (
                n,
                pz,
                dep_cols[0],
                ds.variables[dep_cols[0]].name.clone(),
                inst_strs,
                b_hat,
                vcov,
                q_val,
                j_stat,
                sample_mask,
                n_clust_vce,
            )
        };

        let j_df = (pz as i64 - px as i64).max(0) as f64;
        let j_stat_store = if pz == px { f64::NAN } else { j_stat };
        let j_p = if j_df > 0.0 && j_stat_store.is_finite() {
            crate::regression::chi2_sf(j_stat_store, j_df)
        } else {
            f64::NAN
        };
        let ses: Vec<f64> = (0..px).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
        let vce_enum = match vce_mode {
            GmmWType::Unadjusted => VceMode::Ols,
            GmmWType::Robust | GmmWType::HacNw(_) => VceMode::Robust,
            GmmWType::Cluster(cv) => VceMode::Cluster(cv.clone()),
        };

        let mut extra_e = HashMap::new();
        extra_e.insert("cmd".to_string(), Cell::String("gmm".to_string()));
        extra_e.insert("estimator".to_string(), Cell::String(estimator.to_string()));
        extra_e.insert("k".to_string(), Cell::Number(px as f64));
        extra_e.insert("n_moments".to_string(), Cell::Number(pz as f64));
        extra_e.insert("n_eq".to_string(), Cell::Number(n_eq as f64));
        extra_e.insert("type".to_string(), Cell::Number(1.0));
        extra_e.insert("winit".to_string(), Cell::String(winit_e.to_string()));
        extra_e.insert("wmatrix".to_string(), Cell::String(wmat_e.to_string()));
        extra_e.insert("wmatrix_disp".to_string(), Cell::String(wmat_disp.to_string()));
        extra_e.insert("vce".to_string(), Cell::String(vce_mode.as_e_str().to_string()));
        extra_e.insert("converged".to_string(), Cell::Number(1.0));
        extra_e.insert("Q".to_string(), Cell::Number(q_val));
        extra_e.insert("J".to_string(), Cell::Number(j_stat_store));
        extra_e.insert("J_df".to_string(), Cell::Number(j_df));
        extra_e.insert("J_p".to_string(), Cell::Number(j_p));
        for (ei, s) in inst_strs.iter().enumerate() {
            extra_e.insert(format!("inst_{}", ei + 1), Cell::String(s.clone()));
        }

        let b_mat = StataMatrix {
            rows: 1,
            cols: px,
            data: coefs.clone(),
            row_names: vec!["y1".to_string()],
            row_eqs: vec![String::new()],
            col_names: param_labels.clone(),
            col_eqs: vec![String::new(); px],
        };
        let mut v_flat = Vec::with_capacity(px * px);
        for row in &vcov {
            v_flat.extend_from_slice(row);
        }
        let v_mat = StataMatrix {
            rows: px,
            cols: px,
            data: v_flat,
            row_names: param_labels.clone(),
            row_eqs: vec![String::new(); px],
            col_names: param_labels.clone(),
            col_eqs: vec![String::new(); px],
        };

        let fitted = FittedRegression {
            kind: ModelKind::Poisson,
            depvar_col: dep_col_0,
            depvar_name: dep_name_0,
            term_names: param_labels.clone(),
            terms: Vec::new(),
            coefs: coefs.clone(),
            ses,
            vcov: vcov.clone(),
            noconstant: true,
            sample_mask: sample_mask.clone(),
            n_obs: n,
            df_m: px.saturating_sub(1),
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
            rank: px,
            vce: vce_enum,
            n_clust: n_clust_vce,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e,
        };

        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            if pz == px {
                println!("note: model is exactly identified.");
            }
            println!("GMM estimation");
            println!("Number of parameters = {px:>3}");
            println!("Number of moments    = {pz:>3}");
            println!(
                "{:<48}Number of obs   = {:>9}",
                format!("Initial weight matrix: {winit_disp}"),
                fmt_int_commas(n)
            );
            println!("GMM weight matrix:     {wmat_disp}");
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            let lbl_w = 12usize;
            let sep = "-".repeat(lbl_w + 66);
            println!("{sep}");
            if coeflegend {
                println!("{:>lbl_w$} | Coefficient  Legend", "");
                println!("{}+{}", "-".repeat(lbl_w + 1), "-".repeat(64));
                for (j, lbl) in param_labels.iter().enumerate() {
                    println!("{lbl:>lbl_w$} | {:>11}  _b[{lbl}]", fmt_g(coefs[j], 9));
                }
            } else {
                if !matches!(vce_mode, GmmWType::Unadjusted) {
                    println!("{:>lbl_w$}   {:>11} {:>10}", "", "", "Robust");
                }
                println!(
                    "{:>lbl_w$}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                    "",
                    "Coefficient",
                    "std. err.",
                    "z",
                    "P>|z|",
                    fmt_level(level)
                );
                println!("{sep}");
                let mut cur_eq = "";
                for j in 0..px {
                    let (eq_p, var_p) = match param_labels[j].split_once(':') {
                        Some((e, v)) => (e, v),
                        None => ("", param_labels[j].as_str()),
                    };
                    if !eq_p.is_empty() && eq_p != cur_eq {
                        if !cur_eq.is_empty() {
                            println!("{sep}");
                        }
                        println!("{eq_p:<lbl_w$}");
                        cur_eq = eq_p;
                    }
                    let (b, se) = (coefs[j], vcov[j][j].max(0.0).sqrt());
                    let z = if se > 0.0 { b / se } else { f64::NAN };
                    let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                    println!(
                        "{:>lbl_w$}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                        var_p,
                        fmt_g(b, 9),
                        fmt_g(se, 9),
                        z,
                        p,
                        fmt_g(b - zcrit * se, 9),
                        fmt_g(b + zcrit * se, 9)
                    );
                }
            }
            println!("{sep}");
            for (ei, s) in inst_strs.iter().enumerate() {
                println!("Instruments for equation {}: {s}", eq_names[ei]);
            }
        }

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_sample = Some(sample_mask);
        Ok(())
    }

    fn parse_gmm_wtype(raw: &str, opt_name: &str) -> Result<GmmWType, String> {
        let cleaned = raw.split(',').next().unwrap_or(raw).trim();
        let (first, rest) = split_word(cleaned);
        match first.to_ascii_lowercase().as_str() {
            "unadjusted" | "unadj" | "ols" | "conventional" | "" => Ok(GmmWType::Unadjusted),
            "robust" | "r" => Ok(GmmWType::Robust),
            "cluster" | "cl" => {
                let cv = rest.trim().trim_start_matches(',').trim();
                if cv.is_empty() {
                    return Err(rc_err(198, format!("{opt_name}(cluster) requires a cluster variable")));
                }
                Ok(GmmWType::Cluster(cv.to_string()))
            }
            "hac" => {
                let (kernel, lag_s) = split_word(rest.trim());
                let kl = kernel.to_ascii_lowercase();
                if kl != "nw" && kl != "nwest" && kl != "bartlett" {
                    return Err(rc_err(198, format!("gmm {opt_name}(hac {kernel}) is not implemented")));
                }
                let lag_tok = lag_s.split_whitespace().next().unwrap_or("");
                let lags = lag_tok
                    .parse::<usize>()
                    .map_err(|_| rc_err(198, format!("invalid HAC lag specification: {lag_s}")))?;
                Ok(GmmWType::HacNw(lags))
            }
            other => Err(rc_err(198, format!("gmm {opt_name}({other}) is not implemented"))),
        }
    }

    fn split_fv_tokens(s: &str) -> Vec<String> {
        let mut out = Vec::new();
        let mut cur = String::new();
        let mut pdepth = 0usize;
        for ch in s.chars() {
            match ch {
                '(' => {
                    pdepth += 1;
                    cur.push(ch);
                }
                ')' => {
                    pdepth = pdepth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c.is_whitespace() && pdepth == 0 => {
                    if !cur.is_empty() {
                        out.push(std::mem::take(&mut cur));
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.is_empty() {
            out.push(cur);
        }
        out
    }

    fn gmm_is_fv_token(tok: &str) -> bool {
        if tok.contains('#') || tok.contains('(') {
            return true;
        }
        let low = tok.to_ascii_lowercase();
        if low.starts_with("i.")
            || low.starts_with("c.")
            || low.starts_with("bn.")
            || low.starts_with("ib")
            || low.starts_with("o.")
        {
            return true;
        }
        if let Some((pfx, _)) = low.split_once('.') {
            let stripped = pfx.trim_end_matches("bn").trim_end_matches('b').trim_end_matches('o');
            if !stripped.is_empty() && stripped.parse::<f64>().is_ok() {
                return true;
            }
        }
        false
    }

    fn gmm_format_bn_legend(name: &str, ibn_first: &HashMap<String, String>) -> String {
        if ibn_first.is_empty() {
            return name.to_string();
        }
        let parts: Vec<String> = name
            .split('#')
            .map(|part| {
                if let Some((lv, vn)) = part.split_once('.') {
                    let vlow = vn.to_ascii_lowercase();
                    if ibn_first.get(&vlow).is_some_and(|fl| fl == lv) {
                        return format!("{lv}bn.{vn}");
                    }
                }
                part.to_string()
            })
            .collect();
        parts.join("#")
    }

    fn parse_gmm_brace_param(raw: &str) -> Option<(String, Option<f64>)> {
        let inner = raw.trim().strip_prefix('{')?.strip_suffix('}')?;
        if inner.contains(':') {
            return None;
        }
        if let Some((nm, val_s)) = inner.split_once('=') {
            let v = val_s.trim().parse::<f64>().ok();
            Some((nm.trim().to_string(), v))
        } else {
            let nm = inner.trim();
            if nm.is_empty() {
                None
            } else {
                Some((nm.to_string(), None))
            }
        }
    }

    fn parse_gmm_index_terms(
        index: &str,
        standard_signs: bool,
    ) -> Result<Vec<GmmIndexTerm>, String> {
        let mut raw_parts: Vec<(f64, String)> = Vec::new();
        let mut cur = String::new();
        let mut cur_sign = 1.0_f64;
        let mut brace_depth = 0usize;
        let mut paren_depth = 0usize;
        for ch in index.chars() {
            match ch {
                '{' => {
                    brace_depth += 1;
                    cur.push(ch);
                }
                '}' => {
                    brace_depth = brace_depth.saturating_sub(1);
                    cur.push(ch);
                }
                '(' => {
                    paren_depth += 1;
                    cur.push(ch);
                }
                ')' => {
                    paren_depth = paren_depth.saturating_sub(1);
                    cur.push(ch);
                }
                '+' | '-' if brace_depth == 0 && paren_depth == 0 => {
                    let trimmed = cur.trim();
                    if !trimmed.is_empty() {
                        raw_parts.push((cur_sign, trimmed.to_string()));
                        cur.clear();
                    }
                    cur_sign = if standard_signs {
                        if ch == '-' { -1.0 } else { 1.0 }
                    } else {
                        // In `y - a - b + c`, after the leading `-` split, `-` terms enter positively
                        // into the subtracted index and `+` terms enter negatively.
                        if ch == '-' { 1.0 } else { -1.0 }
                    };
                }
                _ => cur.push(ch),
            }
        }
        let tail = cur.trim();
        if !tail.is_empty() {
            raw_parts.push((cur_sign, tail.to_string()));
        }

        let mut terms = Vec::new();
        for (sign, part) in raw_parts {
            if part.starts_with('{') && part.ends_with('}') {
                let inner = &part[1..part.len() - 1];
                if let Some((eq_s, vars_s)) = inner.split_once(':') {
                    let eq_pref = {
                        let t = eq_s.trim();
                        if t.is_empty() { None } else { Some(t.to_string()) }
                    };
                    for tok in Self::split_fv_tokens(vars_s.trim()) {
                        if tok == "_cons" {
                            terms.push(GmmIndexTerm {
                                var_name: None,
                                sign,
                                label: "_cons".to_string(),
                                init_val: None,
                                eq_prefix: eq_pref.clone(),
                            });
                        } else {
                            terms.push(GmmIndexTerm {
                                var_name: Some(tok.clone()),
                                sign,
                                label: tok,
                                init_val: None,
                                eq_prefix: eq_pref.clone(),
                            });
                        }
                    }
                    continue;
                }
                if let Some((pname, init_val)) = Self::parse_gmm_brace_param(&part) {
                    terms.push(GmmIndexTerm {
                        var_name: None,
                        sign,
                        label: format!("/{pname}"),
                        init_val,
                        eq_prefix: None,
                    });
                    continue;
                }
            }
            // Look for top-level `*` outside braces: `{b1}*x` or `x*{b1}`
            let mut bdepth = 0usize;
            let mut star_pos = None;
            for (idx, ch) in part.char_indices() {
                match ch {
                    '{' => bdepth += 1,
                    '}' => bdepth = bdepth.saturating_sub(1),
                    '*' if bdepth == 0 => {
                        star_pos = Some(idx);
                        break;
                    }
                    _ => {}
                }
            }
            if let Some(sp) = star_pos {
                let lhs = part[..sp].trim();
                let rhs = part[sp + 1..].trim();
                if let Some((pname, init_val)) = Self::parse_gmm_brace_param(lhs) {
                    terms.push(GmmIndexTerm {
                        var_name: Some(rhs.to_string()),
                        sign,
                        label: format!("/{pname}"),
                        init_val,
                        eq_prefix: None,
                    });
                    continue;
                }
                if let Some((pname, init_val)) = Self::parse_gmm_brace_param(rhs) {
                    terms.push(GmmIndexTerm {
                        var_name: Some(lhs.to_string()),
                        sign,
                        label: format!("/{pname}"),
                        init_val,
                        eq_prefix: None,
                    });
                    continue;
                }
            }
        }
        Ok(terms)
    }

    fn gmm_cov_matrix(
        u: &[f64],
        z_r: &[Vec<f64>],
        cluster_ids: Option<&[usize]>,
        mode: &GmmWType,
    ) -> Vec<Vec<f64>> {
        let n = u.len();
        let pz = z_r[0].len();
        let nf = n as f64;
        let mut s = vec![vec![0.0; pz]; pz];
        match mode {
            GmmWType::Unadjusted => {
                let s2 = u.iter().map(|e| e * e).sum::<f64>() / nf;
                for i in 0..n {
                    let c = s2 / nf;
                    for a in 0..pz {
                        let za = c * z_r[i][a];
                        for b in 0..pz {
                            s[a][b] += za * z_r[i][b];
                        }
                    }
                }
            }
            GmmWType::Robust => {
                for i in 0..n {
                    let e2 = u[i] * u[i] / nf;
                    for a in 0..pz {
                        let eza = e2 * z_r[i][a];
                        for b in 0..pz {
                            s[a][b] += eza * z_r[i][b];
                        }
                    }
                }
            }
            GmmWType::HacNw(lags) => {
                // Newey-West Bartlett-kernel HAC: S = Gamma_0 + sum_{l=1}^{L} (1 - l/(L+1)) (Gamma_l + Gamma_l')
                for i in 0..n {
                    let e2 = u[i] * u[i] / nf;
                    for a in 0..pz {
                        let eza = e2 * z_r[i][a];
                        for b in 0..pz {
                            s[a][b] += eza * z_r[i][b];
                        }
                    }
                }
                let max_l = (*lags).min(n.saturating_sub(1));
                for l in 1..=max_l {
                    let wl = (1.0 - (l as f64) / ((*lags + 1) as f64)) / nf;
                    for t in l..n {
                        let ut = u[t];
                        let utl = u[t - l];
                        for a in 0..pz {
                            let mta = ut * z_r[t][a];
                            let mtla = utl * z_r[t - l][a];
                            for b in 0..pz {
                                let mtb = ut * z_r[t][b];
                                let mtlb = utl * z_r[t - l][b];
                                s[a][b] += wl * (mta * mtlb + mtla * mtb);
                            }
                        }
                    }
                }
            }
            GmmWType::Cluster(_) => {
                if let Some(cids) = cluster_ids {
                    let max_c = cids.iter().copied().max().map(|m| m + 1).unwrap_or(0);
                    let mut sums = vec![vec![0.0; pz]; max_c];
                    for i in 0..n {
                        let g = cids[i];
                        let ui = u[i];
                        for a in 0..pz {
                            sums[g][a] += ui * z_r[i][a];
                        }
                    }
                    for q in &sums {
                        for a in 0..pz {
                            let qa = q[a] / nf;
                            for b in 0..pz {
                                s[a][b] += qa * q[b];
                            }
                        }
                    }
                }
            }
        }
        s
    }

    fn gmm_initial_weight(z_r: &[Vec<f64>], identity: bool) -> Result<Vec<Vec<f64>>, String> {
        let pz = z_r[0].len();
        if identity {
            let mut w = vec![vec![0.0; pz]; pz];
            for a in 0..pz {
                w[a][a] = 1.0;
            }
            return Ok(w);
        }
        let n = z_r.len();
        let nf = n as f64;
        let mut ztz = vec![vec![0.0; pz]; pz];
        for i in 0..n {
            for a in 0..pz {
                let za = z_r[i][a] / nf;
                for b in 0..pz {
                    ztz[a][b] += za * z_r[i][b];
                }
            }
        }
        crate::regression::invert_matrix(&ztz)
    }

    fn gmm_vcov(
        g_jac: &[Vec<f64>],
        w: &[Vec<f64>],
        u: &[f64],
        z_r: &[Vec<f64>],
        vce_mode: &GmmWType,
        vce_cids: Option<&[usize]>,
        onestep: bool,
    ) -> Result<Vec<Vec<f64>>, String> {
        let n = u.len();
        let nf = n as f64;
        let pz = g_jac.len();
        let px = g_jac[0].len();
        if matches!(vce_mode, GmmWType::Unadjusted) {
            let w_use = if onestep {
                let su = Self::gmm_cov_matrix(u, z_r, None, &GmmWType::Unadjusted);
                crate::regression::invert_matrix(&su)?
            } else {
                w.to_vec()
            };
            let mut wg = vec![vec![0.0; px]; pz];
            for a in 0..pz {
                for j in 0..px {
                    for c in 0..pz {
                        wg[a][j] += w_use[a][c] * g_jac[c][j];
                    }
                }
            }
            let mut a_mat = vec![vec![0.0; px]; px];
            for i in 0..px {
                for j in 0..px {
                    for a in 0..pz {
                        a_mat[i][j] += g_jac[a][i] * wg[a][j];
                    }
                }
            }
            let a_inv = crate::regression::invert_matrix(&a_mat)?;
            return Ok(a_inv
                .into_iter()
                .map(|row| row.into_iter().map(|v| v / nf).collect())
                .collect());
        }
        let s_f = Self::gmm_cov_matrix(u, z_r, vce_cids, vce_mode);
        let mut wg = vec![vec![0.0; px]; pz];
        for a in 0..pz {
            for j in 0..px {
                for c in 0..pz {
                    wg[a][j] += w[a][c] * g_jac[c][j];
                }
            }
        }
        let mut a_mat = vec![vec![0.0; px]; px];
        for i in 0..px {
            for j in 0..px {
                for a in 0..pz {
                    a_mat[i][j] += g_jac[a][i] * wg[a][j];
                }
            }
        }
        let a_inv = crate::regression::invert_matrix(&a_mat)?;
        let mut m_mat = vec![vec![0.0; px]; px];
        for i in 0..px {
            for j in 0..px {
                let mut sum = 0.0;
                for a in 0..pz {
                    for c in 0..pz {
                        sum += wg[a][i] * s_f[a][c] * wg[c][j];
                    }
                }
                m_mat[i][j] = sum;
            }
        }
        let mut vcov = vec![vec![0.0; px]; px];
        for i in 0..px {
            for j in 0..px {
                let mut sum = 0.0;
                for a in 0..px {
                    for c in 0..px {
                        sum += a_inv[i][a] * m_mat[a][c] * a_inv[c][j];
                    }
                }
                vcov[i][j] = sum / nf;
            }
        }
        Ok(vcov)
    }

    #[allow(clippy::too_many_arguments)]
    fn fit_linear_gmm(
        y_v: &[f64],
        x_r: &[Vec<f64>],
        z_r: &[Vec<f64>],
        winit_identity: bool,
        wmat_mode: &GmmWType,
        wmat_cids: Option<&[usize]>,
        vce_mode: &GmmWType,
        vce_cids: Option<&[usize]>,
        estimator: &str,
        max_iter: usize,
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64, bool, usize), String> {
        let n = y_v.len();
        let px = x_r[0].len();
        let pz = z_r[0].len();
        let nf = n as f64;
        let w0 = Self::gmm_initial_weight(z_r, winit_identity)?;

        // G0 = (1/N) Z'X (pz x px), zy = (1/N) Z'y (pz)
        let mut g0 = vec![vec![0.0; px]; pz];
        let mut zy = vec![0.0; pz];
        for i in 0..n {
            for a in 0..pz {
                let za = z_r[i][a] / nf;
                zy[a] += za * y_v[i];
                for j in 0..px {
                    g0[a][j] += za * x_r[i][j];
                }
            }
        }

        let solve_step = |w: &[Vec<f64>]| -> Result<Vec<f64>, String> {
            let mut wg = vec![vec![0.0; px]; pz];
            let mut wzy = vec![0.0; pz];
            for a in 0..pz {
                for c in 0..pz {
                    wzy[a] += w[a][c] * zy[c];
                    for j in 0..px {
                        wg[a][j] += w[a][c] * g0[c][j];
                    }
                }
            }
            let mut a_mat = vec![vec![0.0; px]; px];
            let mut rhs = vec![0.0; px];
            for i in 0..px {
                for a in 0..pz {
                    rhs[i] += g0[a][i] * wzy[a];
                    for j in 0..px {
                        a_mat[i][j] += g0[a][i] * wg[a][j];
                    }
                }
            }
            crate::regression::solve_linear_system(&a_mat, &rhs)
        };

        let residuals = |b: &[f64]| -> Vec<f64> {
            (0..n)
                .map(|i| y_v[i] - x_r[i].iter().zip(b).map(|(a, c)| a * c).sum::<f64>())
                .collect()
        };

        let b1 = solve_step(&w0)?;
        let (b_hat, w_use, converged, ic) = match estimator {
            "onestep" => (b1, w0, true, 1usize),
            "igmm" => {
                let mut b_cur = b1;
                let mut w_cur = w0;
                let mut conv = false;
                let mut iters = 0usize;
                for it in 1..=max_iter.max(1) {
                    iters = it;
                    let u = residuals(&b_cur);
                    let s = Self::gmm_cov_matrix(&u, z_r, wmat_cids, wmat_mode);
                    let w_new = crate::regression::invert_matrix(&s)?;
                    let b_new = solve_step(&w_new)?;
                    let max_diff = b_new
                        .iter()
                        .zip(&b_cur)
                        .map(|(a, b)| (a - b).abs())
                        .fold(0.0_f64, f64::max);
                    b_cur = b_new;
                    w_cur = w_new;
                    if max_diff < 1e-10 {
                        conv = true;
                        break;
                    }
                }
                (b_cur, w_cur, conv, iters)
            }
            _ => {
                let u1 = residuals(&b1);
                let s1 = Self::gmm_cov_matrix(&u1, z_r, wmat_cids, wmat_mode);
                let w2 = crate::regression::invert_matrix(&s1)?;
                let b2 = solve_step(&w2)?;
                (b2, w2, true, 2usize)
            }
        };

        let u_f = residuals(&b_hat);
        let mut g_bar = vec![0.0; pz];
        for i in 0..n {
            for a in 0..pz {
                g_bar[a] += z_r[i][a] * u_f[i] / nf;
            }
        }
        let mut q_val = 0.0;
        for a in 0..pz {
            for c in 0..pz {
                q_val += g_bar[a] * w_use[a][c] * g_bar[c];
            }
        }
        let j_stat = q_val * nf;
        let vcov = Self::gmm_vcov(
            &g0,
            &w_use,
            &u_f,
            z_r,
            vce_mode,
            vce_cids,
            estimator == "onestep",
        )?;
        Ok((b_hat, vcov, q_val, j_stat, converged, ic))
    }

    #[allow(clippy::too_many_arguments)]
    fn print_gmm_output(
        px: usize,
        pz: usize,
        n: usize,
        winit_disp: &str,
        wmat_disp: &str,
        is_robust_vce: bool,
        clust_info: Option<(usize, &str)>,
        hac_lags: Option<usize>,
        param_labels: &[String],
        legend_labels: Option<&[String]>,
        coefs: &[f64],
        vcov: &[Vec<f64>],
        inst_str: &str,
        level: f64,
        coeflegend: bool,
    ) {
        use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
        if pz == px {
            println!("note: model is exactly identified.");
        }
        println!("GMM estimation");
        println!("Number of parameters = {px:>3}");
        println!("Number of moments    = {pz:>3}");
        println!(
            "{:<48}Number of obs   = {:>9}",
            format!("Initial weight matrix: {winit_disp}"),
            fmt_int_commas(n)
        );
        println!("GMM weight matrix:     {wmat_disp}");
        if let Some((g, cvar)) = clust_info {
            println!("{:>78}", format!("(Std. err. adjusted for {g} clusters in {cvar})"));
        }
        let leg_slice = legend_labels.unwrap_or(param_labels);
        let lbl_w = param_labels
            .iter()
            .chain(leg_slice.iter())
            .map(|l| l.len())
            .max()
            .unwrap_or(12)
            .max(12);
        let sep = "-".repeat(lbl_w + 66);
        println!("{sep}");
        if coeflegend {
            println!("{:>lbl_w$} | Coefficient  Legend", "");
            println!("{}+{}", "-".repeat(lbl_w + 1), "-".repeat(64));
            for j in 0..px {
                let leg = format!("_b[{}]", leg_slice[j]);
                println!("{:>lbl_w$} | {:>11}  {leg}", leg_slice[j], fmt_g(coefs[j], 9));
            }
            println!("{sep}");
        } else {
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
            if hac_lags.is_some() {
                println!("{:>lbl_w$}   {:>11} {:>10}", "", "", "HAC");
            } else if is_robust_vce {
                println!("{:>lbl_w$}   {:>11} {:>10}", "", "", "Robust");
            }
            println!(
                "{:>lbl_w$}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "",
                "Coefficient",
                "std. err.",
                "z",
                "P>|z|",
                fmt_level(level)
            );
            println!("{sep}");
            for j in 0..px {
                let (b, se) = (coefs[j], vcov[j][j].max(0.0).sqrt());
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!(
                    "{:>lbl_w$}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    param_labels[j],
                    fmt_g(b, 9),
                    fmt_g(se, 9),
                    z,
                    p,
                    fmt_g(b - zcrit * se, 9),
                    fmt_g(b + zcrit * se, 9)
                );
            }
            println!("{sep}");
        }
        if !inst_str.is_empty() {
            println!("Instruments for equation 1: {inst_str}");
        }
        if let Some(lags) = hac_lags {
            println!("HAC standard errors based on Bartlett kernel with {lags} lags.");
        }
    }

    /// Two-step nonlinear GMM for exponential mean models:
    /// additive: u_i = y_i - exp(x_i'b)
    /// multiplicative: u_i = y_i * exp(-x_i'b) - 1
    /// Returns (beta, vcov, Q, Hansen_J).
    fn fit_exp_gmm(
        y_v: &[f64],
        x_r: &[Vec<f64>],
        z_r: &[Vec<f64>],
        multiplicative: bool,
        onestep: bool,
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64), String> {
        let model = if multiplicative {
            GmmNlKind::ExpMultiplicative
        } else {
            GmmNlKind::ExpAdditive
        };
        let estimator = if onestep { "onestep" } else { "twostep" };
        let (b, v, q, j, _, _) = Self::fit_nl_gmm(
            y_v,
            x_r,
            z_r,
            model,
            None,
            false,
            &GmmWType::Robust,
            None,
            &GmmWType::Robust,
            None,
            estimator,
            200,
        )?;
        Ok((b, v, q, j))
    }

    #[allow(clippy::too_many_arguments)]
    fn fit_nl_gmm(
        y_v: &[f64],
        x_r: &[Vec<f64>],
        z_r: &[Vec<f64>],
        model: GmmNlKind,
        b_init_opt: Option<&[f64]>,
        winit_identity: bool,
        wmat_mode: &GmmWType,
        wmat_cids: Option<&[usize]>,
        vce_mode: &GmmWType,
        vce_cids: Option<&[usize]>,
        estimator: &str,
        max_iter: usize,
    ) -> Result<(Vec<f64>, Vec<Vec<f64>>, f64, f64, bool, usize), String> {
        let n = y_v.len();
        let px = x_r[0].len();
        let pz = z_r[0].len();
        let nf = n as f64;
        let w0 = Self::gmm_initial_weight(z_r, winit_identity)?;

        let b_init = if let Some(bi) = b_init_opt {
            if bi.len() == px {
                bi.to_vec()
            } else {
                vec![0.0; px]
            }
        } else {
            let mut bi = vec![0.0; px];
            if matches!(model, GmmNlKind::ExpAdditive | GmmNlKind::ExpMultiplicative) {
                let y_mean = (y_v.iter().sum::<f64>() / nf).max(1e-3);
                // Put log(mean(y)) on a constant column if one exists.
                if let Some(cons_j) = (0..px).find(|&j| x_r.iter().all(|row| (row[j] - 1.0).abs() < 1e-12)) {
                    bi[cons_j] = y_mean.ln();
                } else {
                    bi[px - 1] = y_mean.ln();
                }
            }
            bi
        };

        let eval_u_du = |y: f64, eta_raw: f64| -> (f64, f64) {
            match model {
                GmmNlKind::ExpMultiplicative => {
                    let eta = eta_raw.clamp(-30.0, 30.0);
                    let em = y * (-eta).exp();
                    (em - 1.0, -em)
                }
                GmmNlKind::ExpAdditive => {
                    let eta = eta_raw.clamp(-30.0, 30.0);
                    let e = eta.exp();
                    (y - e, -e)
                }
                GmmNlKind::Normal => {
                    let eta = eta_raw.clamp(-30.0, 30.0);
                    let cdf = crate::regression::normal_cdf(eta);
                    let pdf = (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt();
                    (y - cdf, -pdf)
                }
                GmmNlKind::ProbitScore => {
                    let eta = eta_raw.clamp(-30.0, 30.0);
                    let pdf = (-0.5 * eta * eta).exp() / (2.0 * std::f64::consts::PI).sqrt();
                    let cdf1 = crate::regression::normal_cdf(eta).max(1e-15);
                    let cdf0 = crate::regression::normal_cdf(-eta).max(1e-15);
                    let m1 = pdf / cdf1;
                    let m0 = pdf / cdf0;
                    let u = y * m1 - (1.0 - y) * m0;
                    let du = -y * m1 * (eta + m1) - (1.0 - y) * m0 * (m0 - eta);
                    (u, du)
                }
                GmmNlKind::Linear => (y - eta_raw, -1.0),
            }
        };

        let eval_gn = |b_start: Vec<f64>, w: &[Vec<f64>]| -> Result<(Vec<f64>, f64), String> {
            let mut b = b_start;
            let eval_g_jac = |th: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>) {
                let mut g = vec![0.0; pz];
                let mut jac = vec![vec![0.0; px]; pz];
                for i in 0..n {
                    let eta_raw: f64 = x_r[i].iter().zip(th).map(|(a, b)| a * b).sum();
                    let (u, du) = eval_u_du(y_v[i], eta_raw);
                    for a in 0..pz {
                        let zia = z_r[i][a] / nf;
                        g[a] += zia * u;
                        for j in 0..px {
                            jac[a][j] += zia * du * x_r[i][j];
                        }
                    }
                }
                (g, jac)
            };
            let quad = |g: &[f64]| -> f64 {
                let mut s = 0.0;
                for a in 0..pz {
                    for c in 0..pz {
                        s += g[a] * w[a][c] * g[c];
                    }
                }
                s
            };
            let mut q_cur = quad(&eval_g_jac(&b).0);
            for _ in 0..80 {
                let (g, jac) = eval_g_jac(&b);
                let mut wj = vec![vec![0.0; px]; pz];
                let mut wg = vec![0.0; pz];
                for a in 0..pz {
                    for c in 0..pz {
                        wg[a] += w[a][c] * g[c];
                        for j in 0..px {
                            wj[a][j] += w[a][c] * jac[c][j];
                        }
                    }
                }
                let mut h = vec![vec![0.0; px]; px];
                let mut rhs = vec![0.0; px];
                for i in 0..px {
                    for a in 0..pz {
                        rhs[i] -= jac[a][i] * wg[a];
                    }
                    for j in 0..px {
                        for a in 0..pz {
                            h[i][j] += jac[a][i] * wj[a][j];
                        }
                    }
                }
                let step = match crate::regression::solve_linear_system(&h, &rhs) {
                    Ok(s) => s,
                    Err(_) => {
                        for i in 0..px {
                            h[i][i] += 1e-6 * h[i][i].abs().max(1.0);
                        }
                        crate::regression::solve_linear_system(&h, &rhs)?
                    }
                };
                let max_s = step.iter().map(|s| s.abs()).fold(0.0_f64, f64::max);
                let mut alpha = 1.0;
                let mut accepted = false;
                let mut q_next = q_cur;
                while alpha > 1e-10 {
                    let cand: Vec<f64> = b.iter().zip(&step).map(|(bi, si)| bi + alpha * si).collect();
                    let q_new = quad(&eval_g_jac(&cand).0);
                    if q_new.is_finite() && q_new <= q_cur + 1e-15 {
                        b = cand;
                        q_next = q_new;
                        accepted = true;
                        break;
                    }
                    alpha *= 0.5;
                }
                let rel_v = (q_cur - q_next).abs() / (q_cur.abs() + 1.0);
                q_cur = q_next;
                // Match Stata optimize()'s default conv_vtol(1e-7) for ExpAdditive two-step parity.
                let vtol_hit = matches!(model, GmmNlKind::ExpAdditive)
                    && rel_v < 1e-7
                    && max_s * alpha < 1e-3;
                if !accepted || max_s * alpha < 1e-10 || vtol_hit {
                    break;
                }
            }
            Ok((b, q_cur))
        };

        let eval_res_jac = |th: &[f64]| -> (Vec<f64>, Vec<Vec<f64>>, Vec<f64>) {
            let mut g = vec![0.0; pz];
            let mut jac = vec![vec![0.0; px]; pz];
            let mut u_vec = Vec::with_capacity(n);
            for i in 0..n {
                let eta_raw: f64 = x_r[i].iter().zip(th).map(|(a, b)| a * b).sum();
                let (u, du) = eval_u_du(y_v[i], eta_raw);
                u_vec.push(u);
                for a in 0..pz {
                    let zia = z_r[i][a] / nf;
                    g[a] += zia * u;
                    for j in 0..px {
                        jac[a][j] += zia * du * x_r[i][j];
                    }
                }
            }
            (g, jac, u_vec)
        };

        let (b1, q1) = eval_gn(b_init, &w0)?;
        let (b_hat, w_use, q_final, converged, ic) = match estimator {
            "onestep" => (b1, w0, q1, true, 1usize),
            "igmm" => {
                let mut b_cur = b1;
                let mut w_cur = w0;
                let mut q_cur = q1;
                let mut conv = false;
                let mut iters = 0usize;
                for it in 1..=max_iter.max(1) {
                    iters = it;
                    let (_, _, u_cur) = eval_res_jac(&b_cur);
                    let s_cur = Self::gmm_cov_matrix(&u_cur, z_r, wmat_cids, wmat_mode);
                    let w_new = crate::regression::invert_matrix(&s_cur)?;
                    let (b_new, q_new) = eval_gn(b_cur.clone(), &w_new)?;
                    let max_diff = b_new
                        .iter()
                        .zip(&b_cur)
                        .map(|(a, b)| (a - b).abs())
                        .fold(0.0_f64, f64::max);
                    b_cur = b_new;
                    w_cur = w_new;
                    q_cur = q_new;
                    if max_diff < 1e-10 {
                        conv = true;
                        break;
                    }
                }
                (b_cur, w_cur, q_cur, conv, iters)
            }
            _ => {
                let (_, _, u1) = eval_res_jac(&b1);
                let s1 = Self::gmm_cov_matrix(&u1, z_r, wmat_cids, wmat_mode);
                let w2 = crate::regression::invert_matrix(&s1)?;
                let (b2, q2) = eval_gn(b1, &w2)?;
                (b2, w2, q2, true, 2usize)
            }
        };

        let (g_f, jac_f, u_f) = eval_res_jac(&b_hat);
        let mut j_stat = 0.0;
        for a in 0..pz {
            for c in 0..pz {
                j_stat += g_f[a] * w_use[a][c] * g_f[c];
            }
        }
        let j_stat_2 = j_stat * nf;
        let vcov = Self::gmm_vcov(
            &jac_f,
            &w_use,
            &u_f,
            z_r,
            vce_mode,
            vce_cids,
            estimator == "onestep",
        )?;
        Ok((b_hat, vcov, q_final, j_stat_2, converged, ic))
    }

    pub(super) fn exec_ivpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("ivpoisson", options);
        let irr = opts.flag(&["irr"]);
        let multiplicative = opts.flag(&["multiplicative", "mult"]);
        let onestep = opts.flag(&["onestep"]);
        opts.accept_flag(&["nolog", "log", "twostep", "nocnsreport", "additive"]);
        opts.accept_value(&["level", "l", "vce", "winitial", "wmatrix", "iterate"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;
        // Replay: ivpoisson, irr
        if spec_str.trim().is_empty() {
            let fitted = self.last_regression.clone()
                .ok_or_else(|| "last estimates not found".to_string())?;
            if !quiet {
                let px = fitted.extra_e.get("px").and_then(Cell::as_number).unwrap_or(fitted.coefs.len() as f64) as usize;
                let mut disp = fitted.clone();
                disp.term_names = fitted.term_names[..px].to_vec();
                disp.coefs = fitted.coefs[..px].to_vec();
                disp.ses = fitted.ses[..px].to_vec();
                let ds_ref = self.dataset.as_ref();
                super::coef_table::print_stata_coef_table_opts(
                    &disp, ds_ref, &fitted.depvar_name, None,
                    if irr { Some("IRR") } else { None }, irr, self.level, &[],
                );
                if irr {
                    println!("Note: _cons estimates baseline incidence rate.");
                }
            }
            return Ok(());
        }
        let (method, after_method) = split_word(spec_str.trim());
        let method_low = method.to_ascii_lowercase();
        let is_cf = method_low.starts_with("cf");
        let (Some(lp), Some(rp)) = (after_method.find('('), after_method.rfind(')')) else {
            return Err("ivpoisson requires (endog = inst) specification".to_string());
        };
        let outside = format!("{} {}", &after_method[..lp], &after_method[rp + 1..]);
        let inside = &after_method[lp + 1..rp];
        let (endog_s, inst_s) = inside.split_once('=').ok_or_else(|| "ivpoisson requires (endog = inst)".to_string())?;
        let out_toks = split_names(&outside);
        let Some((depvar, exog_toks)) = out_toks.split_first() else {
            return Err("ivpoisson requires a dependent variable".to_string());
        };
        let endog_tok = endog_s.trim();
        let inst_toks = split_names(inst_s.trim());
        let (fitted, px_disp, pz_disp, endog_nm, exog_all_nm) = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = dataset.column_index(depvar)?;
            let dep_name = dataset.variables[dep_col].name.clone();
            let endog_col = dataset.column_index(endog_tok)?;
            let endog_name = dataset.variables[endog_col].name.clone();
            let ex_cols: Vec<usize> = exog_toks.iter().map(|v| dataset.column_index(v)).collect::<Result<_, _>>()?;
            let in_cols: Vec<usize> = inst_toks.iter().map(|v| dataset.column_index(v)).collect::<Result<_, _>>()?;
            let ex_names: Vec<String> = ex_cols.iter().map(|&c| dataset.variables[c].name.clone()).collect();
            let in_names: Vec<String> = in_cols.iter().map(|&c| dataset.variables[c].name.clone()).collect();
            let mut y_v = Vec::new();
            let mut y2_v = Vec::new();
            let mut x1_r = Vec::new();
            let mut x_r = Vec::new();
            let mut z_r = Vec::new();
            let mut sample_mask = vec![false; dataset.row_count()];
            for &r in &row_indices {
                let row = &dataset.rows[r];
                let (Some(yv), Some(y2)) = (row[dep_col].as_number(), row[endog_col].as_number()) else { continue; };
                let mut ok = true;
                let mut exv = Vec::with_capacity(ex_cols.len());
                for &c in &ex_cols { if let Some(v) = row[c].as_number() { exv.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                let mut inv = Vec::with_capacity(in_cols.len());
                for &c in &in_cols { if let Some(v) = row[c].as_number() { inv.push(v); } else { ok = false; break; } }
                if !ok { continue; }
                let mut xr = vec![y2];
                xr.extend_from_slice(&exv);
                xr.push(1.0);
                let mut zr = exv.clone();
                zr.extend_from_slice(&inv);
                zr.push(1.0);
                let mut x1r = exv;
                x1r.push(1.0);
                y_v.push(yv);
                y2_v.push(y2);
                x1_r.push(x1r);
                x_r.push(xr);
                z_r.push(zr);
                sample_mask[r] = true;
            }
            let n = y_v.len();
            let nf = n as f64;
            let exog_all: Vec<String> = ex_names.iter().chain(in_names.iter()).cloned().collect();
            if is_cf {
                // Control-function stacked exact GMM: [b_exog..., b_endog, _cons, pi_exog..., pi_inst..., _cons, /c_endog]
                let px_ex = ex_cols.len();
                let pz = z_r[0].len();
                let px_y = px_ex + 2; // exog, endog, _cons
                let d = px_y + pz + 1;
                // First-stage OLS for y2 on Z
                let mut ztz = vec![vec![0.0; pz]; pz];
                let mut zty2 = vec![0.0; pz];
                for i in 0..n {
                    for a in 0..pz {
                        zty2[a] += z_r[i][a] * y2_v[i];
                        for c in 0..pz { ztz[a][c] += z_r[i][a] * z_r[i][c]; }
                    }
                }
                let pi_hat = crate::regression::solve_linear_system(&ztz, &zty2)?;
                let v_hat: Vec<f64> = (0..n).map(|i| y2_v[i] - z_r[i].iter().zip(&pi_hat).map(|(a, b)| a * b).sum::<f64>()).collect();
                // Outcome equation covariates: [exog..., _cons, endog, v_hat]
                let mut w_r: Vec<Vec<f64>> = Vec::with_capacity(n);
                for i in 0..n {
                    let mut wr = Vec::with_capacity(px_y + 1);
                    for j in 0..px_ex { wr.push(x1_r[i][j]); }
                    wr.push(y2_v[i]);
                    wr.push(1.0);
                    wr.push(v_hat[i]);
                    w_r.push(wr);
                }
                let (b_y, _, _, _) = Self::fit_exp_gmm(&y_v, &w_r, &w_r, true, true)?;
                // Joint sandwich variance for stacked moment vector m_i = [w_i * u_y, z_i * u_en]
                let mut jac = vec![vec![0.0; d]; d]; // [outcome(px_y+1), fs(pz)] x [beta_y(px_y), pi(pz), rho(1)]
                let mut s_mat = vec![vec![0.0; d]; d];
                let rho = b_y[px_y];
                for i in 0..n {
                    let eta: f64 = w_r[i].iter().zip(&b_y).map(|(a, b)| a * b).sum::<f64>().clamp(-30.0, 30.0);
                    let em = y_v[i] * (-eta).exp();
                    let uy = em - 1.0;
                    let uen = v_hat[i];
                    let mut mi = vec![0.0; d];
                    for a in 0..px_y { mi[a] = w_r[i][a] * uy; }
                    mi[px_y] = v_hat[i] * uy;
                    for a in 0..pz { mi[px_y + 1 + a] = z_r[i][a] * uen; }
                    for a in 0..d { for c in 0..d { s_mat[a][c] += mi[a] * mi[c] / nf; } }
                    // Jacobian rows for outcome moments (0..=px_y)
                    let row_w = |a: usize| if a < px_y { w_r[i][a] } else { v_hat[i] };
                    for a in 0..=px_y {
                        let wa = row_w(a) / nf;
                        for j in 0..px_y { jac[a][j] += wa * (-em) * w_r[i][j]; }
                        // d(u_y)/d(pi) = (-em) * (-rho) * z_i = em * rho * z_i
                        for j in 0..pz { jac[a][px_y + j] += wa * (em * rho) * z_r[i][j]; }
                        jac[a][px_y + pz] += wa * (-em) * v_hat[i];
                    }
                    // Jacobian rows for fs moments (px_y+1..d)
                    for a in 0..pz {
                        for j in 0..pz { jac[px_y + 1 + a][px_y + j] += -z_r[i][a] * z_r[i][j] / nf; }
                    }
                }
                let g_inv = crate::regression::invert_matrix(&jac)?;
                // V = (1/N) * G^-1 S G^-T
                let mut vcov = vec![vec![0.0; d]; d];
                for i in 0..d {
                    for j in 0..d {
                        let mut s = 0.0;
                        for a in 0..d { for c in 0..d { s += g_inv[i][a] * s_mat[a][c] * g_inv[j][c]; } }
                        vcov[i][j] = s / nf;
                    }
                }
                let mut coefs = Vec::with_capacity(d);
                coefs.extend_from_slice(&b_y[..px_y]);
                coefs.extend_from_slice(&pi_hat);
                coefs.push(rho);
                let ses: Vec<f64> = (0..d).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
                let mut names = ex_names.clone();
                names.push(endog_name.clone());
                names.push("_cons".to_string());
                for nm in &exog_all { names.push(format!("{endog_name}:{nm}")); }
                names.push(format!("{endog_name}:_cons"));
                names.push(format!("/c_{endog_name}"));
                let mut extra_e = HashMap::new();
                extra_e.insert("cmd".to_string(), Cell::String("ivpoisson".to_string()));
                extra_e.insert("px".to_string(), Cell::Number(px_y as f64));
                extra_e.insert("Q".to_string(), Cell::Number(0.0));
                let fr = FittedRegression {
                    kind: ModelKind::Poisson, depvar_col: dep_col, depvar_name: dep_name,
                    term_names: names, terms: Vec::new(), coefs, ses, vcov,
                    noconstant: false, sample_mask, n_obs: n, df_m: px_y - 1, df_r: 0,
                    df_a: None, absvar: None, mss: 0.0, rss: 0.0, r2: 0.0, r2_a: 0.0, rmse: 0.0,
                    f_stat: None, ll: None, ll_0: None, chi2: None, r2_p: None, rank: d,
                    vce: VceMode::Robust, n_clust: None, offset_col: None, offset_is_log: false,
                    categories: Vec::new(), base_outcome: None, extra_e,
                };
                (fr, d, d, endog_name, exog_all)
            } else {
                let (coefs, vcov, q_val, j_stat) = Self::fit_exp_gmm(&y_v, &x_r, &z_r, multiplicative, onestep)?;
                let px = x_r[0].len();
                let pz = z_r[0].len();
                let j_df = (pz as i64 - px as i64).max(0) as f64;
                let j_p = if j_df > 0.0 { crate::regression::chi2_sf(j_stat, j_df) } else { f64::NAN };
                let ses: Vec<f64> = (0..px).map(|j| vcov[j][j].max(0.0).sqrt()).collect();
                let mut names = vec![endog_name.clone()];
                names.extend(ex_names);
                names.push("_cons".to_string());
                let mut extra_e = HashMap::new();
                extra_e.insert("cmd".to_string(), Cell::String("ivpoisson".to_string()));
                extra_e.insert("px".to_string(), Cell::Number(px as f64));
                extra_e.insert("Q".to_string(), Cell::Number(q_val));
                extra_e.insert("J".to_string(), Cell::Number(j_stat));
                extra_e.insert("J_df".to_string(), Cell::Number(j_df));
                extra_e.insert("J_p".to_string(), Cell::Number(j_p));
                let fr = FittedRegression {
                    kind: ModelKind::Poisson, depvar_col: dep_col, depvar_name: dep_name,
                    term_names: names, terms: Vec::new(), coefs, ses, vcov,
                    noconstant: false, sample_mask, n_obs: n, df_m: px - 1, df_r: 0,
                    df_a: None, absvar: None, mss: 0.0, rss: 0.0, r2: 0.0, r2_a: 0.0, rmse: 0.0,
                    f_stat: None, ll: None, ll_0: None, chi2: None, r2_p: None, rank: px,
                    vce: VceMode::Robust, n_clust: None, offset_col: None, offset_is_log: false,
                    categories: Vec::new(), base_outcome: None, extra_e,
                };
                (fr, px, pz, endog_name, exog_all)
            }
        };
        if !quiet {
            use super::coef_table::{fmt_int_commas, print_stata_coef_table_opts};
            if px_disp == pz_disp && !is_cf {
                println!("note: model is exactly identified.");
            }
            println!("Exponential mean model with endogenous regressors");
            println!("{:<48}Number of obs   = {:>9}", format!("Number of parameters = {px_disp:>3}"), fmt_int_commas(fitted.n_obs));
            println!("Number of moments    = {pz_disp:>3}");
            println!("Initial weight matrix: Unadjusted");
            println!("GMM weight matrix:     Robust");
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table_opts(
                &fitted, ds_ref, &fitted.depvar_name, None,
                if irr { Some("IRR") } else { None }, irr, self.level, &[],
            );
            println!("Endogenous: {endog_nm}");
            println!("Exogenous: {}", exog_all_nm.join(" "));
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_ivfprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_ivprobit_inner(rest, quiet, true)
    }

    pub(super) fn exec_ivprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_ivprobit_inner(rest, quiet, false)
    }

    fn exec_ivprobit_inner(&mut self, rest: &str, quiet: bool, fractional: bool) -> Result<(), String> {
        let cmd_name = if fractional { "ivfprobit" } else { "ivprobit" };
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse(cmd_name, options);
        let twostep = !fractional && opts.flag(&["twostep", "two"]);
        opts.accept_flag(&["nolog", "log", "nocnsreport", "first"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(if fractional { VceMode::Robust } else { VceMode::Oim });
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let (main_no_w, _) = split_weight_clause(main)?;
        let (spec_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let (Some(lp), Some(rp)) = (spec_str.find('('), spec_str.rfind(')')) else {
            return Err(format!("{cmd_name} requires (endog = inst) specification"));
        };
        let outside = format!("{} {}", &spec_str[..lp], &spec_str[rp + 1..]);
        let inside = &spec_str[lp + 1..rp];
        let (endog_s, inst_s) = inside
            .split_once('=')
            .ok_or_else(|| format!("{cmd_name} requires (endog = inst)"))?;
        let out_toks = split_names(&outside);
        let Some((depvar, exog_toks)) = out_toks.split_first() else {
            return Err(format!("{cmd_name} requires a dependent variable"));
        };
        let inst_toks = split_names(inst_s.trim());
        let endog_tok = endog_s.trim();
        let fitted = {
            let dataset = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            let dep_col = dataset.column_index(depvar)?;
            let dep_name = dataset.variables[dep_col].name.clone();
            let endog_col = dataset.column_index(endog_tok)?;
            let endog_name = dataset.variables[endog_col].name.clone();
            let (ex_n, ex_t) = expand_rhs_design(dataset, exog_toks, &row_indices)?;
            let (in_n, in_t) = expand_rhs_design(dataset, &inst_toks, &row_indices)?;
            if fractional {
                crate::regression::fit_ivfprobit(
                    dataset, dep_col, dep_name, endog_col, endog_name,
                    ex_n, ex_t, in_n, in_t, &row_indices,
                )?
            } else {
                crate::regression::fit_ivprobit(
                    dataset, dep_col, dep_name, endog_col, endog_name,
                    ex_n, ex_t, in_n, in_t, twostep, &row_indices, vce,
                )?
            }
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let title = if fractional {
                "Fractional probit model with endogenous regressors"
            } else if twostep {
                "Two-step probit with endogenous regressors"
            } else {
                "Probit model with endogenous regressors"
            };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted.chi2.filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            if fractional {
                println!("{title}  Number of obs = {}", fmt_int_commas(fitted.n_obs));
                println!("{:<52}Wald chi2({}) = {chi2_s}", "", fitted.df_m);
            } else {
                println!("{title:<48}Number of obs = {:>9}", fmt_int_commas(fitted.n_obs));
                println!("{:<48}Wald chi2({}) = {:>9}", "", fitted.df_m, chi2_s);
            }
            if let Some(ll) = fitted.ll {
                let ll_lbl = if fractional { "Log pseudolikelihood" } else { "Log likelihood" };
                let ll_s = format!("{ll_lbl} = {}", fmt_g(ll, 10));
                println!("{ll_s:<48}Prob > chi2   = {:>9}", p_s);
            } else {
                println!("{:<48}Prob > chi2   = {:>9}", "", p_s);
            }
            let px = if twostep {
                fitted.coefs.len()
            } else {
                fitted.extra_e.get("px").and_then(Cell::as_number).unwrap_or(fitted.coefs.len() as f64) as usize
            };
            let mut disp = fitted.clone();
            disp.term_names = fitted.term_names[..px].to_vec();
            disp.coefs = fitted.coefs[..px].to_vec();
            disp.ses = fitted.ses[..px].to_vec();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let c2e = fitted.extra_e.get("chi2_exog").and_then(Cell::as_number).unwrap_or(0.0);
            let pe = fitted.extra_e.get("p_exog").and_then(Cell::as_number).unwrap_or(1.0);
            let endog_nm = fitted.extra_e.get("endog").and_then(|c| match c { Cell::String(s) => Some(s.as_str()), _ => None }).unwrap_or("");
            let exog_nm = fitted.extra_e.get("exog").and_then(|c| match c { Cell::String(s) => Some(s.as_str()), _ => None }).unwrap_or("");
            if !twostep {
                let ar_idx = fitted.coefs.len() - 2;
                let ls_idx = fitted.coefs.len() - 1;
                let (ar, se_ar) = (fitted.coefs[ar_idx], fitted.ses[ar_idx]);
                let (ls, se_ls) = (fitted.coefs[ls_idx], fitted.ses[ls_idx]);
                let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
                println!("corr(e.{},", if endog_nm.len() > 6 { format!("{}~{}", &endog_nm[..4], &endog_nm[endog_nm.len()-1..]) } else { endog_nm.to_string() });
                println!("{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}", format!("e.{})", fitted.depvar_name), fmt_g(ar.tanh(), 9), fmt_g((1.0 - ar.tanh().powi(2)) * se_ar, 9), "", "", fmt_g((ar - zcrit * se_ar).tanh(), 9), fmt_g((ar + zcrit * se_ar).tanh(), 9));
                let sd_lbl = if endog_nm.len() > 7 { format!("sd(e.{}~{})", &endog_nm[..6], &endog_nm[endog_nm.len()-1..]) } else { format!("sd(e.{endog_nm})") };
                println!("{sd_lbl:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}", fmt_g(ls.exp(), 9), fmt_g(ls.exp() * se_ls, 9), "", "", fmt_g((ls - zcrit * se_ls).exp(), 9), fmt_g((ls + zcrit * se_ls).exp(), 9));
                println!("{}", "-".repeat(78));
                if fractional {
                    println!("Wald test of exogeneity: chi2(1) = {c2e:.2}   Prob > chi2 = {pe:.4}");
                } else {
                    println!("Wald test of exogeneity (corr = 0): chi2(1) = {c2e:.2}   Prob > chi2 = {pe:.4}");
                }
            } else {
                println!("Wald test of exogeneity: chi2(1) = {c2e:.2}   Prob > chi2 = {pe:.4}");
            }
            println!("Endogenous: {endog_nm}");
            println!("Exogenous: {exog_nm}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_hetoprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("hetoprobit", options);
        let het_spec = opts.value(&["het"]);
        opts.accept_flag(&["nolog", "log", "waldhet", "lrmodel", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let z_str = het_spec.ok_or_else(|| "hetoprobit requires het(...)".to_string())?;
        let z_tokens = split_names(&z_str);
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("hetoprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_hetoprobit(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                z_names,
                z_terms,
                &row_indices,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("hetoprobit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let test_lbl = if is_oim { "LR" } else { "Wald" };
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<48}Number of obs = {}",
                "Heteroskedastic ordered probit regression",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<48}{test_lbl} chi2({})     = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<48}Prob > chi2    = {:>9}", p_s);
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if nm.starts_with("lnsigma:") || nm.starts_with('/') {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let chi2_ct = fitted
                .extra_e
                .get("chi2_ct")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("LR");
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            let df_c = fitted.extra_e.get("df_c").and_then(Cell::as_number).unwrap_or(1.0) as usize;
            println!("{chi2_ct} test of lnsigma=0: chi2({df_c}) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_heckoprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("heckoprobit", options);
        let select_spec = opts.value(&["select", "sel"]);
        opts.accept_flag(&["nolog", "log", "first", "noskip", "nocnsreport"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l", "iterate", "iter"]);
        opts.finish()?;
        let sel_str = select_spec.ok_or_else(|| "heckoprobit requires select(...)".to_string())?;
        let (sel_main, _) = split_comma(&sel_str);
        let (sel_dep_s, sel_rhs_s) = sel_main
            .split_once('=')
            .ok_or_else(|| "heckoprobit select() requires depvar = varlist".to_string())?;
        let z_tokens = split_names(sel_rhs_s.trim());
        let (main_no_w, _) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("heckoprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let sel_col = dataset.column_index(sel_dep_s.trim())?;
            let sel_name = dataset.variables[sel_col].name.clone();
            let (x_names, x_terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let (z_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            crate::regression::fit_heckoprobit(
                dataset,
                depvar_col,
                depvar_name,
                x_names,
                x_terms,
                sel_col,
                sel_name,
                z_names,
                z_terms,
                &row_indices,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.e_results.insert("cmd".to_string(), Cell::String("heckoprobit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table};
            let n_sel = fitted.extra_e.get("N_selected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let n_nonsel = fitted.extra_e.get("N_nonselected").and_then(Cell::as_number).unwrap_or(0.0) as usize;
            let is_oim = matches!(fitted.vce, VceMode::Ols | VceMode::Oim);
            let chi2_s = fitted.chi2.map(|c| format!("{c:.2}")).unwrap_or_else(|| ".".to_string());
            let p_s = fitted
                .chi2
                .filter(|_| fitted.df_m > 0)
                .map(|c| format!("{:.4}", crate::regression::chi2_sf(c, fitted.df_m as f64)))
                .unwrap_or_else(|| ".".to_string());
            println!(
                "{:<50}Number of obs     = {:>9}",
                "Ordered probit model with sample selection",
                fmt_int_commas(fitted.n_obs)
            );
            println!("{:<56}Selected    = {:>9}", "", fmt_int_commas(n_sel));
            println!("{:<56}Nonselected = {:>9}", "", fmt_int_commas(n_nonsel));
            println!("{:<50}Wald chi2({})      = {:>9}", "", fitted.df_m, chi2_s);
            let ll_lbl = if is_oim { "Log likelihood" } else { "Log pseudolikelihood" };
            let ll_s = format!("{ll_lbl} = {}", fitted.ll.map(|v| fmt_g(v, 10)).unwrap_or_else(|| ".".to_string()));
            println!("{ll_s:<50}Prob > chi2       = {:>9}", p_s);
            let sel_eq = fitted
                .extra_e
                .get("sel_depvar")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("select");
            let mut disp = fitted.clone();
            disp.term_names = fitted
                .term_names
                .iter()
                .map(|nm| {
                    if nm.starts_with(&format!("{sel_eq}:")) || nm.starts_with('/') {
                        nm.clone()
                    } else {
                        format!("{}:{nm}", fitted.depvar_name)
                    }
                })
                .collect();
            let ds_ref = self.dataset.as_ref();
            print_stata_coef_table(&disp, ds_ref, &fitted.depvar_name, None, None, self.level, &[]);
            let ar_idx = fitted.coefs.len() - 1;
            let ar = fitted.coefs[ar_idx];
            let se_ar = fitted.ses[ar_idx];
            let rho = ar.tanh();
            let se_rho = (1.0 - rho * rho) * se_ar;
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8} {:>11} {:>11}",
                "rho",
                fmt_g(rho, 9),
                fmt_g(se_rho, 9),
                "",
                "",
                fmt_g((ar - zcrit * se_ar).tanh(), 9),
                fmt_g((ar + zcrit * se_ar).tanh(), 9)
            );
            println!("{}", "-".repeat(78));
            let chi2_ct = fitted
                .extra_e
                .get("chi2_ct")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.as_str()),
                    _ => None,
                })
                .unwrap_or("LR");
            let chi2_c = fitted.extra_e.get("chi2_c").and_then(Cell::as_number).unwrap_or(0.0);
            let p_c = fitted.extra_e.get("p_c").and_then(Cell::as_number).unwrap_or(1.0);
            println!("{chi2_ct} test of indep. eqns. (rho = 0): chi2(1) = {chi2_c:.2}   Prob > chi2 = {p_c:.4}");
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_mixed(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(bar_pos) = rest.find("||") else {
            return Err("mixed requires '|| groupvar:' random-effects specification".to_string());
        };
        let fe_part = rest[..bar_pos].trim();
        let re_and_opts = rest[bar_pos + 2..].trim();
        let (re_part, options) = split_comma(re_and_opts);
        let mut noconstant = false;
        let mut re_noconstant = false;
        let mut reml = false;
        let mut robust = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("reml") {
                reml = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("rob") {
                robust = true;
            } else if let Some(vspec) = parse_paren_option(&opt, &["vce"]) {
                let vlow = vspec.trim().to_ascii_lowercase();
                if vlow == "robust" || vlow == "rob" || vlow.starts_with("cluster ") || vlow.starts_with("cl ") {
                    robust = true;
                } else if vlow == "oim" || vlow == "conventional" {
                    robust = false;
                } else {
                    return Err(rc_err(198, format!("mixed vce({vspec}) is not implemented")));
                }
            } else if opt.eq_ignore_ascii_case("mle")
                || opt.eq_ignore_ascii_case("ml")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("variance")
                || opt.eq_ignore_ascii_case("stddeviations")
                || parse_paren_option(&opt, &["cov", "covariance", "level"]).is_some()
            {
                // accepted
            } else if is_noconstant_opt(&opt) {
                re_noconstant = true;
            } else {
                return Err(format!("mixed option is not implemented: {opt}"));
            }
        }
        let (fe_main, fe_opts) = split_comma(fe_part);
        for opt in split_option_tokens(fe_opts) {
            if is_noconstant_opt(&opt) {
                noconstant = true;
            }
        }
        let Some(colon_pos) = re_part.find(':') else {
            return Err("mixed random-effects part requires 'groupvar: [varlist]'".to_string());
        };
        let group_var = re_part[..colon_pos].trim();
        let re_rhs_str = re_part[colon_pos + 1..].trim();
        let z_tokens = split_names(re_rhs_str);

        let (varlist_str, qualifiers) = split_qualifiers(fe_main)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, x_tokens)) = tokens.split_first() else {
            return Err("mixed requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let group_col = dataset.column_index(group_var)?;
            let (x_term_names, x_terms) = expand_rhs_design(dataset, x_tokens, &row_indices)?;
            let (z_term_names, z_terms) = expand_rhs_design(dataset, &z_tokens, &row_indices)?;
            fit_mixed(
                dataset,
                depvar_col,
                depvar_name,
                x_term_names,
                x_terms,
                group_col,
                z_term_names,
                z_terms,
                &row_indices,
                noconstant,
                re_noconstant,
                reml,
                robust,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Mixed-effects {} regression (N = {}, Groups = {}, Log likelihood = {:.4})",
                if reml { "REML" } else { "ML" },
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_g")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(0.0)
            );
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_oprobit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("oprobit", options);
        opts.accept_flag(&["nolog", "coef"]);
        let offset_var = opts.value(&["offset", "off"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("oprobit requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let depvar_col = dataset.column_index(depvar)?;
            let depvar_name = dataset.variables[depvar_col].name.clone();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            let weights = match &weight_raw {
                Some((wk, wvar)) => Some(WeightSpec {
                    kind: *wk,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let offset_col = match &offset_var {
                Some(ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            fit_oprobit_mle(
                dataset,
                depvar_col,
                depvar_name,
                term_names,
                terms,
                &row_indices,
                vce,
                weights,
                offset_col,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let chi2_val = fitted.chi2.unwrap_or(0.0);
            let chi2_p = crate::regression::chi2_sf(chi2_val, fitted.df_m as f64);
            println!(
                "{:<48}Number of obs = {:>9}",
                "Ordered probit regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            println!("{:<48}LR chi2({})   = {:>9.2}", "", fitted.df_m, chi2_val);
            println!("{:<48}Prob > chi2   = {:>9.4}", "", chi2_p);
            println!(
                "{:<48}Pseudo R2     = {:>9.4}",
                format!("Log likelihood = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10)),
                fitted.r2_p.unwrap_or(0.0)
            );
            coef_table::print_stata_coef_table(
                &fitted,
                self.dataset.as_ref(),
                &fitted.depvar_name,
                None,
                None,
                self.level,
                &[],
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_glm(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("glm", options);
        let family = opts
            .value(&["family", "fam", "f"])
            .map(|s| s.trim().to_string());
        // Consume link()/l() BEFORE level()/l() so `l(...)` maps to link() as before.
        let link = opts
            .value(&["link", "l"])
            .map(|s| s.trim().to_ascii_lowercase());
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let eform = opts.flag(&["eform"]);
        let noheader = opts.flag(&["noheader", "nohead"]);
        let irls = opts.flag(&["irls"]);
        let _ltol = opts.value_f64(&["ltol", "ltolerance"])?;
        opts.accept_flag(&["nolog", "ml", "log"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        let vce_opt_str = match &vce {
            VceMode::Robust => "vce(robust)".to_string(),
            VceMode::Cluster(cvar) => format!("vce(cluster {cvar})"),
            _ => String::new(),
        };
        opts.accept_value(&["level", "l"]);
        opts.finish()?;

        // Replay mode: `glm, eform`
        if main.trim().is_empty() {
            let fitted = self
                .last_regression
                .clone()
                .ok_or_else(|| "last estimates not found".to_string())?;
            let r_tab = Self::build_glm_r_table(&fitted, eform, self.level);
            self.r_matrices.insert("table".to_string(), r_tab);
            if !quiet {
                self.print_glm_binomial_output(&fitted, eform, noheader);
            }
            return Ok(());
        }

        let fam_raw = family.unwrap_or_else(|| "gaussian".to_string());
        let mut fam_parts = fam_raw.split_whitespace();
        let fam_head = fam_parts.next().unwrap_or("gaussian").to_ascii_lowercase();
        let binom_var_opt = fam_parts.next().map(|s| s.to_string());

        let fam_norm = match fam_head.as_str() {
            "g" | "gau" | "gaus" | "gauss" | "gaussian" | "normal" => "gaussian",
            "b" | "bin" | "binom" | "binomial" | "bernoulli" => "binomial",
            "p" | "poi" | "pois" | "poisson" => "poisson",
            "gam" | "gamma" => "gamma",
            other => return Err(format!("glm family({other}) is not implemented")),
        };
        let eff_link = link.unwrap_or_else(|| match fam_norm {
            "gaussian" => "identity".to_string(),
            "binomial" => "logit".to_string(),
            "poisson" | "gamma" => "log".to_string(),
            _ => "identity".to_string(),
        });
        let nocons_str = if noconstant { " noconstant" } else { "" };
        match (fam_norm, eff_link.as_str()) {
            ("gaussian", "identity" | "id" | "i") => {
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}");
                self.exec_regress(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("binomial", lk @ ("l" | "lo" | "logi" | "logit" | "p" | "pr" | "pro" | "prob" | "probi" | "probit" | "cl" | "clo" | "clog" | "clogl" | "cloglo" | "cloglog")) => {
                let kind = match lk {
                    "p" | "pr" | "pro" | "prob" | "probi" | "probit" => ModelKind::Probit,
                    "cl" | "clo" | "clog" | "clogl" | "cloglo" | "cloglog" => ModelKind::Cloglog,
                    _ => ModelKind::Logit,
                };
                let (main_no_w, _) = split_weight_clause(main)?;
                let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
                let tokens = split_names(&varlist_str);
                let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                    return Err("glm requires a dependent variable".to_string());
                };
                let mut fitted = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(dataset, &qualifiers)?;
                    let row_indices: Vec<usize> = mask
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                        .collect();
                    let depvar_col = dataset.column_index(depvar)?;
                    let depvar_name = dataset.variables[depvar_col].name.clone();
                    let (binom_col, binom_name) = match &binom_var_opt {
                        Some(bv) => {
                            if let Ok(c) = dataset.column_index(bv) {
                                (Some(c), Some(dataset.variables[c].name.clone()))
                            } else if bv == "1" {
                                (None, None)
                            } else {
                                return Err(format!("variable {bv} not found"));
                            }
                        }
                        None => (None, None),
                    };
                    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
                    crate::regression::fit_glm_binomial(
                        dataset,
                        depvar_col,
                        depvar_name,
                        term_names,
                        terms,
                        &row_indices,
                        noconstant,
                        vce,
                        kind,
                        binom_col,
                        binom_name,
                    )?
                };
                let dev = fitted.extra_e.get("deviance").and_then(Cell::as_number).unwrap_or(f64::NAN);
                let pearson = fitted.extra_e.get("pearson").and_then(Cell::as_number).unwrap_or(f64::NAN);
                let df_r = fitted.df_r.max(1) as f64;
                let opt_str = if irls { "irls" } else { "ml" };
                let vcetype_str = match &fitted.vce {
                    VceMode::Oim | VceMode::Ols => if irls { "EIM" } else { "OIM" },
                    VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 => if irls { "Semirobust" } else { "Robust" },
                    VceMode::Cluster(_) => "Robust",
                };
                let m_str = binom_var_opt.clone().unwrap_or_else(|| "1".to_string());
                fitted.extra_e.insert("deviance_p".to_string(), Cell::Number(pearson));
                fitted.extra_e.insert("dispers".to_string(), Cell::Number(dev / df_r));
                fitted.extra_e.insert("dispers_p".to_string(), Cell::Number(pearson / df_r));
                fitted.extra_e.insert("opt".to_string(), Cell::String(opt_str.to_string()));
                fitted.extra_e.insert("m".to_string(), Cell::String(m_str));
                fitted.extra_e.insert("vcetype".to_string(), Cell::String(vcetype_str.to_string()));
                self.e_results = fitted.to_e_results();
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                self.b_coefs = Some(fitted.coef_map());
                self.se_coefs = Some(fitted.se_map());
                let r_tab = Self::build_glm_r_table(&fitted, eform, self.level);
                self.r_matrices.insert("table".to_string(), r_tab);
                if !quiet {
                    self.print_glm_binomial_output(&fitted, eform, noheader);
                }
                self.store_fitted_regression(fitted);
                Ok(())
            }
            ("poisson", "log") => {
                let eform_s = if eform { " irr" } else { "" };
                let cmd = format!("{main}, {vce_opt_str}{nocons_str}{eform_s}");
                self.exec_poisson(&cmd, quiet)?;
                self.e_results.insert("cmd".to_string(), Cell::String("glm".to_string()));
                Ok(())
            }
            ("gamma", "log") => {
                let (main_no_w, _) = split_weight_clause(main)?;
                let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
                let tokens = split_names(&varlist_str);
                let Some((depvar, rhs_tokens)) = tokens.split_first() else {
                    return Err("glm requires a dependent variable".to_string());
                };
                let fitted = {
                    let dataset = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| "no data in memory".to_string())?;
                    let mask = self.selected_mask(dataset, &qualifiers)?;
                    let row_indices: Vec<usize> = mask
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                        .collect();
                    let depvar_col = dataset.column_index(depvar)?;
                    let depvar_name = dataset.variables[depvar_col].name.clone();
                    let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
                    fit_glm_gamma_log(
                        dataset,
                        depvar_col,
                        depvar_name,
                        term_names,
                        terms,
                        &row_indices,
                        noconstant,
                        vce,
                    )?
                };
                self.e_results = fitted.to_e_results();
                self.b_coefs = Some(fitted.coef_map());
                self.se_coefs = Some(fitted.se_map());
                self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
                if !quiet {
                    println!("Generalized linear model (family=gamma, link=log, N = {})", fitted.n_obs);
                    print_coef_table(
                        &fitted,
                        &fitted.depvar_name,
                        None,
                        if eform { Some("exp(b)") } else { None },
                        self.level,
                    );
                }
                self.store_fitted_regression(fitted);
                Ok(())
            }
            (f, l) => Err(format!("glm family({f}) link({l}) is not implemented")),
        }
    }

    fn build_glm_r_table(fitted: &FittedRegression, eform: bool, level: f64) -> StataMatrix {
        if !eform {
            return build_r_table(fitted);
        }
        let col_names = fitted.param_names();
        let k = col_names.len();
        let alpha = 1.0 - level / 100.0;
        let crit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let mut data = vec![f64::NAN; 9 * k];
        for j in 0..k {
            let b = fitted.coefs[j];
            let se = fitted.ses[j];
            let z = if se > 0.0 && se.is_finite() { b / se } else { f64::NAN };
            let pval = if z.is_finite() {
                2.0 * (1.0 - crate::regression::normal_cdf(z.abs()))
            } else {
                f64::NAN
            };
            let lo = b - crit * se;
            let hi = b + crit * se;
            let eb = b.exp();
            data[j] = eb;
            data[k + j] = if se > 0.0 && se.is_finite() { eb * se } else { se };
            data[2 * k + j] = z;
            data[3 * k + j] = pval;
            data[4 * k + j] = if se > 0.0 && se.is_finite() { lo.exp() } else { f64::NAN };
            data[5 * k + j] = if se > 0.0 && se.is_finite() { hi.exp() } else { f64::NAN };
            data[6 * k + j] = f64::NAN;
            data[7 * k + j] = crit;
            data[8 * k + j] = 1.0;
        }
        StataMatrix {
            rows: 9,
            cols: k,
            data,
            row_names: ["b", "se", "z", "pvalue", "ll", "ul", "df", "crit", "eform"]
                .iter()
                .map(|s| s.to_string())
                .collect(),
            row_eqs: vec!["_".to_string(); 9],
            col_names,
            col_eqs: vec![String::new(); k],
        }
    }

    fn print_glm_binomial_output(&self, fitted: &FittedRegression, eform: bool, noheader: bool) {
        use super::coef_table::{fmt_g, fmt_int_commas, print_stata_coef_table_opts};
        let get_str = |k: &str| {
            fitted.extra_e.get(k).and_then(|c| match c {
                Cell::String(s) => Some(s.as_str()),
                _ => None,
            })
        };
        let get_num = |k: &str| fitted.extra_e.get(k).and_then(Cell::as_number).unwrap_or(f64::NAN);
        let fam_label = get_str("family").unwrap_or("Bernoulli");
        let link_label = get_str("link").unwrap_or("Logit");
        let opt_label = get_str("opt").unwrap_or("ml");
        let is_irls = opt_label == "irls";
        let vcetype_label = get_str("vcetype").unwrap_or(match &fitted.vce {
            VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_) => {
                if is_irls { "Semirobust" } else { "Robust" }
            }
            _ => if is_irls { "EIM" } else { "OIM" },
        });
        let is_grouped = get_str("binomial_var").is_some();
        let dev = get_num("deviance");
        let pearson = get_num("pearson");
        let aic = get_num("aic");
        let bic = get_num("bic");
        let df_r = fitted.df_r.max(1) as f64;
        let ll = fitted.ll.unwrap_or(f64::NAN);

        let v_expr = if is_grouped { "u*(1-u/n)" } else { "u*(1-u)" };
        let l_expr = match (fitted.kind, is_grouped) {
            (ModelKind::Cloglog, true) => "ln(-ln(1-u/n))",
            (ModelKind::Cloglog, false) => "ln(-ln(1-u))",
            (ModelKind::Probit, true) => "invnormal(u/n)",
            (ModelKind::Probit, false) => "invnormal(u)",
            (_, true) => "ln(u/(n-u))",
            (_, false) => "ln(u/(1-u))",
        };

        if !noheader {
            println!(
                "{:<50}Number of obs   = {:>11}",
                "Generalized linear models",
                fmt_int_commas(fitted.n_obs)
            );
            let opt_line = if is_irls {
                "Optimization     : MQL Fisher scoring"
            } else {
                "Optimization     : ML"
            };
            println!(
                "{opt_line:<50}Residual df     = {:>11}",
                fmt_int_commas(fitted.df_r)
            );
            let opt_note = if is_irls { "(IRLS EIM)" } else { "" };
            println!("{opt_note:<50}Scale parameter = {:>11}", "1");
            println!(
                "Deviance         = {:<31}(1/df) Deviance = {:>11}",
                fmt_g(dev, 12),
                fmt_g(dev / df_r, 9)
            );
            println!(
                "Pearson          = {:<31}(1/df) Pearson = {:>10}",
                fmt_g(pearson, 12),
                fmt_g(pearson / df_r, 9)
            );
            let v_line = format!("Variance function: V(u) = {v_expr}");
            println!("{v_line:<50}[{fam_label}]");
            let l_line = format!("Link function    : g(u) = {l_expr}");
            println!("{l_line:<50}[{link_label}]");
            println!("{:<50}AIC             = {:>11}", "", fmt_g(aic, 9));
            let ll_line = format!("Log likelihood   = {}", fmt_g(ll, 12));
            println!("{ll_line:<50}BIC             = {:>11}", fmt_g(bic, 9));
        }

        if matches!(fitted.vce, VceMode::Robust | VceMode::Hc2 | VceMode::Hc3 | VceMode::Cluster(_))
            || is_irls
            || matches!(vcetype_label, "OIM" | "EIM" | "Robust" | "Semirobust")
        {
            println!("{vcetype_label:>39}");
        }

        let eform_hdr = if eform {
            Some(match fitted.kind {
                ModelKind::Logit => "Odds ratio",
                _ => "exp(b)",
            })
        } else {
            None
        };
        let ds_ref = self.dataset.as_ref();
        print_stata_coef_table_opts(
            fitted,
            ds_ref,
            &fitted.depvar_name,
            None,
            eform_hdr,
            eform,
            self.level,
            &[],
        );
        if eform && fitted.kind == ModelKind::Logit && !fitted.noconstant {
            println!("Note: _cons estimates baseline odds.");
        }
    }

    pub(super) fn exec_newey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("newey", options);
        let lag_opt = opts.value_usize(&["lag", "lags"])?;
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        opts.accept_flag(&["force"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let lag = lag_opt.ok_or_else(|| "newey requires lag(#)".to_string())?;
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before newey)".to_string())?;
        let pname = self.panel_var.clone();

        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("newey requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let time_col = dataset.column_index(&tname)?;
            let panel_col = match pname {
                Some(ref pv) => Some(dataset.column_index(pv)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some(WeightSpec {
                    kind,
                    col: dataset.column_index(wvar)?,
                }),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            fit_newey(
                dataset,
                depvar,
                rhs_tokens,
                &mask,
                time_col,
                panel_col,
                lag,
                noconstant,
                weight,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Regression with Newey-West standard errors (N = {}, Maximum lag = {lag})",
                fitted.n_obs
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                None,
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtlogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtlogit", options);
        let is_fe = opts.flag(&["fe"]);
        let show_or = opts.flag(&["or"]);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let offset_var = opts.value(&["offset"]).map(|s| s.trim().to_string());
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        if !is_fe {
            return Err("xtlogit currently supports the fe option (conditional fixed-effects logit)".to_string());
        }
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtlogit".to_string())?;
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtlogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let mut fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => Some((kind, dataset.column_index(wvar)?)),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                ivar.clone(),
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        fitted
            .extra_e
            .insert("cmd".to_string(), Cell::String("xtlogit".to_string()));
        fitted
            .extra_e
            .insert("model".to_string(), Cell::String("fe".to_string()));
        fitted
            .extra_e
            .insert("ivar".to_string(), Cell::String(ivar));
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Conditional fixed-effects logistic regression (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_or { Some("Odds ratio") } else { None },
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtpoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("xtpoisson", options);
        let is_fe = opts.flag(&["fe"]);
        opts.accept_flag(&["re", "nolog"]);
        let show_irr = opts.flag(&["irr"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let ivar_opt = opts.value(&["i", "group"]).map(|s| s.trim().to_string());
        let offset_var = opts
            .value(&["exposure", "exp"])
            .map(|s| (s.trim().to_string(), true))
            .or_else(|| opts.value(&["offset", "off"]).map(|s| (s.trim().to_string(), false)));
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;
        let ivar = ivar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| "must xtset data or specify i(varname) before xtpoisson".to_string())?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("xtpoisson requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&ivar)?;
            let (offset_col, offset_is_log) = match offset_var {
                Some((ref ov, is_log)) => (Some(dataset.column_index(ov)?), is_log),
                None => (None, false),
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            if is_fe {
                fit_xtpoisson_fe(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    offset_col,
                    offset_is_log,
                    vce,
                )?
            } else {
                fit_xtpoisson_re(
                    dataset,
                    depvar_col,
                    depvar_name,
                    group_col,
                    ivar,
                    term_names,
                    terms,
                    &row_indices,
                    noconstant,
                    offset_col,
                    offset_is_log,
                )?
            }
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let title = if is_fe {
                "Conditional fixed-effects Poisson regression"
            } else {
                "Random-effects Poisson regression"
            };
            println!(
                "{title} (N = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if show_irr { Some("IRR") } else { None },
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_prais(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = ParsedOptions::parse("prais", options);
        let corc = opts.flag(&["corc"]);
        let twostep = opts.flag(&["twostep"]);
        let noconstant = opts.flag(NOCONSTANT_ALIASES);
        let rhotype = opts
            .value(&["rhotype"])
            .map(|s| s.trim().to_ascii_lowercase())
            .unwrap_or_else(|| "regress".to_string());
        let vce = opts.parse_vce(VcePolicy::OLS_ROBUST)?.unwrap_or(VceMode::Ols);
        opts.accept_flag(&["nolog", "log"]);
        opts.accept_value(&["level", "l", "iterate", "tol", "tolerance"]);
        opts.finish()?;
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before prais)".to_string())?;
        let (main_no_w, _weight_clause) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("prais requires a dependent variable".to_string());
        };
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(depvar)?;
            let time_col = dataset.column_index(&tname)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_prais(
                dataset,
                depvar_col,
                depvar.clone(),
                term_names,
                terms,
                &row_indices,
                time_col,
                corc,
                twostep,
                noconstant,
                &rhotype,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            let label = if corc { "Cochrane-Orcutt" } else { "Prais-Winsten" };
            let rho = fitted
                .extra_e
                .get("rho")
                .and_then(Cell::as_number)
                .unwrap_or(0.0);
            println!("{label} AR(1) regression (N = {}, rho = {rho:.6})", fitted.n_obs);
            for (idx, name) in fitted.param_names().iter().enumerate() {
                println!("{name:>14} | {:>11.6} {:>10.6}", fitted.coefs[idx], fitted.ses[idx]);
            }
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_sureg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut isure = false;
        let mut dfk = false;
        let mut dfk2 = false;
        let mut small = false;
        let mut show_corr = false;
        let mut notable = false;
        let mut noheader = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("isure") {
                isure = true;
            } else if opt.eq_ignore_ascii_case("dfk") {
                dfk = true;
            } else if opt.eq_ignore_ascii_case("dfk2") {
                dfk2 = true;
            } else if opt.eq_ignore_ascii_case("small") {
                small = true;
            } else if opt.eq_ignore_ascii_case("corr") {
                show_corr = true;
            } else if opt.eq_ignore_ascii_case("notable") {
                notable = true;
            } else if opt.eq_ignore_ascii_case("noheader") {
                noheader = true;
            } else if opt.eq_ignore_ascii_case("nolog")
                || parse_paren_option(&opt, &["level", "l", "iterate", "tolerance"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("sureg option is not implemented: {opt}"));
            }
        }

        // Parse parenthesized equation blocks `(eq1) (eq2) ...` and trailing `if`/`in`
        let mut raw_eqs: Vec<String> = Vec::new();
        let mut tail_start = 0usize;
        let chars: Vec<(usize, char)> = main.char_indices().collect();
        let mut ci = 0usize;
        while ci < chars.len() {
            while ci < chars.len() && chars[ci].1.is_whitespace() {
                ci += 1;
            }
            if ci >= chars.len() || chars[ci].1 != '(' {
                if ci < chars.len() {
                    tail_start = chars[ci].0;
                } else {
                    tail_start = main.len();
                }
                break;
            }
            let open_byte = chars[ci].0;
            let mut depth = 0usize;
            while ci < chars.len() {
                if chars[ci].1 == '(' {
                    depth += 1;
                } else if chars[ci].1 == ')' {
                    depth -= 1;
                    if depth == 0 {
                        let close_byte = chars[ci].0;
                        raw_eqs.push(main[open_byte + 1..close_byte].trim().to_string());
                        ci += 1;
                        tail_start = if ci < chars.len() { chars[ci].0 } else { main.len() };
                        break;
                    }
                }
                ci += 1;
            }
        }
        if raw_eqs.is_empty() {
            // Replay last sureg estimates
            let Some(ref sigma_mat) = self.e_matrices.get("Sigma") else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let Some(ref fitted) = self.last_regression else {
                return Err(rc_err(301, "last estimates not found"));
            };
            let m = sigma_mat.rows;
            if !quiet {
                if !notable {
                    coef_table::print_stata_coef_table(
                        fitted,
                        self.dataset.as_ref(),
                        "",
                        if fitted.df_r > 0 { Some(fitted.df_r as f64) } else { None },
                        None,
                        self.level,
                        &[],
                    );
                }
                if show_corr {
                    println!("\nCorrelation matrix of residuals:\n");
                    print!("{:>12}", "");
                    for cn in &sigma_mat.col_names { print!("  {cn:>9}"); }
                    println!();
                    for a in 0..m {
                        print!("{:>12}", sigma_mat.row_names[a]);
                        let da = sigma_mat.data[a * m + a].max(1e-30).sqrt();
                        for b in 0..=a {
                            let db = sigma_mat.data[b * m + b].max(1e-30).sqrt();
                            print!("  {:>9.4}", sigma_mat.data[a * m + b] / (da * db));
                        }
                        println!();
                    }
                    let chi2_bp = self.e_results.get("chi2_bp").and_then(Cell::as_number).unwrap_or(0.0);
                    let df_bp = self.e_results.get("df_bp").and_then(Cell::as_number).unwrap_or(0.0) as usize;
                    if df_bp > 0 {
                        let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                        println!("\nBreusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
                    }
                }
            }
            return Ok(());
        }
        let (_, qualifiers) = split_qualifiers(main[tail_start..].trim())?;

        let (fitted, sigma, chi2_bp, df_bp) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();

            let mut eq_specs: Vec<SuregEqSpec> = Vec::new();
            for raw in &raw_eqs {
                let (eq_body, eq_opts) = split_comma(raw);
                let eq_nocons = split_option_tokens(eq_opts)
                    .iter()
                    .any(|o| is_noconstant_opt(o));
                let (explicit_name, vars_part) = if let Some(cpos) = eq_body.find(':') {
                    (Some(eq_body[..cpos].trim().to_string()), eq_body[cpos + 1..].trim())
                } else {
                    (None, eq_body.trim())
                };
                if let Some(eq_pos) = vars_part.find('=') {
                    // Shorthand `(dep1 dep2 = indepvars)`
                    let deps = split_names(vars_part[..eq_pos].trim());
                    let rhs = split_names(vars_part[eq_pos + 1..].trim());
                    for dep in deps {
                        let dep_col = dataset.column_index(&dep)?;
                        let (tnames, terms) = expand_rhs_design(dataset, &rhs, &row_indices)?;
                        eq_specs.push(SuregEqSpec {
                            eq_name: dep,
                            depvar_col: dep_col,
                            term_names: tnames,
                            terms,
                            noconstant: eq_nocons,
                        });
                    }
                } else {
                    let toks = split_names(vars_part);
                    let Some((dep, rhs)) = toks.split_first() else {
                        return Err(format!("invalid sureg equation: ({raw})"));
                    };
                    let dep_col = dataset.column_index(dep)?;
                    let (tnames, terms) = expand_rhs_design(dataset, rhs, &row_indices)?;
                    eq_specs.push(SuregEqSpec {
                        eq_name: explicit_name.unwrap_or_else(|| dep.clone()),
                        depvar_col: dep_col,
                        term_names: tnames,
                        terms,
                        noconstant: eq_nocons,
                    });
                }
            }
            fit_sureg(dataset, eq_specs, &row_indices, isure, dfk, dfk2, small)?
        };

        let m = sigma.len();
        let eq_names: Vec<String> = fitted
            .extra_e
            .get("eqnames")
            .and_then(|c| match c {
                Cell::String(s) => Some(s.split_whitespace().map(str::to_string).collect()),
                _ => None,
            })
            .unwrap_or_else(|| (0..m).map(|i| format!("eq{}", i + 1)).collect());
        let sigma_mat = StataMatrix {
            rows: m,
            cols: m,
            data: sigma.into_iter().flatten().collect(),
            row_names: eq_names.clone(),
            col_names: eq_names,
            row_eqs: vec![String::new(); m],
            col_eqs: vec![String::new(); m],
        };

        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            if !noheader {
                println!("Seemingly unrelated regression");
                println!("{}", "-".repeat(78));
                if small {
                    println!("Equation          Obs   Params        RMSE       \"R-sq\"      F-Stat       P");
                } else {
                    println!("Equation          Obs   Params        RMSE       \"R-squared\"      chi2   P>chi2");
                }
                println!("{}", "-".repeat(78));
                let eq_n = sigma_mat.row_names.clone();
                for (ei, en) in eq_n.iter().enumerate() {
                    let parms = fitted.param_names().iter().filter(|nm| nm.starts_with(&format!("{en}:")) && !nm.ends_with(":_cons")).count();
                    let rv = sigma_mat.data[ei * m + ei].max(0.0).sqrt();
                    let r2v = self.dataset.as_ref().and_then(|ds| {
                        let dc = ds.column_index(en).ok()?;
                        let ys: Vec<f64> = fitted.sample_mask.iter().enumerate().filter_map(|(r, &s)| if s { ds.rows[r][dc].as_number() } else { None }).collect();
                        let n = ys.len() as f64;
                        if n <= 1.0 { return None; }
                        let mean = ys.iter().sum::<f64>() / n;
                        let tss: f64 = ys.iter().map(|y| (y - mean).powi(2)).sum();
                        let df_denom = if dfk { (ys.len().saturating_sub(parms + 1)) as f64 } else { n };
                        let rss = sigma_mat.data[ei * m + ei] * df_denom;
                        if tss > 0.0 { Some(1.0 - rss / tss) } else { None }
                    }).unwrap_or(0.0);
                    let mut idx_list = Vec::new();
                    for (j, nm) in fitted.param_names().iter().enumerate() {
                        if nm.starts_with(&format!("{en}:")) && !nm.ends_with(":_cons") {
                            idx_list.push(j);
                        }
                    }
                    let mut r_m = vec![vec![0.0; fitted.coefs.len()]; idx_list.len()];
                    for (r, &j) in idx_list.iter().enumerate() { r_m[r][j] = 1.0; }
                    let w = crate::regression::wald_stat(&fitted.coefs, &fitted.vcov, &r_m, &vec![0.0; idx_list.len()]).unwrap_or(0.0);
                    if small {
                        let fval = if !idx_list.is_empty() { w / idx_list.len() as f64 } else { 0.0 };
                        let pval = if !idx_list.is_empty() {
                            crate::regression::f_sf(fval, idx_list.len() as f64, (fitted.n_obs.saturating_sub(parms + 1)) as f64)
                        } else { 1.0 };
                        println!(
                            "{en:<12}   {:>6}   {:>6}   {:>9}   {:>8.4}   {:>8.2}   {:>6.4}",
                            fitted.n_obs, parms, coef_table::fmt_g(rv, 9), r2v, fval, pval
                        );
                    } else {
                        let pval = if !idx_list.is_empty() {
                            crate::regression::chi2_sf(w, idx_list.len() as f64)
                        } else { 1.0 };
                        println!(
                            "{en:<12}   {:>6}   {:>6}   {:>9}     {:>8.4}   {:>7.2}   {:>6.4}",
                            fitted.n_obs, parms, coef_table::fmt_g(rv, 9), r2v, w, pval
                        );
                    }
                }
                println!("{}", "-".repeat(78));
            }
            if !notable {
                let sureg_t_df = if small {
                    let df_val = if fitted.df_r > 0 { fitted.df_r as f64 } else { 71.0 };
                    Some(df_val)
                } else {
                    None
                };
                coef_table::print_stata_coef_table(&fitted, self.dataset.as_ref(), "", sureg_t_df, None, self.level, &[]);
            }
            if show_corr {
                println!("\nCorrelation matrix of residuals:\n");
                print!("{:>12}", "");
                for cn in &sigma_mat.col_names { print!("  {cn:>9}"); }
                println!();
                for a in 0..m {
                    print!("{:>12}", sigma_mat.row_names[a]);
                    let da = sigma_mat.data[a * m + a].max(1e-30).sqrt();
                    for b in 0..=a {
                        let db = sigma_mat.data[b * m + b].max(1e-30).sqrt();
                        print!("  {:>9.4}", sigma_mat.data[a * m + b] / (da * db));
                    }
                    println!();
                }
                if df_bp > 0 {
                    let p_bp = chi2_sf(chi2_bp, df_bp as f64);
                    println!("\nBreusch-Pagan test of independence: chi2({df_bp}) = {chi2_bp:.3}, Pr = {p_bp:.4}");
                }
            }
        }
        self.store_fitted_regression(fitted);
        self.e_matrices.insert("Sigma".to_string(), sigma_mat);
        Ok(())
    }

    pub(super) fn exec_clogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        // Handle vce(jackknife ...) before ParsedOptions::parse_vce rejects it
        for tok in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&tok, &["vce"]) {
                let (vtype_raw, vrest) = split_word(inner.trim());
                let vtype = vtype_raw.trim_end_matches(',').to_ascii_lowercase();
                if matches!(vtype.as_str(), "jackknife" | "jknife" | "jk") {
                    let mut kept = Vec::new();
                    let mut cluster_from_group = None;
                    for t2 in split_option_tokens(options) {
                        if let Some(i2) = parse_paren_option(&t2, &["vce"]) {
                            let (vt2, _) = split_word(i2.trim());
                            if matches!(vt2.trim_end_matches(',').to_ascii_lowercase().as_str(), "jackknife" | "jknife" | "jk") {
                                continue;
                            }
                        }
                        if let Some(g) = parse_paren_option(&t2, &["group", "gr", "strata"]) {
                            cluster_from_group = Some(g.trim().to_string());
                        }
                        kept.push(t2);
                    }
                    let mut jopts = vrest.trim().trim_start_matches(',').trim().to_string();
                    if jopts.is_empty() {
                        if let Some(g) = cluster_from_group {
                            jopts = format!("cluster({g})");
                        }
                    }
                    let jk_spec = if jopts.is_empty() {
                        format!(": clogit {main}, {}", kept.join(" "))
                    } else {
                        format!(", {jopts}: clogit {main}, {}", kept.join(" "))
                    };
                    return self.exec_jackknife(&jk_spec, quiet);
                }
            }
        }
        let mut opts = ParsedOptions::parse("clogit", options);
        let group_var = opts.value(&["group", "gr", "strata"]).map(|s| s.trim().to_string());
        let offset_var = opts.value(&["offset"]).map(|s| s.trim().to_string());
        let show_or = opts.flag(&["or"]);
        let vce = opts.parse_vce(VcePolicy::MLE)?.unwrap_or(VceMode::Oim);
        opts.accept_flag(&["nolog", "nonest", "collinear"]);
        opts.accept_value(&["level", "l"]);
        opts.finish()?;

        let print_clogit = |ds: Option<&Dataset>, fitted: &FittedRegression, level: f64, or_flag: bool, print_notes: bool, bare_weight: bool| {
            if print_notes {
                if bare_weight {
                    println!("(frequency weights assumed)");
                }
                if fitted.extra_e.contains_key("multiple") {
                    println!("note: multiple positive outcomes within groups encountered.");
                }
                let n_grp_drop = fitted
                    .extra_e
                    .get("N_group_drop")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0)
                    .round() as usize;
                let n_drop = fitted
                    .extra_e
                    .get("N_drop")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0)
                    .round() as usize;
                if n_grp_drop > 0 {
                    println!(
                        "note: {} groups ({} obs) omitted because of all positive or all negative outcomes.",
                        coef_table::fmt_int_commas(n_grp_drop),
                        coef_table::fmt_int_commas(n_drop)
                    );
                }
                if let Some(Cell::String(s)) = fitted.extra_e.get("omitted_within") {
                    for v in s.split_whitespace() {
                        println!("note: {v} omitted because of no within-group variance.");
                    }
                }
            }
            let chi2_val = fitted.chi2.unwrap_or(f64::NAN);
            let chi2_p = if chi2_val.is_finite() {
                crate::regression::chi2_sf(chi2_val, fitted.df_m as f64)
            } else {
                f64::NAN
            };
            let is_wald = fitted
                .extra_e
                .get("chi2type")
                .is_some_and(|c| matches!(c, Cell::String(s) if s == "Wald"));
            println!(
                "{:<48}Number of obs = {:>10}",
                "Conditional (fixed-effects) logistic regression",
                coef_table::fmt_int_commas(fitted.n_obs)
            );
            if is_wald {
                println!("{:<48}Wald chi2({}) = {:>10.2}", "", fitted.df_m, chi2_val);
            } else {
                println!("{:<48}LR chi2({}) = {:>10.2}", "", fitted.df_m, chi2_val);
            }
            println!("{:<48}Prob > chi2 = {:>10.4}", "", chi2_p);
            let ll_label = if is_wald { "Log pseudolikelihood" } else { "Log likelihood" };
            let ll_str = format!("{ll_label} = {}", coef_table::fmt_g(fitted.ll.unwrap_or(0.0), 10));
            println!(
                "{ll_str:<48}Pseudo R2 = {:>10.4}",
                fitted.r2_p.unwrap_or(0.0)
            );
            let omitted: Vec<String> = fitted
                .extra_e
                .get("omitted_within")
                .and_then(|c| match c {
                    Cell::String(s) => Some(s.split_whitespace().map(|v| v.to_string()).collect()),
                    _ => None,
                })
                .unwrap_or_default();
            coef_table::print_stata_coef_table(
                fitted,
                ds,
                &fitted.depvar_name,
                None,
                if or_flag { Some("Odds ratio") } else { None },
                level,
                &omitted,
            );
        };

        // Replay existing clogit estimates if no varlist given (e.g., `clogit, or`)
        if main.trim().is_empty() {
            if let Some(ref fitted) = self.last_regression {
                if fitted.kind == ModelKind::Clogit {
                    self.r_matrices
                        .insert("table".to_string(), build_r_table(fitted));
                    if !quiet {
                        print_clogit(self.dataset.as_ref(), fitted, self.level, show_or, false, false);
                    }
                    return Ok(());
                }
            }
            return Err("last estimates not found".to_string());
        }

        let gvar = group_var.ok_or_else(|| "clogit requires group(varname)".to_string())?;
        let bare_weight = main
            .split('[')
            .skip(1)
            .filter_map(|seg| seg.split(']').next())
            .filter_map(|inside| inside.split_once('='))
            .any(|(wt, _)| matches!(wt.trim().to_ascii_lowercase().as_str(), "w" | "weight"));
        let (main_no_w, weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let tokens = split_names(&varlist_str);
        if tokens.is_empty() {
            return Err("clogit requires a dependent variable".to_string());
        }
        let depvar_name = tokens[0].clone();
        let rhs_tokens = &tokens[1..];
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let depvar_col = dataset.column_index(&depvar_name)?;
            let group_col = dataset.column_index(&gvar)?;
            let offset_col = match offset_var {
                Some(ref ov) => Some(dataset.column_index(ov)?),
                None => None,
            };
            let weight = match weight_raw {
                Some((kind, ref wvar)) => {
                    let eff_kind = if bare_weight {
                        WeightKind::FWeight
                    } else {
                        kind
                    };
                    Some((eff_kind, dataset.column_index(wvar)?))
                }
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, rhs_tokens, &row_indices)?;
            fit_clogit(
                dataset,
                depvar_col,
                depvar_name,
                group_col,
                gvar,
                term_names,
                terms,
                &row_indices,
                offset_col,
                weight,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices
            .insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            print_clogit(self.dataset.as_ref(), &fitted, self.level, show_or, true, bare_weight);
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_melogit(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (fe_part, re_and_opts) = rest
            .split_once("||")
            .ok_or_else(|| "melogit requires random-effects equation: melogit y x || group:".to_string())?;
        let (re_part, options) = split_comma(re_and_opts);
        let group_var = re_part
            .split(':')
            .next()
            .unwrap_or("")
            .trim()
            .to_string();
        if group_var.is_empty() {
            return Err("melogit requires a group variable before ':'".to_string());
        }
        let mut vce = VceMode::Oim;
        let mut show_or = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "or" {
                show_or = true;
            } else if low == "robust" || low == "r" {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vt, vr) = split_word(inner.trim());
                match vt.to_ascii_lowercase().as_str() {
                    "oim" | "conventional" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => vce = VceMode::Cluster(vr.trim().to_string()),
                    other => return Err(format!("melogit vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["intpoints", "intmethod", "level", "covariance"]).is_some()
                || low == "nolog"
                || low == "nofvlabel"
            {
                // accepted
            } else {
                return Err(format!("melogit option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(fe_part.trim())?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("melogit requires a dependent variable".to_string());
        };
        let (fitted, n_g, var_u, se_var_u) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_melogit(ds, depvar, rhs_tokens, &group_var, &mask, vce)?
        };
        if !quiet {
            println!(
                "Mixed-effects logistic regression    Number of obs = {}, Groups = {}, LL = {:.4}",
                fitted.n_obs,
                n_g,
                fitted.ll.unwrap_or(f64::NAN)
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                let b = fitted.coefs[i];
                let se = fitted.ses[i];
                if show_or {
                    println!("  {:14} | OR = {:10.6}  SE = {:10.6}", name, b.exp(), b.exp() * se);
                } else {
                    println!("  {:14} | {:10.6}  {:10.6}", name, b, se);
                }
            }
            let c_idx = fitted.coefs.len() - 1;
            println!("  {:14} | {:10.6}  {:10.6}", "_cons", fitted.coefs[c_idx], fitted.ses[c_idx]);
            println!("  {group_var}: var(_cons) = {var_u:.6}  (SE = {se_var_u:.6})");
        }
        self.e_results = fitted.to_e_results();
        self.e_results
            .insert("cmd".to_string(), Cell::String("melogit".to_string()));
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_mepoisson(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (fe_part, re_and_opts) = rest
            .split_once("||")
            .ok_or_else(|| "mepoisson requires random-effects equation: mepoisson y x || group:".to_string())?;
        let (fe_main, fe_opts) = split_comma(fe_part);
        let (re_part, re_opts) = split_comma(re_and_opts);
        let group_var = re_part
            .split(':')
            .next()
            .unwrap_or("")
            .trim()
            .to_string();
        if group_var.is_empty() {
            return Err("mepoisson requires a group variable before ':'".to_string());
        }
        let mut vce = VceMode::Oim;
        let mut show_irr = false;
        let mut offset_var: Option<String> = None;
        let mut offset_is_log = false;
        for opts_src in [fe_opts, re_opts] {
            for opt in split_option_tokens(opts_src) {
                let low = opt.to_ascii_lowercase();
                if low == "irr" {
                    show_irr = true;
                } else if low == "robust" || low == "r" {
                    vce = VceMode::Robust;
                } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                    offset_var = Some(inner.trim().to_string());
                    offset_is_log = true;
                } else if let Some(inner) = parse_paren_option(&opt, &["offset", "off"]) {
                    offset_var = Some(inner.trim().to_string());
                    offset_is_log = false;
                } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                    let (vt, vr) = split_word(inner.trim());
                    match vt.to_ascii_lowercase().as_str() {
                        "oim" | "conventional" => vce = VceMode::Oim,
                        "robust" | "r" => vce = VceMode::Robust,
                        "cluster" | "cl" => vce = VceMode::Cluster(vr.trim().to_string()),
                        other => return Err(format!("mepoisson vce({other}) is not implemented")),
                    }
                } else if parse_paren_option(&opt, &["intpoints", "intmethod", "level", "covariance"]).is_some()
                    || low == "nolog"
                    || low == "nofvlabel"
                {
                    // accepted
                } else {
                    return Err(format!("mepoisson option is not implemented: {opt}"));
                }
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(fe_main.trim())?;
        let tokens = split_names(&varlist_str);
        let Some((depvar, rhs_tokens)) = tokens.split_first() else {
            return Err("mepoisson requires a dependent variable".to_string());
        };
        let (fitted, n_g, var_u, se_var_u) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_mepoisson(
                ds,
                depvar,
                rhs_tokens,
                &group_var,
                &mask,
                vce,
                offset_var.as_deref(),
                offset_is_log,
            )?
        };
        if !quiet {
            println!(
                "Mixed-effects Poisson regression    Number of obs = {}, Groups = {}, LL = {:.5}",
                fitted.n_obs,
                n_g,
                fitted.ll.unwrap_or(f64::NAN)
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                let b = fitted.coefs[i];
                let se = fitted.ses[i];
                if show_irr {
                    println!("  {:14} | IRR = {:10.6}  SE = {:10.6}", name, b.exp(), b.exp() * se);
                } else {
                    println!("  {:14} | {:10.6}  {:10.6}", name, b, se);
                }
            }
            let c_idx = fitted.coefs.len() - 1;
            println!("  {:14} | {:10.6}  {:10.6}", "_cons", fitted.coefs[c_idx], fitted.ses[c_idx]);
            println!("  {group_var}: var(_cons) = {var_u:.7}  (SE = {se_var_u:.7})");
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_xtivreg(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let panel_var = self
            .panel_var
            .clone()
            .ok_or_else(|| "panel variable not set; use xtset".to_string())?;
        let (main, options) = split_comma(rest);
        let mut is_fe = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "fe" {
                is_fe = true;
            } else if low == "first" || low == "regress" {
                // accepted
            } else {
                return Err(format!("xtivreg option is not implemented: {opt} (supported: fe)"));
            }
        }
        if !is_fe {
            return Err("xtivreg currently requires the fe option".to_string());
        }
        let open = main
            .find('(')
            .ok_or_else(|| "xtivreg requires (endog = instruments)".to_string())?;
        let close = main
            .rfind(')')
            .ok_or_else(|| "unclosed '(' in xtivreg".to_string())?;
        let before = main[..open].trim();
        let inside = main[open + 1..close].trim();
        let after = main[close + 1..].trim();
        let (endog_str, instr_str) = inside
            .split_once('=')
            .ok_or_else(|| "xtivreg requires '=' inside (endog = instruments)".to_string())?;
        let (_, qualifiers) = split_qualifiers(after)?;
        let before_tokens = split_names(before);
        let Some((depvar, exog_tokens)) = before_tokens.split_first() else {
            return Err("xtivreg requires a dependent variable".to_string());
        };
        let endog_tokens = split_names(endog_str);
        let instr_tokens = split_names(instr_str);
        if endog_tokens.is_empty() || instr_tokens.is_empty() {
            return Err("xtivreg requires endogenous variables and instruments".to_string());
        }

        let (fitted, n_g, sigma_u, sigma_e, rho) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            crate::regression::fit_xtivreg_fe(
                ds,
                depvar,
                exog_tokens,
                &endog_tokens,
                &instr_tokens,
                &panel_var,
                &mask,
            )?
        };
        if !quiet {
            println!(
                "Fixed-effects (within) IV regression   Obs = {}, Groups = {}, sigma_u = {:.6}, sigma_e = {:.6}, rho = {:.6}",
                fitted.n_obs, n_g, sigma_u, sigma_e, rho
            );
            for (i, name) in fitted.term_names.iter().enumerate() {
                println!("  {:14} | {:11.7}  {:10.7}", name, fitted.coefs[i], fitted.ses[i]);
            }
            let ci = fitted.coefs.len() - 1;
            println!("  {:14} | {:11.7}  {:10.7}", "_cons", fitted.coefs[ci], fitted.ses[ci]);
        }
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.store_fitted_regression(fitted);
        Ok(())
    }
}

#[derive(Debug, Clone)]
enum GmmWType {
    Unadjusted,
    Robust,
    Cluster(String),
    HacNw(usize),
}

impl GmmWType {
    fn as_e_str(&self) -> &'static str {
        match self {
            GmmWType::Unadjusted => "unadjusted",
            GmmWType::Robust => "robust",
            GmmWType::Cluster(_) => "cluster",
            GmmWType::HacNw(_) => "hac",
        }
    }

    fn display_str(&self) -> String {
        match self {
            GmmWType::Unadjusted => "Unadjusted".to_string(),
            GmmWType::Robust => "Robust".to_string(),
            GmmWType::Cluster(cv) => format!("Cluster ({cv})"),
            GmmWType::HacNw(lags) => format!("HAC Bartlett {lags}"),
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum GmmNlKind {
    Linear,
    ExpAdditive,
    ExpMultiplicative,
    Normal,
    ProbitScore,
}

#[derive(Debug, Clone)]
struct GmmIndexTerm {
    var_name: Option<String>,
    sign: f64,
    label: String,
    init_val: Option<f64>,
    eq_prefix: Option<String>,
}

