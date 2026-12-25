use super::*;

impl Interpreter {

    pub(super) fn exec_margins(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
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
        let mut atmeans = false;
        let mut custom_expr: Option<String> = None;
        let mut post_results = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["dydx"]) {
                let t = inner.trim();
                if t == "*" || t.eq_ignore_ascii_case("_all") {
                    // Collect all unique base variable names from the model
                    let mut vars = Vec::new();
                    for name in &reg.term_names {
                        for part in name.split('#') {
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
                // Parse e.g. `collgrad=(0 1)` or `race=(1 2 3)` or `x=5`
                let s = inner.trim();
                if let Some(eq_pos) = s.find('=') {
                    let vname = s[..eq_pos].trim().to_string();
                    let rhs = s[eq_pos + 1..].trim().trim_start_matches('(').trim_end_matches(')');
                    let vals: Vec<f64> = rhs
                        .split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect();
                    if !vals.is_empty() {
                        at_specs.push((vname, vals));
                    }
                }
            } else if let Some(inner) =
                parse_paren_option(&opt, &["expression", "exp", "expr"])
            {
                let e = inner.trim();
                if !e.is_empty() {
                    custom_expr = Some(e.to_string());
                }
            } else if opt.eq_ignore_ascii_case("atmeans") {
                atmeans = true;
            } else if opt.eq_ignore_ascii_case("post") {
                post_results = true;
            } else if parse_paren_option(&opt, &["saving", "predict", "level"]).is_some()
                || opt.eq_ignore_ascii_case("nose")
                || opt.eq_ignore_ascii_case("nofvlabel")
            {
                // accepted options
            } else {
                return Err(format!("margins option is not implemented: {opt}"));
            }
        }

        let est_rows: Vec<usize> = reg
            .sample_mask
            .iter()
            .enumerate()
            .filter_map(|(i, &sel)| if sel { Some(i) } else { None })
            .collect();
        if est_rows.is_empty() {
            return Err("margins: estimation sample is empty".to_string());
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

        // Helper: average predicted value across est_rows with given coef vector & column overrides
        let avg_pred = |coefs: &[f64], overrides: &[(usize, f64)]| -> f64 {
            let mut sum = 0.0;
            let mut count = 0usize;
            for &row_idx in &est_rows {
                let mut row = dataset.rows[row_idx].clone();
                for &(c, val) in overrides {
                    row[c] = Cell::Number(val);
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
                let pred = eval_mu(eta);
                sum += pred;
                count += 1;
            }
            if count > 0 { sum / (count as f64) } else { f64::NAN }
        };

        let delta_se = |f: &dyn Fn(&[f64]) -> f64| -> f64 {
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
            var.max(0.0).sqrt()
        };

        let mut labels: Vec<String> = Vec::new();
        let mut estimates: Vec<f64> = Vec::new();
        let mut ses: Vec<f64> = Vec::new();

        if let Some(dvars) = dydx_vars {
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
                let (vname, vals) = &at_specs[0];
                let col = dataset.column_index(vname)?;
                vals.iter()
                    .map(|&v| vec![(col, v, format!("{vname}={v}"))])
                    .collect()
            };
            for dv in &dvars {
                let dcol = dataset.column_index(dv)?;
                // Check if dv entered the model as an explicit factor variable (e.g. `1.SEX`, `1.HSCORE`..`12.HSCORE`)
                let mut factor_levels: Vec<(usize, String, f64)> = Vec::new();
                for (j, tname) in reg.term_names.iter().enumerate() {
                    if !tname.contains('#') {
                        if let Some((lvl_str, vbase)) = tname.rsplit_once('.') {
                            if vbase.eq_ignore_ascii_case(dv) {
                                if let Ok(lv) = lvl_str.parse::<f64>() {
                                    factor_levels.push((j, tname.clone(), lv));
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
                                if atmeans && base_overrides.is_empty() {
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
                            let lbl = if at_point.is_empty() {
                                tname.clone()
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
                        if atmeans && base_overrides.is_empty() {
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
                            let Some(x0) = dataset.rows[row_idx][dcol].as_number() else {
                                continue;
                            };
                            let h = 1e-4 * x0.abs().max(1.0);
                            let eval_at = |x_val: f64| -> Option<f64> {
                                let mut row = dataset.rows[row_idx].clone();
                                for &(c, val) in &base_overrides {
                                    row[c] = Cell::Number(val);
                                }
                                row[dcol] = Cell::Number(x_val);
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
        } else {
            // Predictive margins: `margins [varlist] [, at(...)]` (supports interaction terms like `Explain#Crime`)
            let mut mvars: Vec<String> = Vec::new();
            for tok in split_names(main.trim()) {
                for part in tok.split('#') {
                    let cleaned = part.trim();
                    if cleaned.is_empty() {
                        continue;
                    }
                    let var = if let Some((_, rhs)) = cleaned.split_once('.') {
                        rhs.trim()
                    } else {
                        cleaned
                    };
                    if !var.is_empty() && !mvars.iter().any(|v| v.eq_ignore_ascii_case(var)) {
                        mvars.push(var.to_string());
                    }
                }
            }
            let mut grids: Vec<Vec<(usize, f64, String)>> = vec![Vec::new()];
            for mv in &mvars {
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
                let mut next = Vec::new();
                for g in &grids {
                    for &lv in &levels {
                        let mut c = g.clone();
                        c.push((col, lv, format!("{lv}.{mv}")));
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
            for pt in &grids {
                let overrides: Vec<(usize, f64)> = pt.iter().map(|&(c, v, _)| (c, v)).collect();
                let pred_fn = |coefs: &[f64]| avg_pred(coefs, &overrides);
                let est = pred_fn(&reg.coefs);
                let se = delta_se(&pred_fn);
                let lbl = if pt.is_empty() {
                    "_cons".to_string()
                } else {
                    pt.iter().map(|(_, _, s)| s.as_str()).collect::<Vec<_>>().join("#")
                };
                labels.push(lbl);
                estimates.push(est);
                ses.push(se);
            }
        }

        // Store r(b), r(V), and r(table) matrices
        let m_len = estimates.len();
        let mut r_b = StataMatrix::filled(1, m_len, 0.0);
        r_b.data = estimates.clone();
        r_b.col_names = labels.clone();
        r_b.row_names = vec!["y1".to_string()];
        let mut v_data = vec![0.0; m_len * m_len];
        for i in 0..m_len {
            v_data[i * m_len + i] = ses[i] * ses[i];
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
        let crit = 1.959_963_984_540_054;
        for i in 0..m_len {
            let b = estimates[i];
            let se = ses[i];
            let z = if se > 0.0 { b / se } else { f64::NAN };
            let pv = if z.is_finite() {
                2.0 * (1.0 - normal_cdf(z.abs()))
            } else {
                f64::NAN
            };
            r_table.data[i] = b;
            r_table.data[m_len + i] = se;
            r_table.data[2 * m_len + i] = z;
            r_table.data[3 * m_len + i] = pv;
            r_table.data[4 * m_len + i] = b - crit * se;
            r_table.data[5 * m_len + i] = b + crit * se;
            r_table.data[6 * m_len + i] = f64::NAN;
            r_table.data[7 * m_len + i] = crit;
            r_table.data[8 * m_len + i] = 0.0;
        }
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(est_rows.len() as f64));
        self.r_matrices.clear();
        self.r_matrices.insert("b".to_string(), r_b.clone());
        self.r_matrices.insert("V".to_string(), r_v.clone());
        self.r_matrices.insert("table".to_string(), r_table);
        if post_results {
            self.e_results
                .insert("cmd".to_string(), Cell::String("margins".to_string()));
            self.e_results
                .insert("N".to_string(), Cell::Number(est_rows.len() as f64));
            self.e_matrices.insert("b".to_string(), r_b);
            self.e_matrices.insert("V".to_string(), r_v);
        }

        if !quiet {
            println!("Predictive/Average margins   Number of obs = {}", est_rows.len());
            for ((lbl, &est), &se) in labels.iter().zip(&estimates).zip(&ses) {
                let z = if se > 0.0 { est / se } else { 0.0 };
                println!("{lbl:>20} | {est:>11.6} {se:>10.6} {z:>7.2}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_estat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        // Estimators that register `e(estat_cmd)` own their `estat` subcommands.
        if let Some(Cell::String(cmd)) = self.e_results.get("estat_cmd") {
            let cmd = cmd.trim().to_string();
            if !cmd.is_empty() {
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
            "hettest" => {}
            "vif" => return self.exec_estat_vif(quiet),
            "dwatson" | "dwat" => return self.exec_estat_dwatson(quiet),
            "bgodfrey" | "bgod" => return self.exec_estat_bgodfrey(&full_after, quiet),
            "durbinalt" | "durbina" | "durbin" => return self.exec_estat_durbina(&full_after, quiet),
            "gof" => return self.exec_estat_gof(quiet),
            "icc" => return self.exec_estat_icc(quiet),
            "phtest" | "pht" => return self.exec_estat_phtest(&full_after, quiet),
            other => return Err(format!("estat {other} is not implemented")),
        }
        let mut opts = ParsedOptions::parse("estat hettest", opts_part);
        let use_rhs = opts.flag(&["rhs"]);
        let use_iid = opts.flag(&["iid"]);
        let use_normal = opts.flag(&["normal"]);
        if use_iid && use_normal {
            return Err(rc_err(198, "options iid and normal may not be combined"));
        }
        opts.finish()?;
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
            Some(expand_varlist_columns(dataset, explicit_vars)?)
        } else {
            None
        };
        let mut z_rows: Vec<Vec<f64>> = Vec::new();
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
                let mut design = Vec::with_capacity(zv.len() + 1);
                design.push(1.0);
                design.extend(zv);
                z_rows.push(design);
                e2.push(res * res);
            }
        }
        let n = e2.len() as f64;
        if n < 3.0 || z_rows.is_empty() || z_rows[0].len() < 2 {
            return Err("insufficient observations for estat hettest".to_string());
        }
        let (beta, _, rank) = crate::regression::solve_ols_qr(z_rows.clone(), e2.clone());
        let df = rank.saturating_sub(1);
        if df == 0 {
            return Err(rc_err(
                498,
                "insufficient variation in regressors for estat hettest",
            ));
        }
        let e2_mean = e2.iter().sum::<f64>() / n;
        let tss: f64 = e2.iter().map(|&v| (v - e2_mean) * (v - e2_mean)).sum();
        let mut rss = 0.0;
        for (row, &yi) in z_rows.iter().zip(&e2) {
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
        } else {
            let s2 = e2_mean;
            if s2 > 0.0 {
                mss / (2.0 * s2 * s2)
            } else {
                0.0
            }
        };
        let p_val = chi2_sf(chi2, df as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Breusch-Pagan/Cook-Weisberg test: chi2({df}) = {chi2:.4}, Prob > chi2 = {p_val:.4}");
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_estat_vif(&mut self, quiet: bool) -> Result<(), String> {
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
        if n <= p {
            return Err("insufficient observations for estat vif".to_string());
        }
        // Standardize each non-constant active column and invert the correlation matrix
        let mut active: Vec<usize> = Vec::new();
        let mut z_cols: Vec<Vec<f64>> = Vec::new();
        for j in 0..p {
            let mean = x_cols[j].iter().sum::<f64>() / (n as f64);
            let ss: f64 = x_cols[j].iter().map(|&v| (v - mean).powi(2)).sum();
            if ss > 1e-18 {
                let sd = ss.sqrt();
                active.push(j);
                z_cols.push(x_cols[j].iter().map(|&v| (v - mean) / sd).collect());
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
            .map(|(a, &j)| (reg.term_names[j].clone(), inv_corr[a][a]))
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
            for (name, vif) in &vifs {
                println!("{name:>12} | {:>9.2}   {:>8.6}", vif, 1.0 / vif);
            }
            let mean_vif: f64 = vifs.iter().map(|(_, v)| *v).sum::<f64>() / (vifs.len() as f64);
            println!("    Mean VIF | {:>9.2}", mean_vif);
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
            println!("Durbin-Watson d-statistic({}, {}) = {:.7}", reg.rank, n, dw);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_estat_bgodfrey(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lag_order: usize = 1;
        let mut nomiss0 = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let first = inner.split_whitespace().next().unwrap_or("1");
                lag_order = first
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?
                    .max(1);
            } else if opt.eq_ignore_ascii_case("nomiss0") {
                nomiss0 = true;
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
            let mut xrow = Vec::with_capacity(k_x + lag_order);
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
        let start_t = if nomiss0 { lag_order } else { 0 };
        let n_aux = n.saturating_sub(start_t);
        let k_aux = k_x + lag_order;
        if n_aux <= k_aux {
            return Err("insufficient observations for estat bgodfrey".to_string());
        }
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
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
        let chi2 = (n_aux as f64) * r2_aux;
        let p_val = chi2_sf(chi2, lag_order as f64);

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results
            .insert("df".to_string(), Cell::Number(lag_order as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results
            .insert("lags".to_string(), Cell::Number(lag_order as f64));
        let make_1x1 = |v: f64| vec_to_row_matrix(&[v], &["c1".to_string()]);
        self.r_matrices.insert("chi2".to_string(), make_1x1(chi2));
        self.r_matrices
            .insert("df".to_string(), make_1x1(lag_order as f64));
        self.r_matrices.insert("p".to_string(), make_1x1(p_val));
        self.r_matrices
            .insert("lags".to_string(), make_1x1(lag_order as f64));
        if !quiet {
            println!(
                "Breusch-Godfrey LM test for autocorrelation: lags({lag_order}) chi2 = {chi2:.3}, Prob > chi2 = {p_val:.4}"
            );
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
        // Compute full multivariate quadratic form chi2 = (b - B)' (V_b - V_B)^(-1) (b - B),
        // falling back to diagonal sum only if V_diff is singular.
        let chi2 = if let Ok(vdiff_inv) = invert_matrix(&vdiff) {
            let mut quad = 0.0;
            for a in 0..k {
                for b in 0..k {
                    quad += diff[a] * vdiff_inv[a][b] * diff[b];
                }
            }
            quad.max(0.0)
        } else {
            let mut quad = 0.0;
            for a in 0..k {
                if vdiff[a][a] > 1e-14 {
                    quad += (diff[a] * diff[a]) / vdiff[a][a];
                }
            }
            quad
        };
        let p_val = chi2_sf(chi2, k as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(k as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("Hausman test ({} vs {}): chi2({k}) = {chi2:.4}, Prob > chi2 = {p_val:.4}", names[0], names[1]);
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
        let mut level = 95.0_f64;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("post") {
                post = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(95.0);
            } else {
                return Err(format!("nlcom option is not implemented: {opt}"));
            }
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names = reg.param_names();
        let p = param_names.len();

        // Parse one or more `(name: expr)` or `(expr)` or bare `name: expr`
        let raw_items: Vec<String> = if main.trim().starts_with('(') {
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

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(reg.n_obs as f64));
        self.r_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
        self.r_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));

        let alpha = 1.0 - level / 100.0;
        let crit = normal_inv_cdf(1.0 - alpha / 2.0);
        if !quiet {
            for i in 0..q {
                let z = if se_g[i] > 0.0 { g_vals[i] / se_g[i] } else { f64::NAN };
                let pv = if z.is_finite() { 2.0 * (1.0 - normal_cdf(z.abs())) } else { f64::NAN };
                println!(
                    "{:>14} | {:>11.6} {:>10.6} {:>7.2} {:>7.4} [{:.6}, {:.6}]",
                    names[i],
                    g_vals[i],
                    se_g[i],
                    z,
                    pv,
                    g_vals[i] - crit * se_g[i],
                    g_vals[i] + crit * se_g[i]
                );
            }
        }
        if post {
            self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&g_vals, &names));
            self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_g, &names));
            let mut bm = HashMap::new();
            let mut sm = HashMap::new();
            for i in 0..q {
                bm.insert(names[i].clone(), g_vals[i]);
                sm.insert(names[i].clone(), se_g[i]);
            }
            self.b_coefs = Some(bm);
            self.se_coefs = Some(sm);
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    /// Stata `[R] contrast`: joint Wald F / chi2 tests of factor terms and interactions
    /// (e.g., `contrast Explain`, `contrast Explain#Crime`).
    pub(super) fn exec_contrast(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let specs = split_names(main.trim());
        if specs.is_empty() {
            return Err(rc_err(198, "contrast requires at least one factor specification"));
        }
        let reg = self.active_regression_or_eclass()?;
        let pnames = reg.param_names();
        let p = pnames.len();
        let mut matched_indices: Vec<usize> = Vec::new();
        for spec in &specs {
            let want_parts: Vec<String> = spec
                .split('#')
                .map(|part| {
                    let t = part.trim();
                    let stripped = if let Some((_, rhs)) = t.split_once('.') {
                        rhs.trim()
                    } else {
                        t
                    };
                    stripped.to_ascii_lowercase()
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
                        let stripped = if let Some((_, rhs)) = t.split_once('.') {
                            rhs.trim()
                        } else {
                            t
                        };
                        stripped.to_ascii_lowercase()
                    })
                    .filter(|s| !s.is_empty())
                    .collect();
                if term_parts == want_parts && !matched_indices.contains(&idx) {
                    matched_indices.push(idx);
                }
            }
        }
        if matched_indices.is_empty() {
            return Err(rc_err(
                111,
                format!("contrast: no matching terms for '{}'", main.trim()),
            ));
        }
        let q = matched_indices.len();
        let mut r_mat = vec![vec![0.0; p]; q];
        for (row, &col) in matched_indices.iter().enumerate() {
            r_mat[row][col] = 1.0;
        }
        let q_vec = vec![0.0; q];
        let res = compute_wald_test(&reg, &r_mat, &q_vec)?;
        self.r_results.clear();
        self.r_results
            .insert("df".to_string(), Cell::Number(res.df as f64));
        if res.is_f {
            self.r_results
                .insert("F".to_string(), Cell::Number(res.stat));
            if let Some(dfr) = res.df_r {
                self.r_results
                    .insert("df_r".to_string(), Cell::Number(dfr as f64));
            }
            self.r_results
                .insert("p".to_string(), Cell::Number(res.p_value));
            if !quiet {
                println!(
                    "Contrasts of marginal linear predictions ({}): F({}, {}) = {:.4}, Prob > F = {:.4}",
                    main.trim(),
                    res.df,
                    res.df_r.unwrap_or(0),
                    res.stat,
                    res.p_value
                );
            }
        } else {
            self.r_results
                .insert("chi2".to_string(), Cell::Number(res.stat));
            self.r_results
                .insert("p".to_string(), Cell::Number(res.p_value));
            if !quiet {
                println!(
                    "Contrasts of marginal linear predictions ({}): chi2({}) = {:.4}, Prob > chi2 = {:.4}",
                    main.trim(),
                    res.df,
                    res.stat,
                    res.p_value
                );
            }
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_testnl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _) = split_comma(rest);
        let reg = self.active_regression_or_eclass()?;
        let param_names = reg.param_names();
        let p = param_names.len();
        let raw_items: Vec<String> = if main.trim().starts_with('(') {
            split_parenthesized_exprs(main.trim())?
        } else {
            vec![main.trim().to_string()]
        };
        let mut diff_exprs = Vec::new();
        for item in raw_items {
            if let Some(eq_pos) = find_top_level_char(&item, '=') {
                let lhs = item[..eq_pos].trim();
                let rhs = item[eq_pos + 1..].trim();
                diff_exprs.push(format!("({lhs}) - ({rhs})"));
            } else {
                return Err(format!("testnl hypothesis requires '=': {item}"));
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
        let v_inv = invert_matrix(&v_g)?;
        let mut chi2 = 0.0;
        for i in 0..q {
            for k in 0..q {
                chi2 += g_vals[i] * v_inv[i][k] * g_vals[k];
            }
        }
        let chi2 = chi2.max(0.0);
        let p_val = chi2_sf(chi2, q as f64);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(q as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        if !quiet {
            println!("  chi2({q}) = {chi2:.4},  Prob > chi2 = {p_val:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_lincom(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = 95.0_f64;
        let mut eform = false;
        for opt in split_option_tokens(options) {
            if matches!(
                opt.to_ascii_lowercase().as_str(),
                "or" | "eform" | "hr" | "irr" | "rrr" | "shr"
            ) {
                eform = true;
            } else if opt.eq_ignore_ascii_case("coef") {
                eform = false;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                level = inner
                    .parse::<f64>()
                    .map_err(|_| format!("invalid level({inner})"))?;
            } else {
                return Err(format!("lincom option is not implemented: {opt}"));
            }
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names = reg.param_names();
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
            println!(
                "  (1) {} = {:.6} (SE = {:.6}, p = {:.4}, [{:.6}, {:.6}])",
                main.trim(),
                res.estimate,
                res.se,
                res.p_value,
                res.lb,
                res.ub
            );
        }
        Ok(())
    }

    pub(super) fn exec_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let trimmed = main.trim();
        if trimmed.is_empty() {
            return Err("test requires a hypothesis specification".to_string());
        }
        let reg = self.active_regression_or_eclass()?;
        let param_names = reg.param_names();
        let p = param_names.len();

        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        let mut q_vec: Vec<f64> = Vec::new();

        // Parse either parenthesized constraints `(lhs = rhs) (lhs = rhs)`, a single `lhs = rhs`, or a varlist `x1 x2`.
        if trimmed.starts_with('(') {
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
                let (row, q) = parse_test_equation(&inner, &param_names)?;
                r_mat.push(row);
                q_vec.push(q);
            }
        } else if trimmed.starts_with('[') && trimmed.ends_with(']') {
            // Equation-level joint Wald test: `test [#1]` or `test [eqname]`
            let inner = trimmed[1..trimmed.len() - 1].trim();
            let target_eq: Option<String> = if let Some(num_str) = inner.strip_prefix('#') {
                let eq_idx = num_str.trim().parse::<usize>().unwrap_or(1);
                let mut seen: Vec<String> = Vec::new();
                for nm in &param_names {
                    let eq = nm.split_once(':').map(|(e, _)| e.to_string()).unwrap_or_default();
                    if !seen.contains(&eq) {
                        seen.push(eq);
                    }
                }
                seen.get(eq_idx.saturating_sub(1)).cloned()
            } else {
                Some(inner.to_string())
            };
            for (idx, nm) in param_names.iter().enumerate() {
                let (eq, bare) = nm.split_once(':').unwrap_or(("", nm.as_str()));
                if bare == "_cons" {
                    continue;
                }
                if target_eq.as_deref().is_none_or(|te| te.is_empty() || te == eq) {
                    let mut row = vec![0.0; p];
                    row[idx] = 1.0;
                    r_mat.push(row);
                    q_vec.push(0.0);
                }
            }
        } else if trimmed.contains('=') {
            let (row, q) = parse_test_equation(trimmed, &param_names)?;
            r_mat.push(row);
            q_vec.push(q);
        } else {
            for tok in split_names(trimmed) {
                let idx = find_param_index(&param_names, &tok)?;
                let mut row = vec![0.0; p];
                row[idx] = 1.0;
                r_mat.push(row);
                q_vec.push(0.0);
            }
        }

        // Drop constraints on omitted/collinear parameters (zero variance in R V R')
        let mut kept_r: Vec<Vec<f64>> = Vec::with_capacity(r_mat.len());
        let mut kept_q: Vec<f64> = Vec::with_capacity(q_vec.len());
        for (row, q) in r_mat.into_iter().zip(q_vec) {
            let mut quad = 0.0;
            for i in 0..p {
                if row[i] == 0.0 {
                    continue;
                }
                for j in 0..p {
                    if row[j] == 0.0 {
                        continue;
                    }
                    quad += row[i] * reg.vcov[i][j] * row[j];
                }
            }
            if quad > 1e-30 {
                kept_r.push(row);
                kept_q.push(q);
            }
        }
        if kept_r.is_empty() {
            return Err("all constraints dropped in test".to_string());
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
                println!(
                    "  F({}, {}) = {:.4}, Prob > F = {:.4}",
                    res.df,
                    res.df_r.unwrap_or(0),
                    res.stat,
                    res.p_value
                );
            }
        } else {
            r_map.insert("chi2".to_string(), Cell::Number(res.stat));
            if !quiet {
                println!(
                    "  chi2({}) = {:.4}, Prob > chi2 = {:.4}",
                    res.df, res.stat, res.p_value
                );
            }
        }
        self.r_results = r_map;
        Ok(())
    }

    pub(super) fn exec_estat_durbina(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, options) = split_comma(rest);
        let mut lag_order: usize = 1;
        let mut nomiss0 = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let first = inner.split_whitespace().next().unwrap_or("1");
                lag_order = first
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?
                    .max(1);
            } else if opt.eq_ignore_ascii_case("nomiss0") {
                nomiss0 = true;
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
            let mut xrow = Vec::with_capacity(k_x + lag_order);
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
        let k_aux = k_x + lag_order;
        let start_t = if nomiss0 { lag_order } else { 0 };
        let n_eff = n_all.saturating_sub(start_t);
        if n_eff <= k_aux {
            return Err("insufficient observations for estat durbinalt".to_string());
        }
        let e: Vec<f64> = obs.iter().map(|o| o.1).collect();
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
        let s2 = rss_aux / ((n_eff - k_aux) as f64);
        // Wald chi2 test of H0: gamma_1 = ... = gamma_p = 0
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
        let pval = chi2_sf(chi2, lag_order as f64);
        if !quiet {
            println!("Durbin's alternative test for autocorrelation");
            println!("  lags({lag_order}): chi2({lag_order}) = {chi2:.3}, Prob > chi2 = {pval:.4}");
        }
        let mut r_map = HashMap::new();
        r_map.insert("chi2".to_string(), Cell::Number(chi2));
        r_map.insert("df".to_string(), Cell::Number(lag_order as f64));
        r_map.insert("p".to_string(), Cell::Number(pval));
        self.r_results = r_map;
        Ok(())
    }

    pub(super) fn exec_estat_gof(&mut self, quiet: bool) -> Result<(), String> {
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
                    println!("Goodness-of-fit test after binary model");
                    println!("  Number of observations       = {n_obs}");
                    println!("  Number of covariate patterns = {m}");
                    println!("  Pearson chi2({df})            = {chi2:.2}");
                    println!("  Prob > chi2                  = {pval:.4}");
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
                let df = n_obs.saturating_sub(reg.coefs.len());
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
                    println!("  Deviance goodness-of-fit = {dev:.3}");
                    println!("  Prob > chi2({df})        = {p_d:.4}");
                    println!("  Pearson goodness-of-fit  = {pearson:.2}");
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

    pub(super) fn exec_predict(&mut self, rest: &str) -> Result<(), String> {
        if let Some(Cell::String(pred_prog)) = self.e_results.get("predict").cloned() {
            let pred_prog = pred_prog.trim().to_string();
            if !pred_prog.is_empty() {
                let cmd = format!("{pred_prog} {rest}");
                self.exec_command_line(&cmd, self.options.quiet)?;
                return Ok(());
            }
        }
        if let Some(Cell::String(cmd)) = self.e_results.get("cmd") {
            if cmd == "factor" {
                return self.exec_predict_factor(rest);
            }
        }
        let (main, options) = split_comma(rest);
        let mut mode: Option<&str> = None;
        let mut outcome_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("xb") {
                mode = Some("xb");
            } else if opt.eq_ignore_ascii_case("pr")
                || opt.eq_ignore_ascii_case("p")
                || opt.eq_ignore_ascii_case("n")
                || opt.eq_ignore_ascii_case("ir")
            {
                mode = Some("pr");
            } else if let Some(inner) = parse_paren_option(&opt, &["outcome", "o"]) {
                outcome_opt = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| format!("invalid outcome({inner})"))?,
                );
                mode = Some("pr");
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
                mode = Some("u");
            } else if opt.eq_ignore_ascii_case("stdp") {
                mode = Some("stdp");
            } else if opt.eq_ignore_ascii_case("stdf") {
                mode = Some("stdf");
            } else if opt.eq_ignore_ascii_case("score") || opt.eq_ignore_ascii_case("scores") {
                mode = Some("score");
            } else {
                return Err(format!("predict option is not implemented: {opt}"));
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
            return Err("predict requires a new variable name".to_string());
        }

        let mut fitted = self
            .last_regression
            .clone()
            .ok_or_else(|| "last estimates not found".to_string())?;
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
            for (idx, tname) in fitted.term_names.iter().enumerate() {
                if idx < fitted.terms.len() && crate::dataset::parse_ts_op(tname).is_none() {
                    if let Some(resolved) = resolve_term_by_name(ds, tname) {
                        fitted.terms[idx] = resolved;
                    }
                }
            }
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
        let effective_mode = mode.unwrap_or(match fitted.kind {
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
        });

        let values = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut vals = Vec::with_capacity(dataset.row_count());
            if matches!(effective_mode, "e" | "u" | "ue" | "xbu") {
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
            } else {
                for (row_idx, &selected) in mask.iter().enumerate() {
                    if !selected {
                        vals.push(Cell::Missing);
                        continue;
                    }
                    let pred = match effective_mode {
                        "residuals" => fitted.predict_residual(dataset, row_idx),
                        "stdp" => fitted.predict_stdp(dataset, row_idx),
                        "stdf" => fitted
                            .predict_stdp(dataset, row_idx)
                            .map(|sp| (fitted.rmse * fitted.rmse + sp * sp).sqrt()),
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
                        "pr" => {
                            if let Some(oc) = outcome_opt {
                                match fitted.kind {
                                    ModelKind::Ologit | ModelKind::Oprobit => {
                                        fitted.predict_ologit_prob(dataset, row_idx, oc)
                                    }
                                    ModelKind::Mlogit => fitted.predict_mlogit_prob(dataset, row_idx, oc),
                                    _ => fitted.predict_pr(dataset, row_idx),
                                }
                            } else {
                                fitted.predict_pr(dataset, row_idx)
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
        self.dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?
            .add_variable(newvar, storage_type, values)
    }

    pub(super) fn exec_estimates(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        let sub = sub_raw.trim_end_matches(',');
        match sub.to_ascii_lowercase().as_str() {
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
                self.stored_estimates.clear();
                self.stored_eclass.clear();
                self.last_regression = None;
                self.e_results.clear();
                self.e_matrices.clear();
                self.b_coefs = None;
                self.se_coefs = None;
                Ok(())
            }
            "table" | "tab" => {
                let (main, _options) = split_comma(after.trim());
                let names: Vec<String> = if main.trim().is_empty() {
                    self.stored_estimates.keys().cloned().collect()
                } else {
                    split_names(main.trim())
                };
                let mut regs: Vec<(String, FittedRegression)> = Vec::new();
                for name in &names {
                    if name == "." {
                        if let Some(reg) = &self.last_regression {
                            regs.push(("active".to_string(), reg.clone()));
                        }
                    } else if let Some(reg) = self.stored_estimates.get(name) {
                        regs.push((name.clone(), reg.clone()));
                    } else {
                        return Err(format!("estimation result {name} not found"));
                    }
                }
                if !quiet && !regs.is_empty() {
                    let mut all_vars: Vec<String> = Vec::new();
                    for (_, reg) in &regs {
                        for p in reg.param_names() {
                            if !all_vars.contains(&p) {
                                all_vars.push(p);
                            }
                        }
                    }
                    print!("{:>16} |", "Variable");
                    for (name, _) in &regs {
                        print!(" {:>12}", name);
                    }
                    println!();
                    for v in &all_vars {
                        print!("{:>16} |", v);
                        for (_, reg) in &regs {
                            let pnames = reg.param_names();
                            if let Some(pos) = pnames.iter().position(|n| n == v) {
                                print!(" {:>12.6}", reg.coefs[pos]);
                            } else {
                                print!(" {:>12}", "");
                            }
                        }
                        println!();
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
                    println!("Stored estimates: {joined}");
                }
                Ok(())
            }
            "replay" | "rep" | "repl" | "repla" => {
                let (main, _options) = split_comma(after.trim());
                let names = split_names(main.trim());
                let replay_one = |reg: &crate::regression::FittedRegression, label: Option<&str>, level: f64| {
                    if let Some(lbl) = label {
                        println!("\nModel {lbl}");
                    }
                    let t_df = if reg.df_r > 0 && reg.f_stat.is_some() {
                        Some(reg.df_r as f64)
                    } else {
                        None
                    };
                    print_coef_table(reg, &reg.depvar_name, t_df, None, level);
                };
                if names.is_empty() {
                    if let Some(reg) = self.last_regression.as_ref() {
                        if !quiet {
                            replay_one(reg, None, self.level);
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
                                    replay_one(reg, None, self.level);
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
        StoredEclass {
            e_results: self.e_results.clone(),
            e_matrices: self.e_matrices.clone(),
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
