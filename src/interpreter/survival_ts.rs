use super::*;

impl Interpreter {

    pub(super) fn exec_stset(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut fail_var: Option<String> = None;
        let mut fail_vals: Option<Vec<f64>> = None;
        let mut enter_var: Option<String> = None;
        let mut origin_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["failure", "fail", "f"]) {
                if let Some((v, rhs)) = inner.split_once("==") {
                    fail_var = Some(v.trim().to_string());
                    let vals: Vec<f64> = rhs
                        .split_whitespace()
                        .filter_map(|t| t.parse::<f64>().ok())
                        .collect();
                    fail_vals = Some(vals);
                } else {
                    fail_var = Some(inner.trim().to_string());
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["enter", "time0"]) {
                enter_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["origin"]) {
                origin_var = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["id", "scale", "exit"]).is_some()
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else {
                return Err(format!("stset option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let timevar = var_str.trim();
        if timevar.is_empty() {
            return Err("stset requires a time variable".to_string());
        }
        let (st_col, d_col, t_col, t0_col, n_obs, n_fail, total_risk) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tv_idx = ds.column_index(timevar)?;
            let fv_idx = match &fail_var {
                Some(fv) => Some(ds.column_index(fv)?),
                None => None,
            };
            let ev_idx = match &enter_var {
                Some(ev) => Some(ds.column_index(ev)?),
                None => None,
            };
            let ov_idx = match &origin_var {
                Some(ov) => Some(ds.column_index(ov)?),
                None => None,
            };
            let n = ds.row_count();
            let mut st_vals = Vec::with_capacity(n);
            let mut d_vals = Vec::with_capacity(n);
            let mut t_vals = Vec::with_capacity(n);
            let mut t0_vals = Vec::with_capacity(n);
            let mut cnt_ok = 0usize;
            let mut cnt_fail = 0usize;
            let mut risk_sum = 0.0;
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let origin = ov_idx
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                let Some(raw_t) = row[tv_idx].as_number() else {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                };
                let t = raw_t - origin;
                let t0 = ev_idx
                    .and_then(|c| row[c].as_number())
                    .map(|v| v - origin)
                    .unwrap_or(0.0);
                if t <= t0 {
                    st_vals.push(Cell::Number(0.0));
                    d_vals.push(Cell::Missing);
                    t_vals.push(Cell::Missing);
                    t0_vals.push(Cell::Missing);
                    continue;
                }
                let failed = if let Some(fc) = fv_idx {
                    match row[fc].as_number() {
                        Some(v) => {
                            if let Some(ref targets) = fail_vals {
                                targets.iter().any(|&tv| (tv - v).abs() < 1e-9)
                            } else {
                                v != 0.0
                            }
                        }
                        None => false,
                    }
                } else {
                    true
                };
                cnt_ok += 1;
                if failed {
                    cnt_fail += 1;
                }
                risk_sum += t - t0;
                st_vals.push(Cell::Number(1.0));
                d_vals.push(Cell::Number(if failed { 1.0 } else { 0.0 }));
                t_vals.push(Cell::Number(t));
                t0_vals.push(Cell::Number(t0));
            }
            (st_vals, d_vals, t_vals, t0_vals, cnt_ok, cnt_fail, risk_sum)
        };
        let ds = self.dataset.as_mut().unwrap();
        for v in ["_st", "_d", "_t", "_t0"] {
            let _ = ds.drop_variable(v);
        }
        ds.add_variable("_st".to_string(), VariableType::Byte, st_col)?;
        ds.add_variable("_d".to_string(), VariableType::Byte, d_col)?;
        ds.add_variable("_t".to_string(), VariableType::Double, t_col)?;
        ds.add_variable("_t0".to_string(), VariableType::Double, t0_col)?;
        if !quiet {
            println!("stset: {n_obs} observations, {n_fail} failures, total time at risk = {total_risk:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_stcox(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut efron = false;
        let mut nohr = false;
        let mut vce = VceMode::Oim;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("efron") {
                efron = true;
            } else if opt.eq_ignore_ascii_case("breslow")
                || opt.eq_ignore_ascii_case("hr")
                || opt.eq_ignore_ascii_case("nolog")
                || opt.eq_ignore_ascii_case("noshow")
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("nohr") {
                nohr = true;
            } else if opt.eq_ignore_ascii_case("robust") || opt.eq_ignore_ascii_case("r") {
                vce = VceMode::Robust;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce = VceMode::Cluster(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let (vtype, vrest) = split_word(inner.trim());
                match vtype.to_ascii_lowercase().as_str() {
                    "oim" => vce = VceMode::Oim,
                    "robust" | "r" => vce = VceMode::Robust,
                    "cluster" | "cl" => {
                        let cvar = vrest.trim();
                        if cvar.is_empty() {
                            return Err("vce(cluster) requires a cluster variable name".to_string());
                        }
                        vce = VceMode::Cluster(cvar.to_string());
                    }
                    other => return Err(format!("vce({other}) is not implemented")),
                }
            } else if parse_paren_option(&opt, &["level", "l"]).is_some() {
                // level(#) is validated and applied centrally in exec_command (self.level)
            } else {
                return Err(format!("stcox option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let rhs_tokens = split_names(&varlist_str);
        if rhs_tokens.is_empty() {
            return Err("stcox requires at least one covariate".to_string());
        }
        let fitted = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = dataset
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = dataset
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = dataset.variable_index("_t0");
            let st_col = dataset.variable_index("_st");
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let row_indices: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(i, &keep)| if keep { Some(i) } else { None })
                .collect();
            let (term_names, terms) = expand_rhs_design(dataset, &rhs_tokens, &row_indices)?;
            fit_stcox(
                dataset,
                t_col,
                t0_col,
                d_col,
                st_col,
                term_names,
                terms,
                &row_indices,
                efron,
                vce,
            )?
        };
        self.e_results = fitted.to_e_results();
        self.b_coefs = Some(fitted.coef_map());
        self.se_coefs = Some(fitted.se_map());
        self.r_matrices.insert("table".to_string(), build_r_table(&fitted));
        if !quiet {
            println!(
                "Cox regression (N = {}, Failures = {}, Log likelihood = {:.6})",
                fitted.n_obs,
                fitted
                    .extra_e
                    .get("N_fail")
                    .and_then(Cell::as_number)
                    .unwrap_or(0.0) as usize,
                fitted.ll.unwrap_or(0.0)
            );
            print_coef_table(
                &fitted,
                &fitted.depvar_name,
                None,
                if !nohr { Some("Haz. ratio") } else { None },
                self.level,
            );
        }
        self.store_fitted_regression(fitted);
        Ok(())
    }

    pub(super) fn exec_sts(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "test" => self.exec_sts_test(after.trim(), quiet),
            "list" => {
                if !quiet {
                    println!("sts list: survivor function summary");
                }
                Ok(())
            }
            other => Err(format!("sts subcommand '{other}' is not implemented")),
        }
    }

    pub(super) fn exec_sts_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut weight_mode = "logrank";
        let mut strata_vars: Vec<String> = Vec::new();
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("logrank") || opt.eq_ignore_ascii_case("l") {
                weight_mode = "logrank";
            } else if opt.eq_ignore_ascii_case("wilcoxon") || opt.eq_ignore_ascii_case("w") {
                weight_mode = "wilcoxon";
            } else if opt.eq_ignore_ascii_case("tware") || opt.eq_ignore_ascii_case("tw") {
                weight_mode = "tware";
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_vars = split_names(&inner);
            } else if opt.eq_ignore_ascii_case("detail")
                || opt.eq_ignore_ascii_case("noshow")
                || opt.eq_ignore_ascii_case("notitle")
            {
                // accepted
            } else {
                return Err(format!("sts test option is not implemented: {opt}"));
            }
        }
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let gvar = var_str.trim();
        if gvar.is_empty() {
            return Err("sts test requires a grouping variable".to_string());
        }

        struct SurvRec {
            t0: f64,
            t: f64,
            d: bool,
            g_idx: usize,
            stratum: String,
        }
        let (records, group_labels) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let t_col = ds
                .variable_index("_t")
                .ok_or_else(|| "data not stset (missing _t)".to_string())?;
            let d_col = ds
                .variable_index("_d")
                .ok_or_else(|| "data not stset (missing _d)".to_string())?;
            let t0_col = ds.variable_index("_t0");
            let st_col = ds.variable_index("_st");
            let g_col = ds.column_index(gvar)?;
            let s_cols: Vec<usize> = strata_vars
                .iter()
                .map(|sv| ds.column_index(sv))
                .collect::<Result<Vec<_>, _>>()?;
            let mask = self.selected_mask(ds, &qualifiers)?;

            let mut group_keys: Vec<String> = Vec::new();
            let mut raw_recs: Vec<(f64, f64, bool, String, String)> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(sc) = st_col {
                    if row[sc].as_number().unwrap_or(0.0) == 0.0 {
                        continue;
                    }
                }
                let Some(tv) = row[t_col].as_number() else {
                    continue;
                };
                let Some(dv) = row[d_col].as_number() else {
                    continue;
                };
                let t0v = t0_col
                    .and_then(|c| row[c].as_number())
                    .unwrap_or(0.0);
                if row[g_col].is_missing() {
                    continue;
                }
                let gkey = match &row[g_col] {
                    Cell::Number(v) => format!("{v}"),
                    Cell::String(s) => s.clone(),
                    _ => continue,
                };
                let mut skey = String::new();
                let mut s_ok = true;
                for &sc in &s_cols {
                    if row[sc].is_missing() {
                        s_ok = false;
                        break;
                    }
                    match &row[sc] {
                        Cell::Number(v) => skey.push_str(&format!("|{v}")),
                        Cell::String(s) => skey.push_str(&format!("|{s}")),
                        _ => {}
                    }
                }
                if !s_ok {
                    continue;
                }
                if !group_keys.contains(&gkey) {
                    group_keys.push(gkey.clone());
                }
                raw_recs.push((t0v, tv, dv != 0.0, gkey, skey));
            }
            group_keys.sort();
            let recs: Vec<SurvRec> = raw_recs
                .into_iter()
                .map(|(t0, t, d, gkey, stratum)| {
                    let g_idx = group_keys.iter().position(|k| k == &gkey).unwrap();
                    SurvRec {
                        t0,
                        t,
                        d,
                        g_idx,
                        stratum,
                    }
                })
                .collect();
            (recs, group_keys)
        };

        let g_cnt = group_labels.len();
        if g_cnt < 2 {
            return Err("sts test requires at least 2 groups".to_string());
        }

        // Partition by stratum
        let mut by_stratum: HashMap<String, Vec<&SurvRec>> = HashMap::new();
        for rec in &records {
            by_stratum.entry(rec.stratum.clone()).or_default().push(rec);
        }

        let mut u_vec = vec![0.0; g_cnt];
        let mut v_mat = vec![vec![0.0; g_cnt]; g_cnt];
        let mut obs_events = vec![0.0; g_cnt];
        let mut exp_events = vec![0.0; g_cnt];

        for s_recs in by_stratum.values() {
            let mut fail_times: Vec<f64> = s_recs
                .iter()
                .filter(|r| r.d)
                .map(|r| r.t)
                .collect();
            fail_times.sort_by(|a, b| a.total_cmp(b));
            fail_times.dedup_by(|a, b| (*a - *b).abs() < 1e-12);

            for &ti in &fail_times {
                let mut n_ij = vec![0.0; g_cnt];
                let mut d_ij = vec![0.0; g_cnt];
                for rec in s_recs {
                    if rec.t0 < ti && ti <= rec.t {
                        n_ij[rec.g_idx] += 1.0;
                    }
                    if rec.d && (rec.t - ti).abs() < 1e-12 {
                        d_ij[rec.g_idx] += 1.0;
                    }
                }
                let n_i: f64 = n_ij.iter().sum();
                let d_i: f64 = d_ij.iter().sum();
                if n_i <= 0.0 || d_i <= 0.0 {
                    continue;
                }
                let w_i = match weight_mode {
                    "wilcoxon" => n_i,
                    "tware" => n_i.sqrt(),
                    _ => 1.0,
                };
                for j in 0..g_cnt {
                    let e_ij = d_i * (n_ij[j] / n_i);
                    obs_events[j] += d_ij[j];
                    exp_events[j] += e_ij;
                    u_vec[j] += w_i * (d_ij[j] - e_ij);
                }
                if n_i > 1.0 {
                    let factor = w_i * w_i * d_i * (n_i - d_i) / (n_i * n_i * (n_i - 1.0));
                    for j in 0..g_cnt {
                        for k in 0..g_cnt {
                            let delta = if j == k { n_i } else { 0.0 };
                            v_mat[j][k] += factor * n_ij[j] * (delta - n_ij[k]);
                        }
                    }
                }
            }
        }

        // Quadratic form u_{1..G-1}' V_{1..G-1}^{-1} u_{1..G-1}
        let df = g_cnt - 1;
        let mut v_sub = vec![vec![0.0; df]; df];
        for j in 0..df {
            for k in 0..df {
                v_sub[j][k] = v_mat[j][k];
            }
        }
        let v_inv = invert_matrix(&v_sub)
            .map_err(|_| "sts test: singular covariance matrix".to_string())?;
        let mut chi2 = 0.0;
        for j in 0..df {
            for k in 0..df {
                chi2 += u_vec[j] * v_inv[j][k] * u_vec[k];
            }
        }
        chi2 = chi2.max(0.0);
        let p = chi2_sf(chi2, df as f64);

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p));

        if !quiet {
            println!("Equality of survivor functions ({weight_mode} test)");
            for (j, lbl) in group_labels.iter().enumerate() {
                println!(
                    "  {lbl:>10} | Observed = {:>6.0}  Expected = {:>8.2}",
                    obs_events[j], exp_events[j]
                );
            }
            println!("  chi2({df}) = {chi2:.2}, Pr>chi2 = {p:.4}");
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop, clippy::type_complexity)]
    pub(super) fn exec_varsoc(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut maxlag: usize = 4;
        let mut lutstats = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["maxlag", "maxl"]) {
                maxlag = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid maxlag({inner})"))?;
            } else if opt.eq_ignore_ascii_case("lutstats") || opt.eq_ignore_ascii_case("lut") {
                lutstats = true;
            } else if parse_paren_option(&opt, &["exog", "level"]).is_some()
                || opt.eq_ignore_ascii_case("noconstant")
            {
                // accepted
            } else {
                return Err(format!("varsoc option is not implemented: {opt}"));
            }
        }
        let (k_vars, rows_all, sel_mask) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err("varsoc requires at least one variable".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, r)
                })
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rows_all: Vec<Option<Vec<f64>>> = Vec::with_capacity(order.len());
            let mut sel_mask: Vec<bool> = Vec::with_capacity(order.len());
            for (_, r) in order {
                sel_mask.push(mask[r]);
                let mut vals = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                rows_all.push(if ok { Some(vals) } else { None });
            }
            (cols.len(), rows_all, sel_mask)
        };

        let mut common_t: Vec<usize> = Vec::new();
        for t in maxlag..rows_all.len() {
            if !sel_mask[t] {
                continue;
            }
            if (0..=maxlag).all(|l| rows_all[t - l].is_some()) {
                common_t.push(t);
            }
        }
        let n_obs = common_t.len();
        if n_obs <= k_vars * maxlag + 1 {
            return Err("insufficient observations for varsoc".to_string());
        }

        let mut stats_rows: Vec<(usize, f64, f64, usize, f64, f64, f64, f64, f64)> = Vec::new();
        let mut prev_ll: Option<f64> = None;
        let k_f = k_vars as f64;
        let t_f = n_obs as f64;
        for lag in 0..=maxlag {
            let p_cols = 1 + k_vars * lag;
            let mut x_mat: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
            for &t in &common_t {
                let mut row = Vec::with_capacity(p_cols);
                row.push(1.0);
                for l in 1..=lag {
                    let prev = rows_all[t - l].as_ref().unwrap();
                    row.extend_from_slice(prev);
                }
                x_mat.push(row);
            }
            let mut resids = vec![vec![0.0; k_vars]; n_obs];
            for eq in 0..k_vars {
                let y_vec: Vec<f64> = common_t
                    .iter()
                    .map(|&t| rows_all[t].as_ref().unwrap()[eq])
                    .collect();
                let (beta, _, _) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
                for i in 0..n_obs {
                    let yhat: f64 = (0..p_cols).map(|j| x_mat[i][j] * beta[j]).sum();
                    resids[i][eq] = y_vec[i] - yhat;
                }
            }
            let mut sigma = vec![vec![0.0; k_vars]; k_vars];
            for row in &resids {
                for a in 0..k_vars {
                    for b in 0..k_vars {
                        sigma[a][b] += row[a] * row[b];
                    }
                }
            }
            for row in &mut sigma {
                for v in row.iter_mut() {
                    *v /= t_f;
                }
            }
            let (evals, _) = crate::regression::jacobi_eigen_symmetric(&sigma);
            let det_sig: f64 = evals.iter().copied().map(|v| v.max(1e-300)).product();
            let ln_det = det_sig.ln();
            let ll = -0.5 * t_f * (k_f * (2.0 * std::f64::consts::PI).ln() + ln_det + k_f);
            let (lr, df_lr, p_lr) = if let Some(pl) = prev_ll {
                let stat = 2.0 * (ll - pl);
                let df = k_vars * k_vars;
                (stat, df, chi2_sf(stat.max(0.0), df as f64))
            } else {
                (f64::NAN, 0, f64::NAN)
            };
            prev_ll = Some(ll);
            let fpe = det_sig * ((t_f + (p_cols as f64)) / (t_f - (p_cols as f64))).powf(k_f);
            let n_params = (k_vars * p_cols) as f64;
            let (aic, hqic, sbic) = if lutstats {
                let k2p = (k_vars * k_vars * lag) as f64;
                (
                    ln_det + 2.0 * k2p / t_f,
                    ln_det + 2.0 * t_f.ln().ln() * k2p / t_f,
                    ln_det + t_f.ln() * k2p / t_f,
                )
            } else {
                (
                    -2.0 * ll / t_f + 2.0 * n_params / t_f,
                    -2.0 * ll / t_f + 2.0 * t_f.ln().ln() * n_params / t_f,
                    -2.0 * ll / t_f + t_f.ln() * n_params / t_f,
                )
            };
            stats_rows.push((lag, ll, lr, df_lr, p_lr, fpe, aic, hqic, sbic));
        }

        if !quiet {
            println!("Selection-order criteria                Number of obs = {n_obs}");
            println!("  Lag       LL        LR    df      p       FPE        AIC       HQIC       SBIC");
            for &(lag, ll, lr, df, p, fpe, aic, hqic, sbic) in &stats_rows {
                if lag == 0 {
                    println!(
                        "  {lag:3}  {ll:9.3}                        {fpe:9.2e}  {aic:9.4}  {hqic:9.4}  {sbic:9.4}"
                    );
                } else {
                    println!(
                        "  {lag:3}  {ll:9.3}  {lr:8.3}  {df:4}  {p:5.3}  {fpe:9.2e}  {aic:9.4}  {hqic:9.4}  {sbic:9.4}"
                    );
                }
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        r_map.insert("mlag".to_string(), Cell::Number(maxlag as f64));
        self.r_results = r_map;
        let mut flat = Vec::with_capacity(stats_rows.len() * 9);
        for &(lag, ll, lr, df, p, fpe, aic, hqic, sbic) in &stats_rows {
            flat.extend_from_slice(&[lag as f64, ll, lr, df as f64, p, fpe, aic, hqic, sbic]);
        }
        self.r_matrices
            .insert("stats".to_string(), StataMatrix::new(stats_rows.len(), 9, flat));
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_dfuller(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let varname = split_names(&var_part)
            .into_iter()
            .next()
            .ok_or_else(|| "dfuller requires a variable name".to_string())?;
        let mut lags: usize = 0;
        let mut trend = false;
        let mut drift = false;
        let mut noconstant = false;
        let mut show_reg = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                lags = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid lags({inner})"))?;
            } else if low == "trend" {
                trend = true;
            } else if low == "drift" {
                drift = true;
            } else if low == "noconstant" || low == "nocons" {
                noconstant = true;
            } else if low == "regress" || low == "reg" {
                show_reg = true;
            } else {
                return Err(format!("dfuller option is not implemented: {opt}"));
            }
        }
        let series: Vec<(f64, Option<f64>, bool)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut rows: Vec<(f64, Option<f64>, bool)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, ds.rows[r][col].as_number(), mask[r])
                })
                .collect();
            rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            rows
        };

        let mut x_mat: Vec<Vec<f64>> = Vec::new();
        let mut y_vec: Vec<f64> = Vec::new();
        for t in (lags + 1)..series.len() {
            if !series[t].2 {
                continue;
            }
            let (Some(yt), Some(yt1)) = (series[t].1, series[t - 1].1) else {
                continue;
            };
            let mut row = vec![yt1];
            let mut ok = true;
            for l in 1..=lags {
                match (series[t - l].1, series[t - l - 1].1) {
                    (Some(a), Some(b)) => row.push(a - b),
                    _ => {
                        ok = false;
                        break;
                    }
                }
            }
            if !ok {
                continue;
            }
            if trend {
                row.push((t + 1) as f64);
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
            y_vec.push(yt - yt1);
        }
        let n = y_vec.len();
        let p = x_mat.first().map(|r| r.len()).unwrap_or(0);
        if n <= p {
            return Err("insufficient observations for dfuller".to_string());
        }
        let (beta, r_mat, rank) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut rss = 0.0;
        for i in 0..n {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * beta[j]).sum();
            rss += (y_vec[i] - yhat).powi(2);
        }
        let s2 = rss / ((n - rank) as f64);
        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat, p);
        let se_beta0 = (s2 * xtx_inv[0][0]).max(0.0).sqrt();
        let zt = beta[0] / se_beta0;

        // MacKinnon (1994) finite-sample critical values (1%, 5%, 10%)
        let t_f = n as f64;
        let (cv1, cv5, cv10) = if noconstant {
            (
                -2.5658 - 1.960 / t_f - 10.04 / (t_f * t_f),
                -1.9393 - 0.398 / t_f,
                -1.6156 - 0.181 / t_f,
            )
        } else if trend {
            (
                -3.9638 - 8.353 / t_f - 47.44 / (t_f * t_f),
                -3.4126 - 4.039 / t_f - 17.83 / (t_f * t_f),
                -3.1279 - 2.418 / t_f - 7.58 / (t_f * t_f),
            )
        } else if drift {
            let df = (n - rank) as f64;
            (
                -crate::regression::t_inv_cdf(0.99, df),
                -crate::regression::t_inv_cdf(0.95, df),
                -crate::regression::t_inv_cdf(0.90, df),
            )
        } else {
            (
                -3.4336 - 5.999 / t_f - 29.25 / (t_f * t_f),
                -2.8621 - 2.738 / t_f - 8.36 / (t_f * t_f),
                -2.5671 - 1.438 / t_f - 4.48 / (t_f * t_f),
            )
        };
        if !quiet {
            println!("Augmented Dickey-Fuller test for unit root");
            println!("  Variable: {varname}    Number of obs = {n}    Number of lags = {lags}");
            println!("  Z(t) = {zt:.3}   (1%: {cv1:.3}, 5%: {cv5:.3}, 10%: {cv10:.3})");
            if show_reg {
                println!("  L1.{varname}: coef = {:.7}, SE = {:.7}, t = {:.2}", beta[0], se_beta0, zt);
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("lags".to_string(), Cell::Number(lags as f64));
        r_map.insert("Zt".to_string(), Cell::Number(zt));
        r_map.insert("cv1".to_string(), Cell::Number(cv1));
        r_map.insert("cv5".to_string(), Cell::Number(cv5));
        r_map.insert("cv10".to_string(), Cell::Number(cv10));
        self.r_results = r_map;
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_pperron(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let varname = split_names(&var_part)
            .into_iter()
            .next()
            .ok_or_else(|| "pperron requires a variable name".to_string())?;
        let mut lags_opt: Option<usize> = None;
        let mut trend = false;
        let mut noconstant = false;
        let mut show_reg = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                lags_opt = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid lags({inner})"))?,
                );
            } else if low == "trend" {
                trend = true;
            } else if low == "noconstant" || low == "nocons" {
                noconstant = true;
            } else if low == "regress" || low == "reg" {
                show_reg = true;
            } else {
                return Err(format!("pperron option is not implemented: {opt}"));
            }
        }
        let series: Vec<(f64, Option<f64>, bool)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = ds.column_index(&varname)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut rows: Vec<(f64, Option<f64>, bool)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, ds.rows[r][col].as_number(), mask[r])
                })
                .collect();
            rows.sort_by(|a, b| a.0.total_cmp(&b.0));
            rows
        };

        // Fit y_t = alpha + rho * y_{t-1} + delta * (t - T/2) + u_t
        let mut x_mat: Vec<Vec<f64>> = Vec::new();
        let mut y_vec: Vec<f64> = Vec::new();
        let mut t_idx = 0usize;
        for t in 1..series.len() {
            if !series[t].2 {
                continue;
            }
            let (Some(yt), Some(yt1)) = (series[t].1, series[t - 1].1) else {
                continue;
            };
            t_idx += 1;
            let mut row = vec![yt1];
            if trend {
                row.push(t_idx as f64);
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
            y_vec.push(yt);
        }
        let n = y_vec.len();
        let p = x_mat.first().map(|r| r.len()).unwrap_or(0);
        if n <= p {
            return Err("insufficient observations for pperron".to_string());
        }
        let n_f = n as f64;
        // Default Newey-West lags: floor(4 * (T/100)^(2/9))
        let q = lags_opt.unwrap_or_else(|| (4.0 * (n_f / 100.0).powf(2.0 / 9.0)).floor() as usize);
        let (beta, r_mat, rank) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
        let mut u = vec![0.0; n];
        let mut rss = 0.0;
        for i in 0..n {
            let yhat: f64 = (0..p).map(|j| x_mat[i][j] * beta[j]).sum();
            u[i] = y_vec[i] - yhat;
            rss += u[i] * u[i];
        }
        let s2 = rss / ((n - rank) as f64);
        let gamma0 = rss / n_f;
        let mut lambda2 = gamma0;
        for j in 1..=q.min(n - 1) {
            let mut gj = 0.0;
            for t in j..n {
                gj += u[t] * u[t - j];
            }
            gj /= n_f;
            let wj = 1.0 - (j as f64) / ((q + 1) as f64);
            lambda2 += 2.0 * wj * gj;
        }
        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat, p);
        let se_rho = (s2 * xtx_inv[0][0]).max(0.0).sqrt();
        let rho_hat = beta[0];
        let t_ols = (rho_hat - 1.0) / se_rho;

        // Exact Phillips-Perron (1988) / Hamilton (1994 ch. 17) Z(rho) and Z(t)
        let z_rho = n_f * (rho_hat - 1.0) - 0.5 * (n_f * n_f * se_rho * se_rho / s2) * (lambda2 - gamma0);
        let z_t = (gamma0 / lambda2).sqrt() * t_ols
            - (0.5 * (lambda2 - gamma0) / lambda2.sqrt()) * (n_f * se_rho / s2.sqrt());

        if !quiet {
            println!("Phillips-Perron test for unit root     Number of obs = {n}   Newey-West lags = {q}");
            println!("  Z(rho) = {z_rho:.3},  Z(t) = {z_t:.3}");
            if show_reg {
                println!("  L1.{varname}: coef = {:.7}, SE = {:.7}", rho_hat, se_rho);
            }
        }
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_f));
        r_map.insert("lags".to_string(), Cell::Number(q as f64));
        r_map.insert("Zrho".to_string(), Cell::Number(z_rho));
        r_map.insert("Zt".to_string(), Cell::Number(z_t));
        self.r_results = r_map;
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_var(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut lags: Vec<usize> = vec![1, 2];
        let mut noconstant = false;
        let mut lutstats = false;
        let mut dfk = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["lags", "lag"]) {
                let parsed: Vec<usize> = parse_numlist(&inner)?
                    .into_iter()
                    .filter_map(|s| s.parse::<usize>().ok())
                    .filter(|&k| k >= 1)
                    .collect();
                if !parsed.is_empty() {
                    lags = parsed;
                }
            } else if low == "noconstant" || low == "nocons" {
                noconstant = true;
            } else if low == "lutstats" || low == "lut" {
                lutstats = true;
            } else if low == "dfk" {
                dfk = true;
            } else if low == "nolog" || low == "noisure" {
                // accepted
            } else {
                return Err(format!("var option is not implemented: {opt}"));
            }
        }
        let maxlag = *lags.iter().max().unwrap_or(&2);
        let (var_names, rows_all, sel_mask) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.is_empty() {
                return Err("var requires at least one dependent variable".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let tcol = self.time_var.as_ref().and_then(|tv| ds.variable_index(tv));
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, r)
                })
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rows_all: Vec<Option<Vec<f64>>> = Vec::with_capacity(order.len());
            let mut sel_mask: Vec<bool> = Vec::with_capacity(order.len());
            for (_, r) in order {
                sel_mask.push(mask[r]);
                let mut vals = Vec::with_capacity(cols.len());
                let mut ok = true;
                for &c in &cols {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                rows_all.push(if ok { Some(vals) } else { None });
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (names, rows_all, sel_mask)
        };

        let k_vars = var_names.len();
        let mut sample_t: Vec<usize> = Vec::new();
        for t in maxlag..rows_all.len() {
            if !sel_mask[t] || rows_all[t].is_none() {
                continue;
            }
            if lags.iter().all(|&l| rows_all[t - l].is_some()) {
                sample_t.push(t);
            }
        }
        let n_obs = sample_t.len();
        let p_cols = k_vars * lags.len() + usize::from(!noconstant);
        if n_obs <= p_cols {
            return Err("insufficient observations for var".to_string());
        }

        // Build regressor names and design matrix (Stata order: for each var, L1..Lp, then _cons)
        let mut reg_names: Vec<String> = Vec::with_capacity(p_cols);
        for vn in &var_names {
            for &l in &lags {
                reg_names.push(format!("L{l}.{vn}"));
            }
        }
        if !noconstant {
            reg_names.push("_cons".to_string());
        }
        let mut x_mat: Vec<Vec<f64>> = Vec::with_capacity(n_obs);
        for &t in &sample_t {
            let mut row = Vec::with_capacity(p_cols);
            for v_idx in 0..k_vars {
                for &l in &lags {
                    row.push(rows_all[t - l].as_ref().unwrap()[v_idx]);
                }
            }
            if !noconstant {
                row.push(1.0);
            }
            x_mat.push(row);
        }

        let mut betas: Vec<Vec<f64>> = Vec::with_capacity(k_vars);
        let mut resids = vec![vec![0.0; k_vars]; n_obs];
        let mut r_mat_shared: Vec<Vec<f64>> = Vec::new();
        let mut eq_r2 = vec![0.0; k_vars];
        for eq in 0..k_vars {
            let y_vec: Vec<f64> = sample_t
                .iter()
                .map(|&t| rows_all[t].as_ref().unwrap()[eq])
                .collect();
            let (beta, r_mat, _) = crate::regression::solve_ols_qr(x_mat.clone(), y_vec.clone());
            if eq == 0 {
                r_mat_shared = r_mat;
            }
            let ybar: f64 = y_vec.iter().sum::<f64>() / (n_obs as f64);
            let mut rss = 0.0;
            let mut tss = 0.0;
            for i in 0..n_obs {
                let yhat: f64 = (0..p_cols).map(|j| x_mat[i][j] * beta[j]).sum();
                let e = y_vec[i] - yhat;
                resids[i][eq] = e;
                rss += e * e;
                tss += (y_vec[i] - ybar).powi(2);
            }
            eq_r2[eq] = if tss > 0.0 { 1.0 - rss / tss } else { 0.0 };
            betas.push(beta);
        }
        let t_f = n_obs as f64;
        let k_f = k_vars as f64;
        let denom_s = if dfk { (n_obs - p_cols) as f64 } else { t_f };
        let mut sigma_ml = vec![vec![0.0; k_vars]; k_vars];
        for row in &resids {
            for a in 0..k_vars {
                for b in 0..k_vars {
                    sigma_ml[a][b] += row[a] * row[b];
                }
            }
        }
        for row in &mut sigma_ml {
            for v in row.iter_mut() {
                *v /= t_f;
            }
        }
        let (evals, _) = crate::regression::jacobi_eigen_symmetric(&sigma_ml);
        let det_sig: f64 = evals.iter().copied().map(|v| v.max(1e-300)).product();
        let ln_det = det_sig.ln();
        let ll = -0.5 * t_f * (k_f * (2.0 * std::f64::consts::PI).ln() + ln_det + k_f);
        let fpe = det_sig * ((t_f + (p_cols as f64)) / (t_f - (p_cols as f64))).powf(k_f);
        let n_params = (k_vars * p_cols) as f64;
        let (aic, hqic, sbic) = if lutstats {
            let k2p = (k_vars * k_vars * lags.len()) as f64;
            (
                ln_det + 2.0 * k2p / t_f,
                ln_det + 2.0 * t_f.ln().ln() * k2p / t_f,
                ln_det + t_f.ln() * k2p / t_f,
            )
        } else {
            (
                -2.0 * ll / t_f + 2.0 * n_params / t_f,
                -2.0 * ll / t_f + 2.0 * t_f.ln().ln() * n_params / t_f,
                -2.0 * ll / t_f + t_f.ln() * n_params / t_f,
            )
        };

        let xtx_inv = crate::regression::compute_xtx_inv_pub(&r_mat_shared, p_cols);
        let mut bmap = HashMap::new();
        let mut semap = HashMap::new();
        for eq in 0..k_vars {
            let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
            for j in 0..p_cols {
                let key = format!("{}:{}", var_names[eq], reg_names[j]);
                let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                bmap.insert(key.clone(), betas[eq][j]);
                semap.insert(key, se);
            }
        }
        if !quiet {
            println!("Vector autoregression    Number of obs = {n_obs}   LL = {ll:.3}   AIC = {aic:.5}");
            for eq in 0..k_vars {
                let rmse = (sigma_ml[eq][eq] * t_f / ((n_obs - p_cols) as f64)).sqrt();
                println!("  Equation {:14}  Parms = {p_cols}  RMSE = {rmse:.6}  R-sq = {:.4}", var_names[eq], eq_r2[eq]);
            }
        }
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("var".to_string()));
        e_map.insert("N".to_string(), Cell::Number(t_f));
        e_map.insert("ll".to_string(), Cell::Number(ll));
        e_map.insert("fpe".to_string(), Cell::Number(fpe));
        e_map.insert("aic".to_string(), Cell::Number(aic));
        e_map.insert("hqic".to_string(), Cell::Number(hqic));
        e_map.insert("sbic".to_string(), Cell::Number(sbic));
        for eq in 0..k_vars {
            e_map.insert(format!("r2_{}", eq + 1), Cell::Number(eq_r2[eq]));
        }
        self.e_results = e_map;
        let mut sig_flat = Vec::with_capacity(k_vars * k_vars);
        for row in &sigma_ml {
            sig_flat.extend_from_slice(row);
        }
        self.e_matrices.clear();
        self.e_sample = None;
        self.last_regression = None;
        self.e_matrices
            .insert("Sigma".to_string(), StataMatrix::new(k_vars, k_vars, sig_flat));
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        Ok(())
    }
}
