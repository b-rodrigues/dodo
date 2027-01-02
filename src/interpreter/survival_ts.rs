use super::*;
use crate::output::println;

impl Interpreter {

    pub(super) fn exec_lrtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut df_override: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_override = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| rc_err(198, format!("invalid df({inner})")))?,
                );
            } else if matches!(low.as_str(), "force" | "stats" | "dir") {
                // accepted
            } else {
                return Err(format!("lrtest option is not implemented: {opt}"));
            }
        }
        // Parse modelspec groups: either `m1 m2` or parenthesized composite groups `(m1) (m2 m3 ...)`.
        let mut groups: Vec<(String, Vec<String>)> = Vec::new();
        let mtrimmed = main.trim();
        if mtrimmed.contains('(') {
            let mut cur = mtrimmed;
            while let Some(lp) = cur.find('(') {
                let before = cur[..lp].trim();
                for nm in split_names(before) {
                    groups.push((nm.clone(), vec![nm]));
                }
                let rest_g = &cur[lp + 1..];
                let Some(rp) = rest_g.find(')') else {
                    return Err(rc_err(198, "unmatched '(' in lrtest"));
                };
                let inside = rest_g[..rp].trim();
                let mems = split_names(inside);
                if mems.is_empty() {
                    return Err(rc_err(198, "empty modelspec group in lrtest"));
                }
                groups.push((format!("({})", mems.join(" ")), mems));
                cur = rest_g[rp + 1..].trim();
            }
            for nm in split_names(cur) {
                groups.push((nm.clone(), vec![nm]));
            }
        } else {
            for nm in split_names(mtrimmed) {
                groups.push((nm.clone(), vec![nm]));
            }
        }
        if groups.is_empty() {
            return Err(rc_err(198, "lrtest requires at least one stored estimation name"));
        }
        if groups.len() == 1 {
            groups.push((".".to_string(), vec![".".to_string()]));
        }
        let resolve = |nm: &str| -> Result<FittedRegression, String> {
            if nm == "." {
                self.active_regression_or_eclass()
            } else if let Some(r) = self.stored_estimates.get(nm) {
                Ok(r.clone())
            } else {
                Err(rc_err(111, format!("estimation '{nm}' not found")))
            }
        };
        let sum_group = |mems: &[String]| -> Result<(f64, usize), String> {
            let mut ll_sum = 0.0_f64;
            let mut rank_sum = 0usize;
            for nm in mems {
                let m = resolve(nm)?;
                let Some(ll) = m.ll else {
                    return Err(rc_err(301, "lrtest requires likelihood-based estimation results"));
                };
                ll_sum += ll;
                rank_sum += m.rank;
            }
            Ok((ll_sum, rank_sum))
        };
        let (m1_name, m1_mems) = (&groups[0].0, &groups[0].1);
        let (m2_name, m2_mems) = (&groups[1].0, &groups[1].1);
        let (ll1, rank1) = sum_group(m1_mems)?;
        let (ll2, rank2) = sum_group(m2_mems)?;
        let chi2 = (2.0 * (ll1 - ll2).abs()).max(0.0);
        let df = df_override.unwrap_or_else(|| rank1.abs_diff(rank2).max(1) as f64);
        let p = chi2_sf(chi2, df);
        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results.insert("df".to_string(), Cell::Number(df));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            let (nested, full) = if rank1 <= rank2 {
                (m1_name.as_str(), m2_name.as_str())
            } else {
                (m2_name.as_str(), m1_name.as_str())
            };
            println!("Likelihood-ratio test");
            println!("Assumption: {nested} nested within {full}");
            println!();
            println!(" LR chi2({df:.0}) = {chi2:>6.2}");
            println!("Prob > chi2 = {p:>6.4}");
        }
        Ok(())
    }

    pub(super) fn exec_estat_phtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut detail = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if matches!(low.as_str(), "d" | "de" | "det" | "deta" | "detai" | "detail") {
                detail = true;
            } else if matches!(low.as_str(), "log" | "rank" | "km") {
                // accepted (default identity analysis time)
            } else {
                return Err(format!("estat phtest option is not implemented: {opt}"));
            }
        }
        let reg = self
            .last_regression
            .clone()
            .ok_or_else(|| rc_err(301, "last estimates not found"))?;
        if reg.kind != crate::regression::ModelKind::Stcox {
            return Err(rc_err(301, "estat phtest is only valid after stcox"));
        }
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let t_col = ds.column_index("_t")?;
        let t0_col = ds.column_index("_t0")?;
        let d_col = ds.column_index("_d")?;
        let st_col = ds.column_index("_st")?;

        let k = reg.coefs.len();
        if k == 0 {
            return Err(rc_err(301, "estat phtest: no covariates in model"));
        }
        // Build active design matrix rows matching reg.sample_mask
        let mut active: Vec<(f64, f64, bool, Vec<f64>)> = Vec::new();
        for (r, &in_s) in reg.sample_mask.iter().enumerate() {
            if !in_s || ds.rows[r][st_col].as_number() != Some(1.0) {
                continue;
            }
            let (Some(t0), Some(t)) = (ds.rows[r][t0_col].as_number(), ds.rows[r][t_col].as_number()) else {
                continue;
            };
            let fail = ds.rows[r][d_col].as_number().unwrap_or(0.0) != 0.0;
            let mut xrow = Vec::with_capacity(k);
            let mut ok = true;
            for term in &reg.terms {
                match term.eval(&ds.rows[r]) {
                    Some(v) => xrow.push(v),
                    None => {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                active.push((t0, t, fail, xrow));
            }
        }
        let exp_xb: Vec<f64> = active
            .iter()
            .map(|(_, _, _, x)| {
                let eta: f64 = x.iter().zip(&reg.coefs).map(|(xi, bi)| xi * bi).sum();
                eta.exp()
            })
            .collect();

        // Collect Schoenfeld residuals r_i = x_i - E[x | risk set at t_i] at each failure event
        let mut g_vals: Vec<f64> = Vec::new();
        let mut r_mat: Vec<Vec<f64>> = Vec::new();
        for (idx, &(_, ti, fail, ref xi)) in active.iter().enumerate() {
            if !fail {
                continue;
            }
            let _ = idx;
            let mut w_sum = 0.0_f64;
            let mut wx = vec![0.0_f64; k];
            for (j, &(t0j, tj, _, ref xj)) in active.iter().enumerate() {
                if t0j < ti && ti <= tj {
                    let w = exp_xb[j];
                    w_sum += w;
                    for c in 0..k {
                        wx[c] += w * xj[c];
                    }
                }
            }
            if w_sum > 0.0 {
                let r_i: Vec<f64> = (0..k).map(|c| xi[c] - wx[c] / w_sum).collect();
                g_vals.push(ti);
                r_mat.push(r_i);
            }
        }
        let d_tot = g_vals.len() as f64;
        if g_vals.len() < 2 {
            return Err(rc_err(2000, "estat phtest: insufficient failure events"));
        }
        let g_bar: f64 = g_vals.iter().sum::<f64>() / d_tot;
        let g_tilde: Vec<f64> = g_vals.iter().map(|&g| g - g_bar).collect();
        let sum_g2: f64 = g_tilde.iter().map(|&g| g * g).sum();

        // Active (non-omitted) covariate indices
        let free: Vec<usize> = (0..k)
            .filter(|&j| reg.vcov.get(j).and_then(|row| row.get(j)).copied().unwrap_or(0.0) > 1e-15)
            .collect();
        let df_global = free.len();

        // Global test: T = sum_i g_tilde_i * r_i; chi2 = (T' * (d_tot * V) * T) / sum_g2
        let mut t_vec = vec![0.0_f64; k];
        for i in 0..r_mat.len() {
            for j in 0..k {
                t_vec[j] += g_tilde[i] * r_mat[i][j];
            }
        }
        let mut chi2_global = 0.0_f64;
        for &j in &free {
            for &l in &free {
                chi2_global += t_vec[j] * (d_tot * reg.vcov[j][l]) * t_vec[l];
            }
        }
        chi2_global = if sum_g2 > 0.0 { (chi2_global / sum_g2).max(0.0) } else { 0.0 };
        let p_global = if df_global > 0 { chi2_sf(chi2_global, df_global as f64) } else { f64::NAN };

        // Per-covariate scaled Schoenfeld residuals s_i = d_tot * V * r_i
        let mut phtest_flat: Vec<f64> = Vec::with_capacity(k * 4);
        let mut per_var: Vec<(String, f64, f64, f64)> = Vec::with_capacity(k);
        for j in 0..k {
            let vjj = reg.vcov.get(j).and_then(|row| row.get(j)).copied().unwrap_or(0.0);
            if vjj <= 1e-15 {
                phtest_flat.extend_from_slice(&[f64::NAN, f64::NAN, 1.0, f64::NAN]);
                per_var.push((reg.term_names[j].clone(), f64::NAN, f64::NAN, f64::NAN));
                continue;
            }
            let s_j: Vec<f64> = r_mat
                .iter()
                .map(|r_i| {
                    let sum: f64 = reg.vcov[j].iter().zip(r_i).map(|(&vjl, &rl)| vjl * rl).sum();
                    d_tot * sum
                })
                .collect();
            let s_bar: f64 = s_j.iter().sum::<f64>() / d_tot;
            let cov_gs: f64 = g_tilde.iter().zip(&s_j).map(|(&gt, &sj)| gt * (sj - s_bar)).sum();
            let var_s: f64 = s_j.iter().map(|&sj| (sj - s_bar).powi(2)).sum();
            let rho = if sum_g2 > 0.0 && var_s > 0.0 {
                cov_gs / (sum_g2 * var_s).sqrt()
            } else {
                0.0
            };
            let chi2_j = if sum_g2 > 0.0 {
                (cov_gs * cov_gs / (d_tot * vjj * sum_g2)).max(0.0)
            } else {
                0.0
            };
            let p_j = chi2_sf(chi2_j, 1.0);
            phtest_flat.extend_from_slice(&[rho, chi2_j, 1.0, p_j]);
            per_var.push((reg.term_names[j].clone(), rho, chi2_j, p_j));
        }

        self.r_results.clear();
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2_global));
        self.r_results.insert("df".to_string(), Cell::Number(df_global as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_global));
        let mut pmat = StataMatrix::new(k, 4, phtest_flat);
        pmat.row_names = reg.term_names.clone();
        pmat.col_names = vec!["rho".to_string(), "chi2".to_string(), "df".to_string(), "p".to_string()];
        self.r_matrices.insert("phtest".to_string(), pmat);

        if !quiet {
            println!("Test of proportional-hazards assumption");
            if detail {
                println!("{:>16} | {:>10} {:>8} {:>4} {:>10}", "", "rho", "chi2", "df", "Prob>chi2");
                for (nm, rho, c2, pv) in &per_var {
                    if rho.is_finite() {
                        println!("{nm:>16} | {rho:>10.5} {c2:>8.2} {:>4} {pv:>10.4}", 1);
                    } else {
                        println!("{nm:>16} | {:>10} {:>8} {:>4} {:>10}", ".", ".", 1, ".");
                    }
                }
            }
            println!("     Global test |            {chi2_global:>8.2} {df_global:>4} {p_global:>10.4}");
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
            } else if is_noconstant_opt(&low) {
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
            } else if is_noconstant_opt(&low) {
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
            } else if is_noconstant_opt(&low) {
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
        let (var_names, rows_all, sel_mask, time_vals, orig_rows, ds_nrows, tfmt) = {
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
            let tfmt = tcol
                .map(|c| ds.variables[c].format.clone())
                .unwrap_or_default();
            let mut order: Vec<(f64, usize)> = (0..ds.row_count())
                .map(|r| {
                    let tv = tcol.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(r as f64);
                    (tv, r)
                })
                .collect();
            order.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut rows_all: Vec<Option<Vec<f64>>> = Vec::with_capacity(order.len());
            let mut sel_mask: Vec<bool> = Vec::with_capacity(order.len());
            let mut time_vals: Vec<f64> = Vec::with_capacity(order.len());
            let mut orig_rows: Vec<usize> = Vec::with_capacity(order.len());
            for (tv, r) in order {
                time_vals.push(tv);
                sel_mask.push(mask[r]);
                orig_rows.push(r);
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
            (names, rows_all, sel_mask, time_vals, orig_rows, ds.row_count(), tfmt)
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
        let mut b_flat = Vec::with_capacity(k_vars * p_cols);
        let mut col_names = Vec::with_capacity(k_vars * p_cols);
        let mut col_eqs = Vec::with_capacity(k_vars * p_cols);
        for eq in 0..k_vars {
            let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
            for j in 0..p_cols {
                let key = format!("{}:{}", var_names[eq], reg_names[j]);
                let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                bmap.insert(key.clone(), betas[eq][j]);
                semap.insert(key, se);
                b_flat.push(betas[eq][j]);
                col_names.push(reg_names[j].clone());
                col_eqs.push(var_names[eq].clone());
            }
        }
        let dim = k_vars * p_cols;
        let mut v_flat = vec![0.0_f64; dim * dim];
        for eq1 in 0..k_vars {
            for eq2 in 0..k_vars {
                let s_ij = sigma_ml[eq1][eq2] * t_f / denom_s;
                for j1 in 0..p_cols {
                    for j2 in 0..p_cols {
                        v_flat[(eq1 * p_cols + j1) * dim + (eq2 * p_cols + j2)] =
                            s_ij * xtx_inv[j1][j2];
                    }
                }
            }
        }
        let mut b_mat = StataMatrix::new(1, dim, b_flat);
        b_mat.col_names = col_names.clone();
        b_mat.col_eqs = col_eqs.clone();
        let mut v_mat = StataMatrix::new(dim, dim, v_flat);
        v_mat.col_names = col_names.clone();
        v_mat.col_eqs = col_eqs.clone();
        v_mat.row_names = col_names;
        v_mat.row_eqs = col_eqs;

        // Per-equation Wald chi2 test of all non-constant lags = 0
        let n_noncons = p_cols - usize::from(!noconstant);
        let mut eq_chi2 = vec![0.0_f64; k_vars];
        let mut eq_p = vec![f64::NAN; k_vars];
        for eq in 0..k_vars {
            if n_noncons > 0 {
                let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
                let mut v_sub = vec![vec![0.0_f64; n_noncons]; n_noncons];
                for a in 0..n_noncons {
                    for b in 0..n_noncons {
                        v_sub[a][b] = s_ii * xtx_inv[a][b];
                    }
                }
                if let Ok(v_inv) = crate::regression::invert_matrix(&v_sub) {
                    let mut q = 0.0_f64;
                    for a in 0..n_noncons {
                        for b in 0..n_noncons {
                            q += betas[eq][a] * v_inv[a][b] * betas[eq][b];
                        }
                    }
                    if q.is_finite() && q >= 0.0 {
                        eq_chi2[eq] = q;
                        eq_p[eq] = crate::regression::chi2_sf(q, n_noncons as f64);
                    }
                }
            }
        }

        if !quiet {
            let fmt_tv = |v: f64| -> String {
                if !tfmt.is_empty() && tfmt.starts_with('%') {
                    crate::expression::format_with_stata_fmt_in_dir(v, &tfmt, Some(&self.cwd))
                } else {
                    super::coef_table::fmt_g(v, 10)
                }
            };
            let tmin_s = sample_t.first().map(|&t| fmt_tv(time_vals[t])).unwrap_or_default();
            let tmax_s = sample_t.last().map(|&t| fmt_tv(time_vals[t])).unwrap_or_default();
            let zcrit = crate::regression::normal_inv_cdf(0.5 + 0.5 * (self.level / 100.0));
            println!();
            println!("Vector autoregression");
            println!();
            println!("Sample: {tmin_s} thru {tmax_s:<20}Number of obs     = {:>10}", n_obs);
            println!("Log likelihood = {:<27.4}AIC               = {:>10.6}", ll, aic);
            println!("FPE            = {:<27.6}HQIC              = {:>10.6}", fpe, hqic);
            println!("Det(Sigma_ml)  = {:<27.6}SBIC              = {:>10.6}", det_sig, sbic);
            println!();
            println!("Equation           Parms      RMSE     R-sq      chi2        P>chi2");
            println!("--------------------------------------------------------------------");
            for eq in 0..k_vars {
                let rmse = (sigma_ml[eq][eq] * t_f / ((n_obs - p_cols) as f64)).sqrt();
                println!(
                    "{:<18} {:>5}  {:>9.6} {:>7.4}  {:>10.4}     {:>6.4}",
                    var_names[eq], p_cols, rmse, eq_r2[eq], eq_chi2[eq], eq_p[eq]
                );
            }
            println!("--------------------------------------------------------------------");
            println!();
            let level_i = if (self.level - self.level.round()).abs() < 1e-6 {
                format!("{}", self.level.round() as i64)
            } else {
                format!("{}", self.level)
            };
            println!(
                "{:>12} | Coefficient  Std. err.      z    P>|z|     [{}% conf. interval]",
                "", level_i
            );
            println!("-------------+----------------------------------------------------------------");
            for eq in 0..k_vars {
                let s_ii = sigma_ml[eq][eq] * t_f / denom_s;
                println!("{:<12} |", var_names[eq]);
                for (vi, vn) in var_names.iter().enumerate() {
                    println!("{:>12} |", vn);
                    for (li, &lag) in lags.iter().enumerate() {
                        let j = vi * lags.len() + li;
                        let coef = betas[eq][j];
                        let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                        let z = if se > 0.0 { coef / se } else { f64::NAN };
                        let p = if z.is_finite() { 2.0 * crate::regression::normal_cdf(-z.abs()) } else { f64::NAN };
                        let lo = coef - zcrit * se;
                        let hi = coef + zcrit * se;
                        println!(
                            "{:>12} |  {:>10.7}  {:>9.7} {:>6.2}   {:>5.3}    {:>10.7}  {:>10.7}",
                            format!("L{lag}."), coef, se, z, p, lo, hi
                        );
                    }
                }
                if !noconstant {
                    let j = p_cols - 1;
                    let coef = betas[eq][j];
                    let se = (s_ii * xtx_inv[j][j]).max(0.0).sqrt();
                    let z = if se > 0.0 { coef / se } else { f64::NAN };
                    let p = if z.is_finite() { 2.0 * crate::regression::normal_cdf(-z.abs()) } else { f64::NAN };
                    let lo = coef - zcrit * se;
                    let hi = coef + zcrit * se;
                    println!(
                        "{:>12} |  {:>10.7}  {:>9.7} {:>6.2}   {:>5.3}    {:>10.7}  {:>10.7}",
                        "_cons", coef, se, z, p, lo, hi
                    );
                }
                println!("-------------+----------------------------------------------------------------");
            }
        }
        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("var".to_string()));
        e_map.insert("depvar".to_string(), Cell::String(var_names.join(" ")));
        e_map.insert("eqnames".to_string(), Cell::String(var_names.join(" ")));
        e_map.insert("N".to_string(), Cell::Number(t_f));
        e_map.insert("ll".to_string(), Cell::Number(ll));
        e_map.insert("fpe".to_string(), Cell::Number(fpe));
        e_map.insert("detsig_ml".to_string(), Cell::Number(det_sig));
        e_map.insert("aic".to_string(), Cell::Number(aic));
        e_map.insert("hqic".to_string(), Cell::Number(hqic));
        e_map.insert("sbic".to_string(), Cell::Number(sbic));
        for eq in 0..k_vars {
            e_map.insert(format!("r2_{}", eq + 1), Cell::Number(eq_r2[eq]));
            e_map.insert(format!("chi2_{}", eq + 1), Cell::Number(eq_chi2[eq]));
            e_map.insert(format!("p_{}", eq + 1), Cell::Number(eq_p[eq]));
        }
        self.e_results = e_map;
        let mut sig_flat = Vec::with_capacity(k_vars * k_vars);
        for row in &sigma_ml {
            sig_flat.extend_from_slice(row);
        }
        self.e_matrices.clear();
        let mut sample_mask = vec![false; ds_nrows];
        for &t in &sample_t {
            sample_mask[orig_rows[t]] = true;
        }
        self.e_sample = Some(sample_mask);
        self.last_regression = None;
        self.last_capm = None;
        self.last_arima = None;
        self.last_arch = None;
        self.last_dsge = None;
        self.last_choice_model = None;
        self.last_irt = None;
        self.last_dif = None;
        self.last_fmm = None;
        self.last_erm = None;
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_mat);
        self.e_matrices
            .insert("Sigma".to_string(), StataMatrix::new(k_vars, k_vars, sig_flat));
        self.b_coefs = Some(bmap);
        self.se_coefs = Some(semap);
        Ok(())
    }
}
