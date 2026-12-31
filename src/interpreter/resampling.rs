use super::*;
use crate::output::{print, println};

impl Interpreter {

    pub(super) fn exec_bootstrap(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("bootstrap requires ': command'".to_string());
        };
        let bs_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("bootstrap requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(bs_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut do_bca = false;
        let mut fweights_varlist: Option<String> = None;
        let mut iweights_varlist: Option<String> = None;
        let mut idcluster_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "rep", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["idcluster"]) {
                idcluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st"]) {
                strata_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["fweights", "fweight", "fw"]) {
                fweights_varlist = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["iweights", "iweight", "iw"]) {
                iweights_varlist = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if opt.eq_ignore_ascii_case("bca") {
                do_bca = true;
            } else if opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("dots")
                || opt.eq_ignore_ascii_case("nowarn")
                || opt.eq_ignore_ascii_case("noheader")
                || opt.eq_ignore_ascii_case("nolegend")
                || parse_paren_option(&opt, &["level", "size"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("bootstrap option is not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let orig_panel_var = self.panel_var.clone();
        let orig_time_var = self.time_var.clone();
        let n_orig = orig_ds.row_count();
        if n_orig < 2 {
            return Err("bootstrap requires at least 2 observations".to_string());
        }

        // Pre-create sequential idcluster variable before initial command run if needed
        if let (Some(ref cvar), Some(ref idc)) = (&cluster_var, &idcluster_var) {
            if orig_ds.variable_index(idc).is_none() {
                let ccol = orig_ds.column_index(cvar)?;
                let mut cmap: std::collections::BTreeMap<crate::xt::PanelKey, i64> =
                    std::collections::BTreeMap::new();
                let mut id_cells = Vec::with_capacity(n_orig);
                for row in &orig_ds.rows {
                    if let Some(pk) = crate::xt::PanelKey::from_cell(&row[ccol]) {
                        let next_id = (cmap.len() + 1) as i64;
                        let cid = *cmap.entry(pk).or_insert(next_id);
                        id_cells.push(Cell::Number(cid as f64));
                    } else {
                        id_cells.push(Cell::Missing);
                    }
                }
                let mut init_ds = orig_ds.clone();
                init_ds.add_variable(idc.clone(), VariableType::Long, id_cells)?;
                self.dataset = Some(init_ds);
            }
        }
        // Run command once on original data to get observed statistics
        let init_res = self.exec_command(cmd, true);
        self.dataset = Some(orig_ds.clone());
        self.panel_var = orig_panel_var.clone();
        self.time_var = orig_time_var.clone();
        init_res?;
        let orig_reg = self.last_regression.clone();
        let orig_e_results = self.e_results.clone();
        let exp_trimmed = exp_str.trim();
        let exp_specs = if exp_trimmed.is_empty() || exp_trimmed == "_b" {
            Vec::new()
        } else {
            parse_exp_list(exp_trimmed)?
        };
        let (names, obs_vals, exprs_opt): (Vec<String>, Vec<f64>, Option<Vec<String>>) =
            if exp_specs.is_empty() {
                let reg = orig_reg
                    .as_ref()
                    .ok_or_else(|| "bootstrap: no estimation results found and no exp_list specified".to_string())?;
                (reg.param_names(), reg.coefs.clone(), None)
            } else {
                let mut ns = Vec::with_capacity(exp_specs.len());
                let mut vs = Vec::with_capacity(exp_specs.len());
                let mut es = Vec::with_capacity(exp_specs.len());
                for (idx, (n, e)) in exp_specs.into_iter().enumerate() {
                    let env = self.scalar_env();
                    let v = evaluate(&e, &env)?.as_number().unwrap_or(f64::NAN);
                    let nm = if n.starts_with("_stat_") {
                        format!("_bs_{}", idx + 1)
                    } else {
                        n
                    };
                    ns.push(nm);
                    vs.push(v);
                    es.push(e);
                }
                (ns, vs, Some(es))
            };
        let k = names.len();

        // Precompute cluster/strata index groups if requested
        let cluster_groups: Option<Vec<Vec<usize>>> = if let Some(ref cvar) = cluster_var {
            let ccol = orig_ds.column_index(cvar)?;
            let mut map: std::collections::BTreeMap<crate::xt::PanelKey, Vec<usize>> =
                std::collections::BTreeMap::new();
            for (r, row) in orig_ds.rows.iter().enumerate() {
                if let Some(pk) = crate::xt::PanelKey::from_cell(&row[ccol]) {
                    map.entry(pk).or_default().push(r);
                }
            }
            Some(map.into_values().collect())
        } else {
            None
        };
        let strata_groups: Option<Vec<Vec<usize>>> = if cluster_groups.is_none() {
            if let Some(ref svar) = strata_var {
                let scol = orig_ds.column_index(svar)?;
                let mut map: HashMap<String, Vec<usize>> = HashMap::new();
                for (r, row) in orig_ds.rows.iter().enumerate() {
                    let key = format!("{:?}", row[scol]);
                    map.entry(key).or_default().push(r);
                }
                let mut groups: Vec<Vec<usize>> = map.into_values().collect();
                groups.sort_by_key(|g| g[0]);
                Some(groups)
            } else {
                None
            }
        } else {
            None
        };

        let draw_idx = |rng: &RefCell<crate::rng::Mt64>, upper: usize| -> usize {
            let u = (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };

        if fweights_varlist.is_some() && iweights_varlist.is_some() {
            return Err(rc_err(198, "fweights() and iweights() may not be combined"));
        }
        let fw_cols: Option<Vec<usize>> = match &fweights_varlist {
            Some(vl) => Some(expand_varlist_columns(&orig_ds, vl)?),
            None => None,
        };
        let iw_cols: Option<Vec<usize>> = match &iweights_varlist {
            Some(vl) => Some(expand_varlist_columns(&orig_ds, vl)?),
            None => None,
        };
        let eff_reps = fw_cols
            .as_ref()
            .or(iw_cols.as_ref())
            .map(|v| v.len())
            .unwrap_or(reps);
        let (cmd_main, cmd_opts) = split_comma(cmd);
        let mut samples: Vec<Vec<f64>> = Vec::with_capacity(eff_reps);
        for rep_idx in 0..eff_reps {
            let rep_ok = if let Some(ref icols) = iw_cols {
                let wvar_name = &orig_ds.variables[icols[rep_idx]].name;
                let weighted_cmd = if cmd_opts.trim().is_empty() {
                    format!("{} [iweight={wvar_name}]", cmd_main.trim())
                } else {
                    format!("{} [iweight={wvar_name}], {}", cmd_main.trim(), cmd_opts.trim())
                };
                self.dataset = Some(orig_ds.clone());
                self.exec_command(&weighted_cmd, true).is_ok()
            } else {
                let mut boot_rows = Vec::with_capacity(n_orig);
                let mut id_cells_opt: Option<Vec<Cell>> = None;
                if let Some(ref fcols) = fw_cols {
                    let wcol = fcols[rep_idx];
                    for (r, row) in orig_ds.rows.iter().enumerate() {
                        let w = row[wcol].as_number().unwrap_or(0.0).round() as isize;
                        for _ in 0..w.max(0) {
                            boot_rows.push(orig_ds.rows[r].clone());
                        }
                    }
                } else if let Some(ref groups) = cluster_groups {
                    let g_cnt = groups.len();
                    if idcluster_var.is_some() {
                        let mut id_cells = Vec::with_capacity(n_orig);
                        for draw_i in 0..g_cnt {
                            let g_idx = draw_idx(&self.rng_state, g_cnt);
                            let new_id = Cell::Number((draw_i + 1) as f64);
                            for &r in &groups[g_idx] {
                                boot_rows.push(orig_ds.rows[r].clone());
                                id_cells.push(new_id.clone());
                            }
                        }
                        id_cells_opt = Some(id_cells);
                    } else {
                        for _ in 0..g_cnt {
                            let g_idx = draw_idx(&self.rng_state, g_cnt);
                            for &r in &groups[g_idx] {
                                boot_rows.push(orig_ds.rows[r].clone());
                            }
                        }
                    }
                } else if let Some(ref groups) = strata_groups {
                    for grp in groups {
                        let ng = grp.len();
                        for _ in 0..ng {
                            let pick = grp[draw_idx(&self.rng_state, ng)];
                            boot_rows.push(orig_ds.rows[pick].clone());
                        }
                    }
                } else {
                    for _ in 0..n_orig {
                        let pick = draw_idx(&self.rng_state, n_orig);
                        boot_rows.push(orig_ds.rows[pick].clone());
                    }
                }
                let mut boot_ds = orig_ds.clone();
                boot_ds.rows = boot_rows;
                if let (Some(ref idc), Some(id_cells)) = (&idcluster_var, id_cells_opt) {
                    if boot_ds.variable_index(idc).is_some() {
                        let _ = boot_ds.drop_variable(idc);
                    }
                    let _ = boot_ds.add_variable(idc.clone(), VariableType::Long, id_cells);
                }
                self.dataset = Some(boot_ds);
                self.exec_command(cmd, true).is_ok()
            };
            if !rep_ok {
                continue;
            }
            let rep_vals: Option<Vec<f64>> = if let Some(ref exprs) = exprs_opt {
                let env = self.scalar_env();
                let mut rv = Vec::with_capacity(k);
                let mut ok = true;
                for e in exprs {
                    if let Ok(cell) = evaluate(e, &env) {
                        if let Some(v) = cell.as_number() {
                            rv.push(v);
                            continue;
                        }
                    }
                    ok = false;
                    break;
                }
                if ok { Some(rv) } else { None }
            } else if let Some(ref reg) = self.last_regression {
                if reg.coefs.len() == k {
                    Some(reg.coefs.clone())
                } else {
                    None
                }
            } else {
                None
            };
            if let Some(rv) = rep_vals {
                samples.push(rv);
            }
        }

        // Restore original dataset
        self.dataset = Some(orig_ds.clone());
        self.panel_var = orig_panel_var.clone();
        self.time_var = orig_time_var.clone();
        let n_reps = samples.len();
        if n_reps < 2 {
            return Err(format!("bootstrap failed: only {n_reps} successful replications"));
        }

        // Compute mean, bias, and sample covariance across replications
        let mut mean_bs = vec![0.0; k];
        for s in &samples {
            for j in 0..k {
                mean_bs[j] += s[j];
            }
        }
        for v in &mut mean_bs {
            *v /= n_reps as f64;
        }
        let mut v_bs = vec![vec![0.0; k]; k];
        for s in &samples {
            for j in 0..k {
                let dj = s[j] - mean_bs[j];
                for l in 0..k {
                    v_bs[j][l] += dj * (s[l] - mean_bs[l]);
                }
            }
        }
        let denom = (n_reps - 1) as f64;
        for row in &mut v_bs {
            for val in row.iter_mut() {
                *val /= denom;
            }
        }
        let se_bs: Vec<f64> = (0..k).map(|j| v_bs[j][j].max(0.0).sqrt()).collect();
        let bias_bs: Vec<f64> = (0..k).map(|j| mean_bs[j] - obs_vals[j]).collect();

        // Compute Normal, Percentile, BC, and (optional) BCa confidence intervals
        let alpha = 1.0 - self.level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let pct_fn = |sorted: &[f64], q: f64| -> f64 {
            let qc = q.clamp(0.0, 1.0);
            let pos = qc * ((sorted.len() - 1) as f64);
            let lo = pos.floor() as usize;
            let hi = (lo + 1).min(sorted.len() - 1);
            sorted[lo] + (pos - lo as f64) * (sorted[hi] - sorted[lo])
        };
        let mut a_jk = vec![0.0; k];
        if do_bca && n_orig >= 3 {
            let mut jk_vals: Vec<Vec<f64>> = Vec::with_capacity(n_orig);
            for skip in 0..n_orig {
                let mut ds_j = orig_ds.clone();
                ds_j.rows.remove(skip);
                self.dataset = Some(ds_j);
                if self.exec_command(cmd, true).is_ok() {
                    if let Some(ref exprs) = exprs_opt {
                        let env = self.scalar_env();
                        let rv: Vec<f64> = exprs.iter().map(|e| evaluate(e, &env).ok().and_then(|c| c.as_number()).unwrap_or(f64::NAN)).collect();
                        if rv.iter().all(|v| v.is_finite()) { jk_vals.push(rv); }
                    } else if let Some(ref r) = self.last_regression {
                        if r.coefs.len() == k && r.coefs.iter().all(|v| v.is_finite()) { jk_vals.push(r.coefs.clone()); }
                    }
                }
            }
            self.dataset = Some(orig_ds.clone());
            self.panel_var = orig_panel_var.clone();
            self.time_var = orig_time_var.clone();
            if jk_vals.len() >= 2 {
                let nj = jk_vals.len() as f64;
                for j in 0..k {
                    let m = jk_vals.iter().map(|r| r[j]).sum::<f64>() / nj;
                    let num: f64 = jk_vals.iter().map(|r| (m - r[j]).powi(3)).sum();
                    let den: f64 = jk_vals.iter().map(|r| (m - r[j]).powi(2)).sum();
                    if den > 0.0 {
                        a_jk[j] = num / (6.0 * den.powf(1.5));
                    }
                }
            }
        }
        let mut ci_normal = vec![vec![0.0; k]; 2];
        let mut ci_pct = vec![vec![0.0; k]; 2];
        let mut ci_bc = vec![vec![0.0; k]; 2];
        let mut ci_bca = vec![vec![0.0; k]; 2];
        for j in 0..k {
            ci_normal[0][j] = obs_vals[j] - zcrit * se_bs[j];
            ci_normal[1][j] = obs_vals[j] + zcrit * se_bs[j];
            let mut col: Vec<f64> = samples.iter().map(|s| s[j]).collect();
            col.sort_by(|a, b| a.total_cmp(b));
            ci_pct[0][j] = pct_fn(&col, alpha / 2.0);
            ci_pct[1][j] = pct_fn(&col, 1.0 - alpha / 2.0);
            let lt = col.iter().filter(|&&v| v < obs_vals[j]).count() as f64;
            let p0 = (lt / (n_reps as f64)).clamp(1e-6, 1.0 - 1e-6);
            let z0 = crate::regression::normal_inv_cdf(p0);
            let p_bc_lo = crate::regression::normal_cdf(2.0 * z0 - zcrit);
            let p_bc_hi = crate::regression::normal_cdf(2.0 * z0 + zcrit);
            ci_bc[0][j] = pct_fn(&col, p_bc_lo);
            ci_bc[1][j] = pct_fn(&col, p_bc_hi);
            let a = a_jk[j];
            let al = z0 + (-zcrit);
            let ah = z0 + zcrit;
            let q_lo = crate::regression::normal_cdf(z0 + al / (1.0 - a * al).max(1e-6));
            let q_hi = crate::regression::normal_cdf(z0 + ah / (1.0 - a * ah).max(1e-6));
            ci_bca[0][j] = pct_fn(&col, q_lo);
            ci_bca[1][j] = pct_fn(&col, q_hi);
        }

        // Save bootstrap replications dataset if saving(...) requested
        if let Some(ref spath) = saving_path {
            let fname = if spath.to_ascii_lowercase().ends_with(".dta") {
                spath.clone()
            } else {
                format!("{spath}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            if full_path.exists() && !saving_replace {
                return Err(format!("file {} already exists; specify replace", full_path.display()));
            }
            let vars: Vec<VariableMeta> = names
                .iter()
                .map(|nm| VariableMeta {
                    name: if exprs_opt.is_some() {
                        nm.clone()
                    } else {
                        sanitize_stat_varname("_b", nm)
                    },
                    storage_type: VariableType::Float,
                    format: "%9.0g".to_string(),
                    label: String::new(),
                    value_label: String::new(),
                })
                .collect();
            let rows: Vec<Vec<Cell>> = samples
                .iter()
                .map(|rv| rv.iter().map(|&v| Cell::Number(v)).collect())
                .collect();
            let mut bs_ds = orig_ds.clone();
            bs_ds.variables = vars;
            bs_ds.rows = rows;
            bs_ds.value_labels.clear();
            bs_ds.characteristics.clear();
            bs_ds.sort_order.clear();
            bs_ds.sort_preserve_tags.clear();
            {
                use dta::stata::dta::characteristic::CharacteristicTarget;
                let _ = bs_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "N",
                    &n_orig.to_string(),
                );
                let _ = bs_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "command",
                    cmd,
                );
                let _ = bs_ds.set_characteristic(
                    CharacteristicTarget::Dataset,
                    "prefix",
                    "bootstrap",
                );
                for (j, nm) in names.iter().enumerate() {
                    let vn = bs_ds.variables[j].name.clone();
                    let _ = bs_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn.clone()),
                        "observed",
                        &format!("{:.17e}", obs_vals[j]),
                    );
                    let exp_val = match &exprs_opt {
                        Some(exprs) => exprs[j].clone(),
                        None => format!("_b[{nm}]"),
                    };
                    let _ = bs_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn.clone()),
                        "exp",
                        &exp_val,
                    );
                    let _ = bs_ds.set_characteristic(
                        CharacteristicTarget::Variable(vn),
                        "coleq",
                        "",
                    );
                }
            }
            bs_ds.to_dta(&full_path)?;
        }

        // Populate e() results, b_coefs, se_coefs, and last_regression
        if exprs_opt.is_none() && orig_reg.is_some() {
            self.e_results = orig_e_results;
        }
        let n_bs_obs = orig_reg.as_ref().map(|r| r.n_obs).unwrap_or(n_orig);
        self.e_results.insert("N".to_string(), Cell::Number(n_bs_obs as f64));
        self.e_results.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("reps".to_string(), Cell::Number(reps as f64));
        self.e_results.insert("vce".to_string(), Cell::String("bootstrap".to_string()));
        self.e_results.insert("vcetype".to_string(), Cell::String("Bootstrap".to_string()));
        self.e_results.insert("prefix".to_string(), Cell::String("bootstrap".to_string()));
        self.last_irt = None;
        if let Some(ref g) = cluster_groups {
            self.e_results.insert("N_clust".to_string(), Cell::Number(g.len() as f64));
        }

        let to_mat2 = |m: &[Vec<f64>]| StataMatrix {
            rows: m.len(),
            cols: k,
            data: m.iter().flat_map(|r| r.iter().copied()).collect(),
            row_names: vec!["ll".to_string(), "ul".to_string()],
            col_names: names.clone(),
            row_eqs: vec![String::new(); 2],
            col_eqs: vec![String::new(); k],
        };
        self.e_matrices.clear();
        self.e_sample = None;
        self.e_matrices
            .insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        self.e_matrices
            .insert("V".to_string(), sq_to_matrix(&v_bs, &names));
        self.e_matrices
            .insert("b_bs".to_string(), vec_to_row_matrix(&mean_bs, &names));
        self.e_matrices
            .insert("bias".to_string(), vec_to_row_matrix(&bias_bs, &names));
        self.e_matrices
            .insert("se".to_string(), vec_to_row_matrix(&se_bs, &names));
        self.e_matrices.insert("ci_normal".to_string(), to_mat2(&ci_normal));
        self.e_matrices.insert("ci_percentile".to_string(), to_mat2(&ci_pct));
        self.e_matrices.insert("ci_bc".to_string(), to_mat2(&ci_bc));
        if do_bca {
            self.e_matrices.insert("ci_bca".to_string(), to_mat2(&ci_bca));
        }

        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for (j, name) in names.iter().enumerate() {
            b_map.insert(name.clone(), obs_vals[j]);
            se_map.insert(name.clone(), se_bs[j]);
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);

        let wald_opt = if let Some(ref reg) = orig_reg {
            let df_m = reg.df_m;
            if df_m > 0 && df_m <= k && exprs_opt.is_none() {
                let mut rm = vec![vec![0.0; k]; df_m];
                for (j, row) in rm.iter_mut().enumerate() { row[j] = 1.0; }
                crate::regression::wald_stat(&obs_vals, &v_bs, &rm, &vec![0.0; df_m]).ok()
            } else {
                None
            }
        } else {
            None
        };
        if let Some(w) = wald_opt {
            let df_m = orig_reg.as_ref().map(|r| r.df_m).unwrap_or(k) as f64;
            self.e_results.insert("chi2".to_string(), Cell::Number(w));
            self.e_results.insert("df_m".to_string(), Cell::Number(df_m));
            self.e_results.insert("p".to_string(), Cell::Number(chi2_sf(w, df_m)));
        }
        if let Some(mut reg) = orig_reg.clone() {
            if reg.coefs.len() == k && exprs_opt.is_none() {
                reg.coefs = obs_vals.clone();
                reg.ses = se_bs.clone();
                reg.vcov = v_bs;
                reg.chi2 = wald_opt;
                self.last_regression = Some(reg);
            }
        }

        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            let is_xtlogit_fe = exprs_opt.is_none()
                && (self.e_results.get("cmd").map(format_cell_for_display).as_deref() == Some("xtlogit")
                    || self.e_results.get("cmd2").map(format_cell_for_display).as_deref() == Some("xtlogit"))
                && self.e_results.get("model").map(format_cell_for_display).as_deref() == Some("fe");
            let hdr_title = if is_xtlogit_fe {
                "Conditional fixed-effects logistic regression"
            } else {
                "Bootstrap results"
            };
            println!("{hdr_title:<48}Number of obs   = {:>9}", fmt_int_commas(n_bs_obs));
            println!("{:<48}Replications    = {:>9}", "", n_reps);
            if exprs_opt.is_none() {
                if let (Some(Cell::String(ivar)), Some(ng)) = (
                    self.e_results.get("ivar"),
                    self.e_results.get("N_g").and_then(Cell::as_number),
                ) {
                    let gmin = self.e_results.get("g_min").and_then(Cell::as_number).unwrap_or(0.0);
                    let gavg = self.e_results.get("g_avg").and_then(Cell::as_number).unwrap_or(0.0);
                    let gmax = self.e_results.get("g_max").and_then(Cell::as_number).unwrap_or(0.0);
                    let show_ivar = if ivar.starts_with("__xtbs_id_") {
                        cluster_var.as_deref().unwrap_or(ivar.as_str())
                    } else {
                        ivar.as_str()
                    };
                    println!(
                        "{:<48}Number of groups = {:>8}",
                        format!("Group variable: {show_ivar}"),
                        fmt_int_commas(ng.round() as usize)
                    );
                    println!("{:<48}Obs per group:", "");
                    println!("{:<48}             min = {:>8}", "", gmin.round() as usize);
                    println!("{:<48}             avg = {:>8.1}", "", gavg);
                    println!("{:<48}             max = {:>8}", "", gmax.round() as usize);
                }
            }
            if let (Some(reg), Some(w)) = (&orig_reg, wald_opt) {
                let wp = crate::regression::chi2_sf(w, reg.df_m as f64);
                println!("{:<48}Wald chi2({})    = {:>9.2}", "", reg.df_m, w);
                println!("{:<48}Prob > chi2     = {:>9.4}", "", wp);
                if let Some(ll) = reg.ll {
                    println!("Log likelihood = {ll:.5}");
                }
                if matches!(reg.kind, ModelKind::Ols) {
                    println!("{:<48}R-squared       = {:>9.4}", "", reg.r2);
                    println!("{:<48}Adj R-squared   = {:>9.4}", "", reg.r2_a);
                    println!("{:<48}Root MSE        = {:>9.4}", "", reg.rmse);
                }
            }
            if let (Some(ref cvar), Some(ref g)) = (&cluster_var, &cluster_groups) {
                let show_cvar = if is_xtlogit_fe {
                    self.e_results
                        .get("ivar")
                        .map(format_cell_for_display)
                        .filter(|v| !v.starts_with("__xtbs_id_"))
                        .unwrap_or_else(|| cvar.clone())
                } else {
                    cvar.clone()
                };
                println!(
                    "                               (Replications based on {} clusters in {show_cvar})",
                    g.len()
                );
            }
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "", "Observed", "Bootstrap", "z", "P>|z|", fmt_level(self.level)
            );
            println!("{:>24} {:>10}", "", "Normal-based");
            println!("{}", "-".repeat(78));
            for (j, name) in names.iter().enumerate() {
                let (b, se) = (obs_vals[j], se_bs[j]);
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!(
                    "{name:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(ci_normal[0][j], 9), fmt_g(ci_normal[1][j], 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    pub(super) fn exec_bstat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use dta::stata::dta::characteristic::CharacteristicTarget;
        let (main, options) = split_comma(rest);
        let mut stat_mat_name: Option<String> = None;
        let mut n_obs_opt: Option<usize> = None;
        let mut level_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["stat"]) {
                stat_mat_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_obs_opt = inner.trim().parse::<usize>().ok();
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level_opt = inner.trim().parse::<f64>().ok();
            } else if matches!(opt.to_ascii_lowercase().as_str(), "noheader" | "nolegend" | "coeflegend" | "all" | "normal" | "percentile" | "bc" | "bca" | "title")
                || parse_paren_option(&opt, &["title"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("bstat option not implemented: {opt}"));
            }
        }
        let main_trim = main.trim();
        let using_re_pos = main_trim
            .to_ascii_lowercase()
            .find(" using ")
            .map(|p| (p, p + 7))
            .or_else(|| {
                if main_trim.to_ascii_lowercase().starts_with("using ") {
                    Some((0, 6))
                } else {
                    None
                }
            });
        let (using_path, varlist_str) = if let Some((pos, after_pos)) = using_re_pos {
            let before = main_trim[..pos].trim();
            let after = main_trim[after_pos..].trim();
            let raw_path = strip_macro_quotes(after).to_string();
            (Some(raw_path), before)
        } else {
            (None, main_trim)
        };
        let owned_ds;
        let ds: &Dataset = if let Some(p) = using_path {
            let fname = if p.to_ascii_lowercase().ends_with(".dta") {
                p
            } else {
                format!("{p}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            owned_ds = Dataset::from_dta(&full_path)?;
            &owned_ds
        } else {
            self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?
        };
        let n_reps = ds.row_count();
        let char_n_obs = ds.characteristics.iter()
            .find(|c| c.target() == &CharacteristicTarget::Dataset && c.name() == "N")
            .and_then(|c| c.value().trim().parse::<usize>().ok());
        let n_obs = n_obs_opt.or(char_n_obs).unwrap_or(n_reps);

        let col_indices: Vec<usize> = if !varlist_str.is_empty() {
            let mut idxs = Vec::new();
            for nm in split_names(varlist_str) {
                idxs.push(ds.column_index(&nm)?);
            }
            idxs
        } else {
            (0..ds.variables.len()).collect()
        };
        let mat_opt = if let Some(mname) = stat_mat_name {
            Some(
                self.matrices
                    .get(&mname)
                    .ok_or_else(|| format!("matrix {mname} not found"))?
                    .clone(),
            )
        } else {
            None
        };
        let k = if let Some(ref mat) = mat_opt {
            mat.cols.min(col_indices.len())
        } else {
            col_indices.len()
        };
        if k == 0 {
            return Err("bstat: no variables found".to_string());
        }

        let mut names = Vec::with_capacity(k);
        let mut obs_vals = Vec::with_capacity(k);
        let mut mean_bs = Vec::with_capacity(k);
        let mut se_bs = Vec::with_capacity(k);
        let mut samples_cols: Vec<Vec<f64>> = Vec::with_capacity(k);
        for (idx_pos, &ci) in col_indices.iter().take(k).enumerate() {
            let vname = &ds.variables[ci].name;
            let disp_name = ds.characteristics.iter()
                .find(|c| c.target() == &CharacteristicTarget::Variable(vname.clone()) && c.name() == "exp")
                .and_then(|c| {
                    let s = c.value().trim();
                    s.strip_prefix("_b[").and_then(|r| r.strip_suffix(']')).map(str::to_string)
                })
                .unwrap_or_else(|| vname.clone());
            let col: Vec<f64> = ds.rows.iter().filter_map(|r| r[ci].as_number()).collect();
            let nf = col.len() as f64;
            let mean = if nf > 0.0 { col.iter().sum::<f64>() / nf } else { f64::NAN };
            let se = if col.len() > 1 {
                (col.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt()
            } else {
                0.0
            };
            let obs = if let Some(ref mat) = mat_opt {
                mat.data[idx_pos]
            } else if let Some(v) = ds.characteristics.iter()
                .find(|c| c.target() == &CharacteristicTarget::Variable(vname.clone()) && c.name() == "observed")
                .and_then(|c| c.value().trim().parse::<f64>().ok())
            {
                v
            } else {
                mean
            };
            names.push(disp_name);
            obs_vals.push(obs);
            mean_bs.push(mean);
            se_bs.push(se);
            samples_cols.push(col);
        }

        // Compute bootstrap VCE matrix
        let mut v_bs = vec![vec![0.0; k]; k];
        if n_reps > 1 {
            for r in 0..n_reps {
                let mut dev = Vec::with_capacity(k);
                let mut ok = true;
                for j in 0..k {
                    if let Some(v) = ds.rows[r][col_indices[j]].as_number() {
                        dev.push(v - mean_bs[j]);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    for a in 0..k {
                        for b in 0..k {
                            v_bs[a][b] += dev[a] * dev[b];
                        }
                    }
                }
            }
            let denom = (n_reps - 1) as f64;
            for row in &mut v_bs {
                for v in row.iter_mut() {
                    *v /= denom;
                }
            }
        }
        let level = level_opt.unwrap_or(self.level);
        let alpha = 1.0 - level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let wald_df = if k > 1 && names.last().map(|s| s == "_cons").unwrap_or(false) {
            k - 1
        } else {
            k
        };
        let wald_opt = if wald_df > 0 && n_reps > 1 {
            let mut rm = vec![vec![0.0; k]; wald_df];
            for (j, row) in rm.iter_mut().enumerate() {
                row[j] = 1.0;
            }
            crate::regression::wald_stat(&obs_vals, &v_bs, &rm, &vec![0.0; wald_df]).ok()
        } else {
            None
        };
        let cmd_char: Option<String> = ds
            .characteristics
            .iter()
            .find(|c| c.target() == &CharacteristicTarget::Dataset && c.name() == "command")
            .map(|c| c.value().trim().to_string())
            .filter(|s| !s.is_empty())
            .or_else(|| {
                self.e_results.get("command").and_then(|c| match c {
                    Cell::String(s) if !s.trim().is_empty() => Some(s.trim().to_string()),
                    _ => None,
                })
            })
            .or_else(|| {
                self.e_results.get("cmdline").and_then(|c| match c {
                    Cell::String(s) if !s.trim().is_empty() => Some(s.trim().to_string()),
                    _ => None,
                })
            });
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            println!("{:<48}Number of obs   = {:>9}", "Bootstrap results", fmt_int_commas(n_obs));
            println!("{:<48}Replications    = {:>9}", "", n_reps);
            if let Some(w) = wald_opt {
                let wp = crate::regression::chi2_sf(w, wald_df as f64);
                println!("{:<48}Wald chi2({})    = {:>9.2}", "", wald_df, w);
                println!("{:<48}Prob > chi2     = {:>9.4}", "", wp);
            }
            if let Some(ref cstr) = cmd_char {
                println!();
                println!("{:>12}: {cstr}", "Command");
            }
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "", "Observed", "Bootstrap", "z", "P>|z|", fmt_level(level)
            );
            println!("{}", "-".repeat(78));
            for j in 0..k {
                let obs = obs_vals[j];
                let se = se_bs[j];
                let z = if se > 0.0 { obs / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    names[j], fmt_g(obs, 9), fmt_g(se, 9), z, p, fmt_g(obs - zcrit * se, 9), fmt_g(obs + zcrit * se, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        let bias_bs: Vec<f64> = (0..k).map(|j| mean_bs[j] - obs_vals[j]).collect();
        self.e_results.insert("N".to_string(), Cell::Number(n_obs as f64));
        self.e_results.insert("N_reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("reps".to_string(), Cell::Number(n_reps as f64));
        self.e_results.insert("cmd".to_string(), Cell::String("bstat".to_string()));
        self.e_matrices.insert("b".to_string(), vec_to_row_matrix(&obs_vals, &names));
        self.e_matrices.insert("V".to_string(), sq_to_matrix(&v_bs, &names));
        self.e_matrices.insert("b_bs".to_string(), vec_to_row_matrix(&mean_bs, &names));
        self.e_matrices.insert("bias".to_string(), vec_to_row_matrix(&bias_bs, &names));
        self.e_matrices.insert("se".to_string(), vec_to_row_matrix(&se_bs, &names));
        let _ = samples_cols;
        Ok(())
    }

    pub(super) fn exec_bayesboot(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("bayesboot requires ': command'".to_string());
        };
        let bb_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        let (_, options) = split_comma(bb_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "rep", "r"]) {
                reps = inner.trim().parse::<usize>().map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(inner.trim().parse::<u64>().map_err(|_| format!("invalid seed({inner})"))?);
            } else if opt.eq_ignore_ascii_case("nodots") || opt.eq_ignore_ascii_case("dots") {
                // accepted
            } else {
                return Err(format!("bayesboot option not implemented: {opt}"));
            }
        }
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        self.exec_command(cmd, true)?;
        let reg = self.last_regression.clone().ok_or_else(|| "bayesboot requires an estimation command".to_string())?;
        let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
        let names = reg.param_names();
        let obs = reg.coefs.clone();
        let k = obs.len();
        let est_rows: Vec<usize> = reg.sample_mask.iter().enumerate().filter_map(|(i, &b)| if b { Some(i) } else { None }).collect();
        let n = est_rows.len();
        let mut x_rows: Vec<Vec<f64>> = Vec::with_capacity(n);
        let mut y_v: Vec<f64> = Vec::with_capacity(n);
        for &r in &est_rows {
            let mut xr = Vec::with_capacity(k);
            for t in &reg.terms { xr.push(t.eval(&ds.rows[r]).unwrap_or(0.0)); }
            if !reg.noconstant { xr.push(1.0); }
            x_rows.push(xr);
            y_v.push(ds.rows[r][reg.depvar_col].as_number().unwrap_or(0.0));
        }
        // Rubin (1981) Bayesian bootstrap: i.i.d. Exp(1) weights
        let mut samples: Vec<Vec<f64>> = Vec::with_capacity(reps);
        for _ in 0..reps {
            let mut xwx = vec![vec![0.0; k]; k];
            let mut xwy = vec![0.0; k];
            for i in 0..n {
                let u = ((self.rng_state.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64)).max(1e-15);
                let w = -u.ln();
                for a in 0..k {
                    xwy[a] += w * x_rows[i][a] * y_v[i];
                    for c in a..k { xwx[a][c] += w * x_rows[i][a] * x_rows[i][c]; }
                }
            }
            symmetrize_from_upper(&mut xwx);
            if let Ok(b) = crate::regression::solve_linear_system(&xwx, &xwy) {
                samples.push(b);
            }
        }
        let nr = samples.len();
        let mut mean_bb = vec![0.0; k];
        for s in &samples { for j in 0..k { mean_bb[j] += s[j]; } }
        for v in &mut mean_bb { *v /= nr as f64; }
        let mut v_bb = vec![vec![0.0; k]; k];
        for s in &samples {
            for a in 0..k {
                for c in 0..k { v_bb[a][c] += (s[a] - mean_bb[a]) * (s[c] - mean_bb[c]) / ((nr - 1).max(1) as f64); }
            }
        }
        let se_bb: Vec<f64> = (0..k).map(|j| v_bb[j][j].max(0.0).sqrt()).collect();
        let df_m = reg.df_m;
        let mut rm = vec![vec![0.0; k]; df_m];
        for (j, row) in rm.iter_mut().enumerate() { row[j] = 1.0; }
        let wald = crate::regression::wald_stat(&obs, &v_bb, &rm, &vec![0.0; df_m]).unwrap_or(0.0);
        if !quiet {
            use super::coef_table::{fmt_g, fmt_int_commas, fmt_level};
            let zcrit = crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0);
            println!("{:<48}Number of obs   = {:>9}", "Bayesian bootstrap", fmt_int_commas(n));
            println!("{:<48}Replications    = {:>9}", "Observation prior: Improper", nr);
            println!("{:<48}Wald chi2({})    = {:>9.2}", "", df_m, wald);
            println!("{:<48}Prob > chi2     = {:>9.4}", "", crate::regression::chi2_sf(wald, df_m as f64));
            println!("{:<48}R-squared       = {:>9.4}", "", reg.r2);
            println!("{:<48}Adj R-squared   = {:>9.4}", "", reg.r2_a);
            println!("{:<48}Root MSE        = {:>9.4}", "", reg.rmse);
            println!("{}", "-".repeat(78));
            println!(
                "{:>12}   {:>11} {:>10} {:>7} {:>8}     [{}% conf. interval]",
                "", "Observed", "Bootstrap", "z", "P>|z|", fmt_level(self.level)
            );
            println!("{}", "-".repeat(78));
            for j in 0..k {
                let (b, se) = (obs[j], se_bb[j]);
                let z = if se > 0.0 { b / se } else { f64::NAN };
                let p = 2.0 * (1.0 - crate::regression::normal_cdf(z.abs()));
                println!(
                    "{:>12}   {:>11} {:>10} {:>7.2} {:>8.3} {:>11} {:>11}",
                    names[j], fmt_g(b, 9), fmt_g(se, 9), z, p, fmt_g(b - zcrit * se, 9), fmt_g(b + zcrit * se, 9)
                );
            }
            println!("{}", "-".repeat(78));
        }
        Ok(())
    }

    pub(super) fn exec_simulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("simulate requires ': command'".to_string());
        };
        let sim_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("simulate requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(sim_part);
        let mut reps: usize = 50;
        let mut seed_opt: Option<u64> = None;
        let mut nodots = false;
        let mut noisily = false;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut saving_double = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["reps", "rep", "r"]) {
                reps = inner
                    .trim()
                    .parse::<usize>()
                    .map_err(|_| format!("invalid reps({inner})"))?;
            } else if let Some(inner) = parse_paren_option(&opt, &["seed", "rseed"]) {
                seed_opt = Some(
                    inner
                        .trim()
                        .parse::<u64>()
                        .map_err(|_| format!("invalid seed({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                for sopt in split_option_tokens(sopts) {
                    if sopt.eq_ignore_ascii_case("replace") {
                        saving_replace = true;
                    } else if sopt.eq_ignore_ascii_case("double") {
                        saving_double = true;
                    }
                }
            } else if opt.eq_ignore_ascii_case("nodots") {
                nodots = true;
            } else if opt.eq_ignore_ascii_case("dots") {
                nodots = false;
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else {
                return Err(format!("simulate option is not implemented: {opt}"));
            }
        }
        let saving_full_path = if let Some(ref spath) = saving_path {
            let fname = if spath.to_ascii_lowercase().ends_with(".dta") {
                spath.clone()
            } else {
                format!("{spath}.dta")
            };
            let full_path = self.resolve_path(&fname)?;
            if full_path.exists() && !saving_replace {
                return Err(crate::errors::rc_err(
                    602,
                    format!("file {} already exists; specify replace", full_path.display()),
                ));
            }
            Some(full_path)
        } else {
            None
        };
        if let Some(s) = seed_opt {
            self.rng_state.borrow_mut().reseed(s);
        }
        let exp_trimmed = exp_str.trim();
        let needs_pilot = exp_trimmed.is_empty()
            || exp_trimmed
                .split_whitespace()
                .any(|t| t == "_b" || t == "_se");
        let exp_specs = if needs_pilot {
            let saved_ds = self.dataset.clone();
            let saved_rng = self.rng_state.borrow().clone();
            let saved_reg = self.last_regression.clone();
            let saved_b = self.b_coefs.clone();
            let saved_se = self.se_coefs.clone();
            let saved_e = self.e_results.clone();
            let saved_em = self.e_matrices.clone();
            let saved_r = self.r_results.clone();
            let saved_rm = self.r_matrices.clone();
            let pilot_res = self.exec_command(cmd, true);
            let specs_res = pilot_res.and_then(|_| self.collect_prefix_specs(exp_trimmed));
            *self.rng_state.borrow_mut() = saved_rng;
            self.dataset = saved_ds;
            self.last_regression = saved_reg;
            self.b_coefs = saved_b;
            self.se_coefs = saved_se;
            self.e_results = saved_e;
            self.e_matrices = saved_em;
            self.r_results = saved_r;
            self.r_matrices = saved_rm;
            specs_res?
        } else {
            parse_exp_list(exp_trimmed)?
        };
        if exp_specs.is_empty() {
            return Err("simulate requires at least one expression in exp_list".to_string());
        }

        if !quiet {
            use super::coef_table::fmt_int_commas;
            let label_w = exp_specs
                .iter()
                .map(|(n, _)| n.len())
                .max()
                .unwrap_or(0)
                .max("Command".len())
                .max(12);
            println!();
            println!("{:>label_w$}: {cmd}", "Command");
            for (name, expr) in &exp_specs {
                println!("{name:>label_w$}: {expr}");
            }
            println!();
            if !nodots {
                println!("Simulations ({}):", fmt_int_commas(reps));
            }
        }

        let storage_type = if saving_double {
            VariableType::Double
        } else {
            VariableType::Float
        };
        let vars: Vec<VariableMeta> = exp_specs
            .iter()
            .map(|(name, expr)| VariableMeta {
                name: name.clone(),
                storage_type,
                format: default_format(storage_type).to_string(),
                value_label: String::new(),
                label: expr.clone(),
            })
            .collect();
        let mut rows: Vec<Vec<Cell>> = Vec::with_capacity(reps);
        let mut ok_reps = 0usize;
        for rep_idx in 0..reps {
            self.exec_command(cmd, !noisily)?;
            ok_reps += 1;
            let env = self.scalar_env();
            let mut row = Vec::with_capacity(vars.len());
            for (_, expr) in &exp_specs {
                let cell = evaluate(expr, &env).unwrap_or(Cell::Missing);
                row.push(cell);
            }
            rows.push(row);
            if !quiet && !nodots {
                print!(".");
                let done = rep_idx + 1;
                if done % 50 == 0 || done == reps {
                    let pad = if done % 50 == 0 { 0 } else { 50 - (done % 50) };
                    println!("{}{done:>6}", " ".repeat(pad));
                }
            }
        }
        let mut sim_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: String::new(),
            timestamp: None,
            variables: vars,
            rows,
            value_labels: Vec::new(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };
        {
            use dta::stata::dta::characteristic::CharacteristicTarget;
            let _ = sim_ds.set_characteristic(CharacteristicTarget::Dataset, "command", cmd);
            let _ = sim_ds.set_characteristic(CharacteristicTarget::Dataset, "prefix", "simulate");
            for (name, expr) in &exp_specs {
                let _ = sim_ds.set_characteristic(
                    CharacteristicTarget::Variable(name.clone()),
                    "exp",
                    expr,
                );
            }
        }
        if let Some(ref full_path) = saving_full_path {
            sim_ds.to_dta(full_path)?;
        }
        self.dataset = Some(sim_ds);
        self.r_results.clear();
        self.r_results
            .insert("N_reps".to_string(), Cell::Number(ok_reps as f64));
        self.r_results
            .insert("reps".to_string(), Cell::Number(reps as f64));
        if !quiet {
            println!("Simulate completed ({ok_reps} / {reps} replications)");
        }
        Ok(())
    }

    pub(super) fn exec_bsample(&mut self, rest: &str) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (size_s, qualifiers) = split_qualifiers(main)?;
        let mut cluster_var: Option<String> = None;
        let mut strata_var: Option<String> = None;
        let mut idcluster_var: Option<String> = None;
        let mut weight_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl", "clu", "clus", "clust", "cluste"]) {
                cluster_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["strata", "st", "str", "stra", "strat"]) {
                strata_var = Some(inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["idcluster", "idcl"]) {
                idcluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["weight", "w"]) {
                weight_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("bsample option is not implemented: {opt}"));
            }
        }
        let size_expr = size_s.trim();
        let (mask, n_orig) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let n = ds.row_count();
            if n == 0 {
                return Err("no observations".to_string());
            }
            (self.selected_mask(ds, &qualifiers)?, n)
        };
        let draw_idx = |rng: &RefCell<crate::rng::Mt64>, upper: usize| -> usize {
            let u = (rng.borrow_mut().next_u64() >> 11) as f64 / ((1u64 << 53) as f64);
            ((u * (upper as f64)).floor() as usize).min(upper - 1)
        };
        let eval_size_for = |ds: &Dataset, grp: &[usize]| -> Result<usize, String> {
            if size_expr.is_empty() {
                return Ok(grp.len());
            }
            let mut env = self.scalar_env();
            env.dataset = Some(ds);
            env.row = grp.first().copied();
            env.group_rows = Some(grp);
            env.group_size = Some(grp.len());
            let v = evaluate(size_expr, &env)?
                .as_number()
                .ok_or_else(|| "bsample sample size must be numeric".to_string())?;
            Ok(v.round().max(0.0) as usize)
        };
        let mut weights = vec![0i64; n_orig];
        let mut new_rows = Vec::with_capacity(n_orig);
        let mut new_idcluster: Vec<Cell> = Vec::new();
        {
            let ds = self.dataset.as_ref().unwrap();
            let eligible: Vec<usize> = mask.iter().enumerate().filter_map(|(i, &k)| if k { Some(i) } else { None }).collect();
            if eligible.is_empty() {
                return Err("no observations".to_string());
            }
            if let Some(ref cvar) = cluster_var {
                let ccol = ds.column_index(cvar)?;
                let strata_groups: Vec<Vec<usize>> = if let Some(ref svar) = strata_var {
                    let scol = ds.column_index(svar)?;
                    let mut smap: HashMap<String, Vec<usize>> = HashMap::new();
                    for &r in &eligible {
                        smap.entry(format!("{:?}", ds.rows[r][scol])).or_default().push(r);
                    }
                    let mut sgroups: Vec<Vec<usize>> = smap.into_values().collect();
                    sgroups.sort_by_key(|g| g[0]);
                    sgroups
                } else {
                    vec![eligible.clone()]
                };
                let mut next_cluster_id = 1usize;
                for sgrp in &strata_groups {
                    let mut map: HashMap<String, Vec<usize>> = HashMap::new();
                    for &r in sgrp {
                        map.entry(format!("{:?}", ds.rows[r][ccol])).or_default().push(r);
                    }
                    let mut groups: Vec<Vec<usize>> = map.into_values().collect();
                    groups.sort_by_key(|g| g[0]);
                    let g_cnt = groups.len();
                    let draw_g = if size_expr.is_empty() {
                        g_cnt
                    } else {
                        eval_size_for(ds, sgrp)?
                    };
                    if draw_g > g_cnt {
                        return Err(crate::errors::rc_err(
                            498,
                            "resample size must not be greater than number of clusters".to_string(),
                        ));
                    }
                    for _ in 0..draw_g {
                        let g_idx = draw_idx(&self.rng_state, g_cnt);
                        for &r in &groups[g_idx] {
                            weights[r] += 1;
                            if weight_var.is_none() {
                                new_rows.push(ds.rows[r].clone());
                                if idcluster_var.is_some() {
                                    new_idcluster.push(Cell::Number(next_cluster_id as f64));
                                }
                            }
                        }
                        next_cluster_id += 1;
                    }
                }
            } else if let Some(ref svar) = strata_var {
                let scol = ds.column_index(svar)?;
                let mut map: HashMap<String, Vec<usize>> = HashMap::new();
                for &r in &eligible {
                    map.entry(format!("{:?}", ds.rows[r][scol])).or_default().push(r);
                }
                let mut groups: Vec<Vec<usize>> = map.into_values().collect();
                groups.sort_by_key(|g| g[0]);
                for grp in &groups {
                    let ng = grp.len();
                    let draw_n = eval_size_for(ds, grp)?;
                    for _ in 0..draw_n {
                        let pick = grp[draw_idx(&self.rng_state, ng)];
                        weights[pick] += 1;
                        if weight_var.is_none() {
                            new_rows.push(ds.rows[pick].clone());
                        }
                    }
                }
            } else {
                let draw_n = eval_size_for(ds, &eligible)?;
                let ne = eligible.len();
                for _ in 0..draw_n {
                    let pick = eligible[draw_idx(&self.rng_state, ne)];
                    weights[pick] += 1;
                    if weight_var.is_none() {
                        new_rows.push(ds.rows[pick].clone());
                    }
                }
            }
        }
        let ds = self.dataset.as_mut().unwrap();
        if let Some(wname) = weight_var {
            let wcol = ds.column_index(&wname)?;
            for (r, &w) in weights.iter().enumerate() {
                ds.rows[r][wcol] = Cell::Number(w as f64);
            }
            return Ok(());
        }
        ds.rows = new_rows;
        if let Some(id_name) = idcluster_var {
            if ds.variable_index(&id_name).is_some() {
                let _ = ds.drop_variable(&id_name);
            }
            ds.add_variable(id_name, VariableType::Long, new_idcluster)?;
        }
        Ok(())
    }

    pub(super) fn exec_expandcl(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        use super::coef_table::fmt_int_commas;
        use std::cmp::Ordering;
        use std::collections::BTreeMap;

        #[derive(Clone, Debug)]
        enum ClusterKey {
            Num(f64),
            Missing,
            ExtMissing(i32),
            Str(String),
        }

        impl PartialEq for ClusterKey {
            fn eq(&self, other: &Self) -> bool {
                self.cmp(other) == Ordering::Equal
            }
        }
        impl Eq for ClusterKey {}
        impl PartialOrd for ClusterKey {
            fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
                Some(self.cmp(other))
            }
        }
        impl Ord for ClusterKey {
            fn cmp(&self, other: &Self) -> Ordering {
                match (self, other) {
                    (ClusterKey::Num(a), ClusterKey::Num(b)) => {
                        let a_norm = if *a == 0.0 { 0.0 } else { *a };
                        let b_norm = if *b == 0.0 { 0.0 } else { *b };
                        a_norm.total_cmp(&b_norm)
                    }
                    (ClusterKey::Num(_), _) => Ordering::Less,
                    (_, ClusterKey::Num(_)) => Ordering::Greater,
                    (ClusterKey::Missing, ClusterKey::Missing) => Ordering::Equal,
                    (ClusterKey::Missing, _) => Ordering::Less,
                    (_, ClusterKey::Missing) => Ordering::Greater,
                    (ClusterKey::ExtMissing(a), ClusterKey::ExtMissing(b)) => a.cmp(b),
                    (ClusterKey::ExtMissing(_), _) => Ordering::Less,
                    (_, ClusterKey::ExtMissing(_)) => Ordering::Greater,
                    (ClusterKey::Str(a), ClusterKey::Str(b)) => a.cmp(b),
                }
            }
        }

        let (main, options) = split_comma(rest);
        let mut cluster_opt: Option<String> = None;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(
                &opt,
                &["cl", "clu", "clus", "clust", "cluste", "cluster"],
            ) {
                cluster_opt = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["g", "ge", "gen", "gene", "gener", "genera", "generat", "generate"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else {
                return Err(crate::errors::rc_err(
                    198,
                    format!("expandcl option is not implemented: {opt}"),
                ));
            }
        }
        let cluster_raw = cluster_opt
            .filter(|s| !s.is_empty())
            .ok_or_else(|| crate::errors::rc_err(198, "option cluster() required"))?;
        let gen_name = gen_var
            .filter(|s| !s.is_empty())
            .ok_or_else(|| crate::errors::rc_err(198, "option generate() required"))?;
        if gen_name.split_whitespace().count() != 1 {
            return Err(crate::errors::rc_err(
                198,
                "option generate() requires a single variable name",
            ));
        }

        let main = main.trim().strip_prefix('=').unwrap_or(main.trim()).trim();
        let (expr_str, qualifiers) = split_qualifiers(main)?;
        let expr_str = expr_str.trim();
        if expr_str.is_empty() {
            return Err(crate::errors::rc_err(
                198,
                "expandcl requires an expression",
            ));
        }

        let (
            orig_count,
            new_id_vals,
            extra_rows,
            extra_id_vals,
            n_missing,
            n_nonint,
            n_neg,
            n_zero,
        ) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
            if dataset.variable_index(&gen_name).is_some() {
                return Err(crate::errors::rc_err(
                    110,
                    format!("variable {gen_name} already defined"),
                ));
            }
            let cluster_cols: Vec<usize> = cluster_raw
                .split_whitespace()
                .map(|v| dataset.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            if cluster_cols.is_empty() {
                return Err(crate::errors::rc_err(198, "option cluster() required"));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let orig_count = dataset.row_count();

            // Group selected observations by cluster(varlist) in sorted key order.
            let mut groups: BTreeMap<Vec<ClusterKey>, Vec<usize>> = BTreeMap::new();
            for (r, &selected) in mask.iter().enumerate() {
                if !selected {
                    continue;
                }
                let key: Vec<ClusterKey> = cluster_cols
                    .iter()
                    .map(|&c| match &dataset.rows[r][c] {
                        Cell::Number(v) => {
                            if v.is_nan() {
                                ClusterKey::Missing
                            } else {
                                ClusterKey::Num(*v)
                            }
                        }
                        Cell::Missing => ClusterKey::Missing,
                        Cell::ExtendedMissing(mv) => ClusterKey::ExtMissing(i32::from(mv.code())),
                        Cell::String(s) => ClusterKey::Str(s.clone()),
                    })
                    .collect();
                groups.entry(key).or_default().push(r);
            }

            let mut new_id_vals = vec![Cell::Missing; orig_count];
            let mut extra_rows: Vec<Vec<Cell>> = Vec::new();
            let mut extra_id_vals: Vec<Cell> = Vec::new();
            let mut n_missing = 0usize;
            let mut n_nonint = 0usize;
            let mut n_neg = 0usize;
            let mut n_zero = 0usize;
            let mut next_id = 1usize;

            for grp in groups.into_values() {
                let mut cluster_k: Option<Option<i64>> = None;
                for &r in &grp {
                    let env = self.row_env(dataset, r);
                    let cell = evaluate(expr_str, &env)?;
                    let k_opt = match cell {
                        Cell::Number(v) if v.is_finite() => {
                            let rounded = v.round();
                            if v != rounded {
                                n_nonint += 1;
                            }
                            let ki = rounded as i64;
                            if ki < 0 {
                                n_neg += 1;
                            } else if ki == 0 {
                                n_zero += 1;
                            }
                            Some(ki)
                        }
                        Cell::Number(_) | Cell::Missing | Cell::ExtendedMissing(_) => {
                            n_missing += 1;
                            None
                        }
                        Cell::String(_) => {
                            return Err(crate::errors::rc_err(
                                109,
                                "expandcl expression must be numeric",
                            ));
                        }
                    };
                    match cluster_k {
                        None => cluster_k = Some(k_opt),
                        Some(prev) if prev != k_opt => {
                            return Err(crate::errors::rc_err(
                                198,
                                "expression must be constant within cluster",
                            ));
                        }
                        Some(_) => {}
                    }
                }
                let copies = match cluster_k.flatten() {
                    Some(k) if k > 1 => k as usize,
                    _ => 1usize,
                };
                let extra_needed = (copies - 1)
                    .checked_mul(grp.len())
                    .and_then(|n| orig_count.checked_add(extra_rows.len())?.checked_add(n));
                if extra_needed.is_none_or(|total| total > self.options.max_obs) {
                    return Err(format!(
                        "expandcl would exceed observation limit ({})",
                        self.options.max_obs
                    ));
                }
                let first_id = next_id;
                next_id += 1;
                for &r in &grp {
                    new_id_vals[r] = Cell::Number(first_id as f64);
                }
                for _ in 1..copies {
                    let cid = next_id;
                    next_id += 1;
                    for &r in &grp {
                        extra_rows.push(dataset.rows[r].clone());
                        extra_id_vals.push(Cell::Number(cid as f64));
                    }
                }
            }

            (
                orig_count,
                new_id_vals,
                extra_rows,
                extra_id_vals,
                n_missing,
                n_nonint,
                n_neg,
                n_zero,
            )
        };

        let created = extra_rows.len();
        if orig_count + created > self.options.max_obs {
            return Err(format!(
                "expandcl would exceed observation limit ({})",
                self.options.max_obs
            ));
        }

        let dataset = self.dataset.as_mut().unwrap();
        if created > 0 {
            dataset.rows.extend(extra_rows);
            dataset.sort_order.clear();
        }
        let mut all_ids = new_id_vals;
        all_ids.extend(extra_id_vals);
        dataset.add_variable(gen_name, VariableType::Long, all_ids)?;

        if !quiet {
            if n_missing > 0 {
                println!(
                    "({} missing counts ignored; observations not deleted)",
                    fmt_int_commas(n_missing)
                );
            }
            if n_nonint > 0 {
                println!(
                    "({} noninteger counts rounded to integer)",
                    fmt_int_commas(n_nonint)
                );
            }
            if n_neg > 0 {
                println!(
                    "({} negative counts ignored; observations not deleted)",
                    fmt_int_commas(n_neg)
                );
            }
            if n_zero > 0 {
                println!(
                    "({} zero counts ignored; observations not deleted)",
                    fmt_int_commas(n_zero)
                );
            }
            println!("({} observations created)", fmt_int_commas(created));
        }
        Ok(())
    }

    pub(super) fn collect_prefix_specs(&self, exp_str: &str) -> Result<Vec<(String, String)>, String> {
        let trimmed = exp_str.trim();
        let mut specs: Vec<(String, String)> = Vec::new();
        if trimmed.is_empty() {
            if let Some(ref reg) = self.last_regression {
                for name in reg.param_names() {
                    let vname = sanitize_stat_varname("_b", &name);
                    specs.push((vname, format!("_b[{name}]")));
                }
            } else if !self.r_results.is_empty() {
                let mut keys: Vec<String> = self
                    .r_results
                    .iter()
                    .filter(|(_, v)| v.as_number().is_some())
                    .map(|(k, _)| k.clone())
                    .collect();
                keys.sort();
                for k in keys {
                    specs.push((k.clone(), format!("r({k})")));
                }
            }
            return Ok(specs);
        }

        // Tokenize top-level items: `_b`, `_se`, `name=expr`, `(expr)`
        let mut tokens: Vec<String> = Vec::new();
        let mut cur = String::new();
        let mut depth = 0usize;
        let mut in_quotes = false;
        for ch in trimmed.chars() {
            match ch {
                '"' => {
                    in_quotes = !in_quotes;
                    cur.push(ch);
                }
                '(' | '[' if !in_quotes => {
                    depth += 1;
                    cur.push(ch);
                }
                ')' | ']' if !in_quotes => {
                    depth = depth.saturating_sub(1);
                    cur.push(ch);
                }
                c if c.is_whitespace() && depth == 0 && !in_quotes => {
                    if !cur.trim().is_empty() {
                        tokens.push(cur.trim().to_string());
                        cur.clear();
                    }
                }
                _ => cur.push(ch),
            }
        }
        if !cur.trim().is_empty() {
            tokens.push(cur.trim().to_string());
        }

        // Merge `name = expr` if spaces appeared around `=`
        let mut merged: Vec<String> = Vec::new();
        let mut idx = 0usize;
        while idx < tokens.len() {
            if idx + 2 < tokens.len() && tokens[idx + 1] == "=" {
                merged.push(format!("{}={}", tokens[idx], tokens[idx + 2]));
                idx += 3;
            } else if idx + 1 < tokens.len()
                && (tokens[idx].ends_with('=') || tokens[idx + 1].starts_with('='))
            {
                merged.push(format!("{}{}", tokens[idx], tokens[idx + 1]));
                idx += 2;
            } else {
                merged.push(tokens[idx].clone());
                idx += 1;
            }
        }

        let mut auto_idx = 0usize;
        for tok in merged {
            if tok == "_b" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_b", &name);
                        specs.push((vname, format!("_b[{name}]")));
                    }
                } else if let Some(ref bmap) = self.b_coefs {
                    let mut keys: Vec<&String> = bmap.keys().collect();
                    keys.sort();
                    for name in keys {
                        let vname = sanitize_stat_varname("_b", name);
                        specs.push((vname, format!("_b[{name}]")));
                    }
                }
            } else if tok == "_se" {
                if let Some(ref reg) = self.last_regression {
                    for name in reg.param_names() {
                        let vname = sanitize_stat_varname("_se", &name);
                        specs.push((vname, format!("_se[{name}]")));
                    }
                } else if let Some(ref semap) = self.se_coefs {
                    let mut keys: Vec<&String> = semap.keys().collect();
                    keys.sort();
                    for name in keys {
                        let vname = sanitize_stat_varname("_se", name);
                        specs.push((vname, format!("_se[{name}]")));
                    }
                }
            } else if let Some(eq_pos) = find_top_level_char(&tok, '=') {
                let lhs = tok[..eq_pos].trim().to_string();
                let rhs = tok[eq_pos + 1..].trim().to_string();
                specs.push((lhs, rhs));
            } else {
                auto_idx += 1;
                specs.push((format!("_stat_{auto_idx}"), tok));
            }
        }
        Ok(specs)
    }

    pub(super) fn exec_statsby(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("statsby requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("statsby requires a command after ':'".to_string());
        }
        let (exp_str, options) = split_comma(prefix_part);
        let mut by_vars: Vec<String> = Vec::new();
        let mut include_missing = false;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut include_total = false;
        let mut include_subsets = false;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                let (vars_part, by_opts) = split_comma(&inner);
                by_vars = split_names(vars_part);
                if by_opts.to_ascii_lowercase().contains("missing") {
                    include_missing = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if opt.eq_ignore_ascii_case("total") {
                include_total = true;
            } else if opt.eq_ignore_ascii_case("subsets") || opt.eq_ignore_ascii_case("subset") {
                include_subsets = true;
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("verbose")
                || opt.eq_ignore_ascii_case("nolegend")
                || opt.eq_ignore_ascii_case("forcedrop")
                || opt.eq_ignore_ascii_case("force")
                || parse_paren_option(&opt, &["dots", "basepop"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("statsby option is not implemented: {opt}"));
            }
        }

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let by_cols: Vec<usize> = by_vars
            .iter()
            .map(|v| orig_ds.column_index(v))
            .collect::<Result<Vec<_>, _>>()?;

        // Group row indices by unique combinations of by_vars in sorted order
        let mut row_order: Vec<usize> = (0..orig_ds.rows.len())
            .filter(|&r| {
                include_missing || by_cols.iter().all(|&c| !orig_ds.rows[r][c].is_missing())
            })
            .collect();
        row_order.sort_by(|&a, &b| {
            for &c in &by_cols {
                let ord = compare_cells(&orig_ds.rows[a][c], &orig_ds.rows[b][c]);
                if ord != std::cmp::Ordering::Equal {
                    return ord;
                }
            }
            a.cmp(&b)
        });

        let mut groups: Vec<(Vec<Cell>, Vec<usize>)> = Vec::new();
        if by_cols.is_empty() {
            groups.push((Vec::new(), row_order));
        } else {
            let mut idx = 0usize;
            while idx < row_order.len() {
                let first_r = row_order[idx];
                let key: Vec<Cell> = by_cols.iter().map(|&c| orig_ds.rows[first_r][c].clone()).collect();
                let mut g_rows = vec![first_r];
                idx += 1;
                while idx < row_order.len() {
                    let r = row_order[idx];
                    let same = by_cols.iter().enumerate().all(|(k, &c)| {
                        compare_cells(&orig_ds.rows[r][c], &key[k]) == std::cmp::Ordering::Equal
                    });
                    if !same {
                        break;
                    }
                    g_rows.push(r);
                    idx += 1;
                }
                groups.push((key, g_rows));
            }
        }
        if include_subsets && !by_cols.is_empty() {
            let n_by = by_cols.len();
            if n_by > 16 {
                return Err(rc_err(
                    198,
                    "statsby: too many variables in by() for option subsets",
                ));
            }
            // Add proper non-empty subsets (e.g. for (a, b): (a, .), (., b))
            if n_by > 1 {
                for mask in (1usize..(1 << n_by) - 1).rev() {
                    let active_idx: Vec<usize> =
                        (0..n_by).filter(|&b| (mask & (1 << b)) != 0).collect();
                    let active_cols: Vec<usize> = active_idx.iter().map(|&i| by_cols[i]).collect();
                    let mut sub_order: Vec<usize> = (0..orig_ds.rows.len())
                        .filter(|&r| {
                            include_missing
                                || by_cols.iter().all(|&c| !orig_ds.rows[r][c].is_missing())
                        })
                        .collect();
                    sub_order.sort_by(|&a, &b| {
                        for &c in &active_cols {
                            let ord = compare_cells(&orig_ds.rows[a][c], &orig_ds.rows[b][c]);
                            if ord != std::cmp::Ordering::Equal {
                                return ord;
                            }
                        }
                        a.cmp(&b)
                    });
                    let mut idx = 0usize;
                    while idx < sub_order.len() {
                        let first_r = sub_order[idx];
                        let sub_key: Vec<Cell> = active_cols
                            .iter()
                            .map(|&c| orig_ds.rows[first_r][c].clone())
                            .collect();
                        let mut g_rows = vec![first_r];
                        idx += 1;
                        while idx < sub_order.len() {
                            let r = sub_order[idx];
                            let same = active_cols.iter().enumerate().all(|(k, &c)| {
                                compare_cells(&orig_ds.rows[r][c], &sub_key[k])
                                    == std::cmp::Ordering::Equal
                            });
                            if !same {
                                break;
                            }
                            g_rows.push(r);
                            idx += 1;
                        }
                        let mut full_key: Vec<Cell> = by_cols
                            .iter()
                            .map(|&c| {
                                if is_string_type(orig_ds.variables[c].storage_type) {
                                    Cell::String(String::new())
                                } else {
                                    Cell::Missing
                                }
                            })
                            .collect();
                        for (pos, &bi) in active_idx.iter().enumerate() {
                            full_key[bi] = sub_key[pos].clone();
                        }
                        groups.push((full_key, g_rows));
                    }
                }
            }
            // Finally the overall total row (all by_vars missing)
            let total_key: Vec<Cell> = by_cols
                .iter()
                .map(|&c| {
                    if is_string_type(orig_ds.variables[c].storage_type) {
                        Cell::String(String::new())
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            groups.push((total_key, (0..orig_ds.rows.len()).collect()));
        } else if include_total && !by_cols.is_empty() {
            let total_key: Vec<Cell> = by_cols
                .iter()
                .map(|&c| {
                    if is_string_type(orig_ds.variables[c].storage_type) {
                        Cell::String(String::new())
                    } else {
                        Cell::Missing
                    }
                })
                .collect();
            groups.push((total_key, (0..orig_ds.rows.len()).collect()));
        }

        // Run command once on full dataset (or first group) to discover _b/_se/r() schema
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::with_capacity(groups.len());
        for (key_cells, g_rows) in &groups {
            let mut sub_ds = orig_ds.clone();
            sub_ds.rows = g_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
            self.dataset = Some(sub_ds);
            let ok = self.exec_command(cmd, !noisily).is_ok();
            if specs.is_none() && ok {
                let discovered = self.collect_prefix_specs(exp_str)?;
                if !discovered.is_empty() {
                    specs = Some(discovered);
                }
            }
            let mut out_row = key_cells.clone();
            if let Some(ref sp) = specs {
                if ok {
                    let env = self.scalar_env();
                    for (_, expr) in sp {
                        out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                    }
                } else {
                    for _ in sp {
                        out_row.push(Cell::Missing);
                    }
                }
            }
            out_rows.push(out_row);
        }

        let specs = specs.ok_or_else(|| "statsby could not determine statistics to collect".to_string())?;
        // Pad any early rows created before specs were discovered
        let target_cols = by_cols.len() + specs.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let mut out_vars: Vec<VariableMeta> = by_cols
            .iter()
            .map(|&c| orig_ds.variables[c].clone())
            .collect();
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }

        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("statsby: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("      Command: {cmd}");
            for (vname, expr) in &specs {
                let mut compact = expr.replace(" ", "");
                if compact.starts_with('(') && compact.ends_with(')') && compact.len() > 2 {
                    compact = compact[1..compact.len() - 1].to_string();
                }
                println!("{:>13}: {compact}", vname);
            }
            if !by_vars.is_empty() {
                println!("           By: {}", by_vars.join(" "));
            }
            println!();
        }
        Ok(())
    }

    pub(super) fn exec_rolling(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let Some(colon_pos) = find_top_level_char(rest, ':') else {
            return Err("rolling requires ': command'".to_string());
        };
        let prefix_part = rest[..colon_pos].trim();
        let cmd = rest[colon_pos + 1..].trim();
        if cmd.is_empty() {
            return Err("rolling requires a command after ':'".to_string());
        }
        let (exp_and_qual, options) = split_comma(prefix_part);
        let (exp_str, qualifiers) = split_qualifiers(exp_and_qual)?;

        let mut window_opt: Option<i64> = None;
        let mut recursive = false;
        let mut rrecursive = false;
        let mut stepsize: i64 = 1;
        let mut start_opt: Option<i64> = None;
        let mut end_opt: Option<i64> = None;
        let mut keep_var: Option<(String, bool)> = None;
        let mut saving_path: Option<String> = None;
        let mut saving_replace = false;
        let mut reject_expr: Option<String> = None;
        let mut noisily = false;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["window", "w"]) {
                window_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid window({inner})"))?,
                );
            } else if opt.eq_ignore_ascii_case("recursive") {
                recursive = true;
            } else if opt.eq_ignore_ascii_case("rrecursive") {
                rrecursive = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stepsize", "step"]) {
                stepsize = inner
                    .trim()
                    .parse::<i64>()
                    .map_err(|_| format!("invalid stepsize({inner})"))?
                    .max(1);
            } else if let Some(inner) = parse_paren_option(&opt, &["start"]) {
                start_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid start({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["end"]) {
                end_opt = Some(
                    inner
                        .trim()
                        .parse::<i64>()
                        .map_err(|_| format!("invalid end({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["keep"]) {
                let (kvar, kopts) = split_comma(&inner);
                let use_start = kopts.to_ascii_lowercase().contains("start");
                keep_var = Some((kvar.trim().to_string(), use_start));
            } else if let Some(inner) = parse_paren_option(&opt, &["saving"]) {
                let (p, sopts) = split_comma(&inner);
                saving_path = Some(strip_quotes(p.trim()).to_string());
                if sopts.to_ascii_lowercase().contains("replace") {
                    saving_replace = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["reject"]) {
                reject_expr = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("noisily") {
                noisily = true;
            } else if opt.eq_ignore_ascii_case("clear")
                || opt.eq_ignore_ascii_case("nodots")
                || opt.eq_ignore_ascii_case("trace")
                || parse_paren_option(&opt, &["dots"]).is_some()
            {
                // accepted
            } else {
                return Err(format!("rolling option is not implemented: {opt}"));
            }
        }

        let window = window_opt.ok_or_else(|| "rolling requires window(#)".to_string())?;
        if window < 1 {
            return Err("rolling window(#) must be positive".to_string());
        }
        let tname = self
            .time_var
            .clone()
            .ok_or_else(|| "time variable not set (run tsset before rolling)".to_string())?;
        let pname = self.panel_var.clone();

        let orig_ds = self
            .dataset
            .clone()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(&orig_ds, &qualifiers)?;
        let tcol = orig_ds.column_index(&tname)?;
        let pcol = match pname {
            Some(ref pv) => Some(orig_ds.column_index(pv)?),
            None => None,
        };
        let keep_col = match keep_var {
            Some((ref kv, _)) => Some(orig_ds.column_index(kv)?),
            None => None,
        };

        // Partition rows by panel (or single group if no panel_var)
        type PanelSeries = (Option<Cell>, Vec<(i64, usize)>);
        let mut panels: Vec<PanelSeries> = Vec::new();
        if let Some(pc) = pcol {
            let mut order: Vec<usize> = (0..orig_ds.rows.len()).filter(|&r| mask[r]).collect();
            order.sort_by(|&a, &b| compare_cells(&orig_ds.rows[a][pc], &orig_ds.rows[b][pc]));
            let mut idx = 0usize;
            while idx < order.len() {
                let first_r = order[idx];
                let pcell = orig_ds.rows[first_r][pc].clone();
                let mut rows_t = Vec::new();
                while idx < order.len()
                    && compare_cells(&orig_ds.rows[order[idx]][pc], &pcell)
                        == std::cmp::Ordering::Equal
                {
                    let r = order[idx];
                    if let Some(tv) = orig_ds.rows[r][tcol].as_number() {
                        rows_t.push((tv.round() as i64, r));
                    }
                    idx += 1;
                }
                rows_t.sort_by_key(|&(t, _)| t);
                if !rows_t.is_empty() {
                    panels.push((Some(pcell), rows_t));
                }
            }
        } else {
            let mut rows_t: Vec<(i64, usize)> = (0..orig_ds.rows.len())
                .filter(|&r| mask[r])
                .filter_map(|r| {
                    orig_ds.rows[r][tcol]
                        .as_number()
                        .map(|tv| (tv.round() as i64, r))
                })
                .collect();
            rows_t.sort_by_key(|&(t, _)| t);
            if !rows_t.is_empty() {
                panels.push((None, rows_t));
            }
        }

        // Discover schema on full dataset first
        let mut specs: Option<Vec<(String, String)>> = None;
        if self.exec_command(cmd, true).is_ok() {
            let discovered = self.collect_prefix_specs(&exp_str)?;
            if !discovered.is_empty() {
                specs = Some(discovered);
            }
        }

        let mut out_rows: Vec<Vec<Cell>> = Vec::new();
        for (pcell_opt, rows_t) in &panels {
            let t_min = start_opt.unwrap_or(rows_t[0].0);
            let t_max = end_opt.unwrap_or(rows_t[rows_t.len() - 1].0);
            let mut windows: Vec<(i64, i64)> = Vec::new();
            if recursive {
                let mut w_end = t_min + window - 1;
                while w_end <= t_max {
                    windows.push((t_min, w_end));
                    w_end += stepsize;
                }
            } else if rrecursive {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, t_max));
                    w_start += stepsize;
                }
            } else {
                let mut w_start = t_min;
                while w_start + window - 1 <= t_max {
                    windows.push((w_start, w_start + window - 1));
                    w_start += stepsize;
                }
            }

            for (w_start, w_end) in windows {
                let win_rows: Vec<usize> = rows_t
                    .iter()
                    .filter(|&&(t, _)| t >= w_start && t <= w_end)
                    .map(|&(_, r)| r)
                    .collect();
                let mut sub_ds = orig_ds.clone();
                sub_ds.rows = win_rows.iter().map(|&r| orig_ds.rows[r].clone()).collect();
                self.dataset = Some(sub_ds);

                let mut ok = !win_rows.is_empty() && self.exec_command(cmd, !noisily).is_ok();
                if ok {
                    if let Some(ref rej) = reject_expr {
                        let env = self.scalar_env();
                        if let Ok(Cell::Number(v)) = evaluate(rej, &env) {
                            if v != 0.0 {
                                ok = false;
                            }
                        }
                    }
                }
                if specs.is_none() && ok {
                    let discovered = self.collect_prefix_specs(&exp_str)?;
                    if !discovered.is_empty() {
                        specs = Some(discovered);
                    }
                }

                let mut out_row: Vec<Cell> = Vec::new();
                if let Some(ref pc) = pcell_opt {
                    out_row.push(pc.clone());
                }
                out_row.push(Cell::Number(w_start as f64));
                out_row.push(Cell::Number(w_end as f64));
                if let Some(kc) = keep_col {
                    let use_start = keep_var.as_ref().map(|&(_, s)| s).unwrap_or(false);
                    let edge_t = if use_start { w_start } else { w_end };
                    let kcell = rows_t
                        .iter()
                        .find(|&&(t, _)| t == edge_t)
                        .map(|&(_, r)| orig_ds.rows[r][kc].clone())
                        .unwrap_or(Cell::Missing);
                    out_row.push(kcell);
                }
                if let Some(ref sp) = specs {
                    if ok {
                        let env = self.scalar_env();
                        for (_, expr) in sp {
                            out_row.push(evaluate(expr, &env).unwrap_or(Cell::Missing));
                        }
                    } else {
                        for _ in sp {
                            out_row.push(Cell::Missing);
                        }
                    }
                }
                out_rows.push(out_row);
            }
        }

        let specs = specs.ok_or_else(|| "rolling could not determine statistics to collect".to_string())?;
        let mut out_vars: Vec<VariableMeta> = Vec::new();
        if let Some(pc) = pcol {
            out_vars.push(orig_ds.variables[pc].clone());
        }
        out_vars.push(VariableMeta {
            name: "start".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "start of window".to_string(),
        });
        out_vars.push(VariableMeta {
            name: "end".to_string(),
            storage_type: VariableType::Double,
            format: orig_ds.variables[tcol].format.clone(),
            value_label: String::new(),
            label: "end of window".to_string(),
        });
        if let Some(kc) = keep_col {
            out_vars.push(orig_ds.variables[kc].clone());
        }
        for (vname, _) in &specs {
            out_vars.push(VariableMeta {
                name: vname.clone(),
                storage_type: VariableType::Double,
                format: "%9.0g".to_string(),
                value_label: String::new(),
                label: String::new(),
            });
        }
        let target_cols = out_vars.len();
        for row in &mut out_rows {
            while row.len() < target_cols {
                row.push(Cell::Missing);
            }
        }

        let n_wins = out_rows.len();
        let result_ds = Dataset {
            release: Release::V118,
            byte_order: ByteOrder::LittleEndian,
            dataset_label: format!("rolling: {cmd}"),
            timestamp: None,
            variables: out_vars,
            rows: out_rows,
            value_labels: orig_ds.value_labels.clone(),
            characteristics: Vec::new(),
            sort_order: Vec::new(),
            sort_preserve_tags: Vec::new(),
        };

        if let Some(ref spath) = saving_path {
            let mut full_path = self.resolve_path(spath)?;
            if full_path.extension().is_none() {
                full_path.set_extension("dta");
            }
            if full_path.exists() && !saving_replace {
                self.dataset = Some(orig_ds);
                return Err(format!("file {} already exists", full_path.display()));
            }
            result_ds.to_dta(&full_path)?;
            self.dataset = Some(orig_ds);
        } else {
            self.dataset = Some(result_ds);
        }

        if !quiet {
            println!("Rolling replications ({n_wins}) completed");
        }
        Ok(())
    }
}
