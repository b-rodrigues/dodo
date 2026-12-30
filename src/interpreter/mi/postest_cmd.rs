use super::*;
use crate::mi::rubin::{mi_wald_test, rubin_full, SterFile};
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

fn eval_linear_pred(est: &crate::mi::rubin::SterEst, row: &[Cell]) -> Option<f64> {
    let mut xb = 0.0;
    for (j, term) in est.terms.iter().enumerate() {
        xb += term.eval(row)? * est.coefs.get(j).copied()?;
    }
    if !est.noconstant {
        xb += est.coefs.get(est.terms.len()).copied().unwrap_or(0.0);
    }
    Some(xb)
}

fn eval_linear_var(est: &crate::mi::rubin::SterEst, row: &[Cell]) -> Option<f64> {
    let p = est.terms.len() + usize::from(!est.noconstant);
    let mut x = Vec::with_capacity(p);
    for term in &est.terms {
        x.push(term.eval(row)?);
    }
    if !est.noconstant {
        x.push(1.0);
    }
    let mut v = 0.0;
    for i in 0..p {
        for j in 0..p {
            v += x[i] * est.vcov[i][j] * x[j];
        }
    }
    Some(v.max(0.0))
}

impl Interpreter {
    fn run_mi_wald_from_keys(
        &mut self,
        b_key: &str,
        w_key: &str,
        bvar_key: &str,
        rest: &str,
        label: &str,
        quiet: bool,
    ) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest);
        let mut nosmall = false;
        let mut ufmitest = false;
        for opt in split_option_tokens(opt_str) {
            if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            } else if opt.eq_ignore_ascii_case("ufmitest") {
                ufmitest = true;
            } else if opt.eq_ignore_ascii_case("constant") {
                // accepted
            } else if !opt.trim().is_empty() {
                return Err(rc_err(198, format!("option {opt} not allowed in {label}")));
            }
        }
        let test_vars = split_names(main.trim());
        if test_vars.is_empty() {
            return Err(rc_err(
                198,
                format!("{label} requires at least one parameter"),
            ));
        }
        let b_mat = self.e_matrices.get(b_key).cloned().ok_or_else(|| {
            rc_err(
                301,
                format!("{label} requires previous mi estimate results"),
            )
        })?;
        let w_mat = self
            .e_matrices
            .get(w_key)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("{label} requires e({w_key})")))?;
        let bvar_mat = self
            .e_matrices
            .get(bvar_key)
            .cloned()
            .ok_or_else(|| rc_err(301, format!("{label} requires e({bvar_key})")))?;
        let m_f = self
            .e_results
            .get("M_mi")
            .and_then(Cell::as_number)
            .ok_or_else(|| rc_err(301, format!("{label} requires e(M_mi)")))?;
        let df_c = self.e_results.get("df_c_mi").and_then(Cell::as_number);

        let mut idxs = Vec::with_capacity(test_vars.len());
        for tv in &test_vars {
            let pos = b_mat
                .col_names
                .iter()
                .position(|n| n == tv)
                .ok_or_else(|| rc_err(111, format!("{label}: parameter '{tv}' not found")))?;
            idxs.push(pos);
        }
        let k = idxs.len();
        let p_all = b_mat.cols;
        let q_sub: Vec<f64> = idxs.iter().map(|&i| b_mat.data[i]).collect();
        let mut w_sub = vec![vec![0.0; k]; k];
        let mut b_sub = vec![vec![0.0; k]; k];
        for (ii, &ri) in idxs.iter().enumerate() {
            for (jj, &cj) in idxs.iter().enumerate() {
                w_sub[ii][jj] = w_mat.data[ri * p_all + cj];
                b_sub[ii][jj] = bvar_mat.data[ri * p_all + cj];
            }
        }
        let res = mi_wald_test(
            &q_sub,
            &w_sub,
            &b_sub,
            m_f as usize,
            df_c,
            nosmall,
            ufmitest,
        )?;

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("F".to_string(), Cell::Number(res.f_stat));
        self.r_results
            .insert("df".to_string(), Cell::Number(res.df_m as f64));
        self.r_results
            .insert("df_r".to_string(), Cell::Number(res.df_r));
        self.r_results
            .insert("p".to_string(), Cell::Number(res.p_val));
        self.r_results.insert("drop".to_string(), Cell::Number(0.0));
        self.r_results
            .insert("rvi".to_string(), Cell::Number(res.rvi));

        if !quiet {
            if !ufmitest {
                println!("note: assuming equal fractions of missing information.");
            }
            for (i, tv) in test_vars.iter().enumerate() {
                println!(" ({:>2})  {tv} = 0", i + 1);
            }
            println!(
                "       F({:>3}, {:>5.1}) = {:>8.2}",
                res.df_m, res.df_r, res.f_stat
            );
            println!("             Prob > F = {:>8.4}", res.p_val);
        }
        Ok(())
    }

    pub(super) fn exec_mi_test(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.run_mi_wald_from_keys("b_mi", "W_mi", "B_mi", rest, "mi test", quiet)
    }

    pub(super) fn exec_mi_testtransform(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.run_mi_wald_from_keys(
            "b_Q_mi",
            "W_Q_mi",
            "B_Q_mi",
            rest,
            "mi testtransform",
            quiet,
        )
    }

    pub(super) fn exec_mi_predict(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest.trim());
        let using_pos = main
            .find(" using ")
            .ok_or_else(|| rc_err(198, "mi predict requires 'using miestfile'"))?;
        let newvar = main[..using_pos].trim().to_string();
        let ster_raw = main[using_pos + 7..].trim();
        let mut want_stdp = false;
        let mut storecompleted = false;
        for opt in split_option_tokens(opt_str) {
            if opt.eq_ignore_ascii_case("stdp") {
                want_stdp = true;
            } else if opt.eq_ignore_ascii_case("xb") {
                want_stdp = false;
            } else if opt.eq_ignore_ascii_case("storecompleted") {
                storecompleted = true;
            } else if parse_paren_option(
                &opt,
                &[
                    "esample",
                    "equation",
                    "imputations",
                    "nimputations",
                    "estimations",
                ],
            )
            .is_some()
                || opt.eq_ignore_ascii_case("nooffset")
            {
                // accepted
            }
        }
        if !quiet && !want_stdp {
            println!("(option xb assumed; linear prediction)");
        }
        let spath = resolve_ster_path(&self.cwd, ster_raw);
        let ster = SterFile::load(&spath)?;
        let style = self.assert_mi_set()?;
        let base_ds = self.extract_mi_m0_dataset()?;
        let n_base = base_ds.row_count();
        let m_count = ster.ests.len();
        let mut m_preds: Vec<Vec<Option<f64>>> = Vec::with_capacity(m_count);
        let mut m_vars: Vec<Vec<Option<f64>>> = Vec::with_capacity(m_count);

        for est in &ster.ests {
            let comp = self.build_completed_dataset(est.m_id)?;
            let mut ps = Vec::with_capacity(n_base);
            let mut vs = Vec::with_capacity(n_base);
            for r in 0..comp.row_count().min(n_base) {
                ps.push(eval_linear_pred(est, &comp.rows[r]));
                vs.push(eval_linear_var(est, &comp.rows[r]));
            }
            m_preds.push(ps);
            m_vars.push(vs);
        }

        let mut m0_out = Vec::with_capacity(n_base);
        for r in 0..n_base {
            let qs: Vec<f64> = (0..m_count).filter_map(|mi| m_preds[mi][r]).collect();
            let us: Vec<f64> = (0..m_count).filter_map(|mi| m_vars[mi][r]).collect();
            if qs.len() < 2 {
                m0_out.push(Cell::Missing);
                continue;
            }
            let mf = qs.len() as f64;
            let qbar = qs.iter().sum::<f64>() / mf;
            if want_stdp {
                let w = us.iter().sum::<f64>() / (us.len().max(1) as f64);
                let b = qs.iter().map(|&v| (v - qbar) * (v - qbar)).sum::<f64>() / (mf - 1.0);
                m0_out.push(Cell::Number((w + (1.0 + 1.0 / mf) * b).max(0.0).sqrt()));
            } else {
                m0_out.push(Cell::Number(qbar));
            }
        }

        // Write output variable into m=0 (and m>0 if storecompleted in flong)
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mut full_col = vec![Cell::Missing; ds.row_count()];
        match style {
            MiStyle::Wide => {
                full_col = m0_out;
            }
            MiStyle::Mlong | MiStyle::Flong => {
                let m_col = ds.column_index("_mi_m")?;
                let id_col = ds.column_index("_mi_id")?;
                let m_id_to_idx: HashMap<usize, usize> = ster
                    .ests
                    .iter()
                    .enumerate()
                    .map(|(idx, e)| (e.m_id, idx))
                    .collect();
                for (r_idx, row) in ds.rows.iter().enumerate() {
                    let mv = row[m_col].as_number().unwrap_or(0.0).round() as usize;
                    let id1 = row[id_col].as_number().unwrap_or(0.0).round() as usize;
                    if id1 >= 1 && id1 <= n_base {
                        if mv == 0 {
                            full_col[r_idx] = m0_out[id1 - 1].clone();
                        } else if storecompleted {
                            if let Some(&eidx) = m_id_to_idx.get(&mv) {
                                let val_opt = if want_stdp {
                                    m_vars[eidx][id1 - 1].map(f64::sqrt)
                                } else {
                                    m_preds[eidx][id1 - 1]
                                };
                                if let Some(v) = val_opt {
                                    full_col[r_idx] = Cell::Number(v);
                                }
                            }
                        }
                    }
                }
            }
            MiStyle::Flongsep(_) => {
                let id_col = ds.variable_index("_mi_id");
                for (r_idx, row) in ds.rows.iter().enumerate() {
                    let id1 = id_col
                        .and_then(|c| row[c].as_number())
                        .map(|v| v.round() as usize)
                        .unwrap_or(r_idx + 1);
                    if id1 >= 1 && id1 <= n_base {
                        full_col[r_idx] = m0_out[id1 - 1].clone();
                    }
                }
            }
        }
        if let Some(vc) = ds.variable_index(&newvar) {
            for (r, c) in full_col.into_iter().enumerate() {
                ds.rows[r][vc] = c;
            }
        } else {
            ds.add_variable(newvar, VariableType::Double, full_col)?;
        }
        Ok(())
    }

    pub(super) fn exec_mi_predictnl(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (main, opt_str) = split_comma(rest.trim());
        let eq_pos = main.find('=').ok_or_else(|| {
            rc_err(
                198,
                "mi predictnl requires 'newvar = pnl_exp using miestfile'",
            )
        })?;
        let newvar = main[..eq_pos].trim().to_string();
        let after_eq = main[eq_pos + 1..].trim();
        let using_pos = after_eq
            .find(" using ")
            .ok_or_else(|| rc_err(198, "mi predictnl requires 'using miestfile'"))?;
        let pnl_exp = after_eq[..using_pos].trim().to_ascii_lowercase();
        let ster_raw = after_eq[using_pos + 7..].trim();

        let mut ci_vars: Option<(String, String)> = None;
        let mut fmi_var: Option<String> = None;
        let mut df_var: Option<String> = None;
        let mut se_var: Option<String> = None;
        let mut rvi_var: Option<String> = None;
        let mut level = 95.0;
        let mut nosmall = false;
        for opt in split_option_tokens(opt_str) {
            if let Some(inner) = parse_paren_option(&opt, &["ci"]) {
                let parts = split_names(&inner);
                if parts.len() == 2 {
                    ci_vars = Some((parts[0].clone(), parts[1].clone()));
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["fmi"]) {
                fmi_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["df"]) {
                df_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["se"]) {
                se_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["rvi"]) {
                rvi_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level"]) {
                level = inner.trim().parse::<f64>().unwrap_or(95.0);
            } else if opt.eq_ignore_ascii_case("nosmall") {
                nosmall = true;
            }
        }

        let spath = resolve_ster_path(&self.cwd, ster_raw);
        let ster = SterFile::load(&spath)?;
        let style = self.assert_mi_set()?;
        let base_ds = self.extract_mi_m0_dataset()?;
        let n_base = base_ds.row_count();
        let want_pr = pnl_exp.contains("predict(pr)");
        let df_c = if matches!(ster.cmd.as_str(), "regress" | "areg" | "rreg") {
            ster.ests.iter().map(|e| e.df_r as f64).reduce(f64::min)
        } else {
            None
        };

        let m_count = ster.ests.len();
        let mut m_q = vec![vec![None::<f64>; n_base]; m_count];
        let mut m_u = vec![vec![None::<f64>; n_base]; m_count];
        for (mi, est) in ster.ests.iter().enumerate() {
            let comp = self.build_completed_dataset(est.m_id)?;
            for r in 0..comp.row_count().min(n_base) {
                if let (Some(xb), Some(vx)) = (
                    eval_linear_pred(est, &comp.rows[r]),
                    eval_linear_var(est, &comp.rows[r]),
                ) {
                    if want_pr {
                        let p = 1.0 / (1.0 + (-xb).exp());
                        let dp = p * (1.0 - p);
                        m_q[mi][r] = Some(p);
                        m_u[mi][r] = Some(dp * dp * vx);
                    } else {
                        m_q[mi][r] = Some(xb);
                        m_u[mi][r] = Some(vx);
                    }
                }
            }
        }

        let mut out_val = vec![Cell::Missing; n_base];
        let mut out_se = vec![Cell::Missing; n_base];
        let mut out_lo = vec![Cell::Missing; n_base];
        let mut out_hi = vec![Cell::Missing; n_base];
        let mut out_fmi = vec![Cell::Missing; n_base];
        let mut out_df = vec![Cell::Missing; n_base];
        let mut out_rvi = vec![Cell::Missing; n_base];
        let pn = vec!["p".to_string()];

        for r in 0..n_base {
            let mut qs = Vec::with_capacity(m_count);
            let mut us = Vec::with_capacity(m_count);
            for mi in 0..m_count {
                if let (Some(qv), Some(uv)) = (m_q[mi][r], m_u[mi][r]) {
                    qs.push(vec![qv]);
                    us.push(vec![vec![uv]]);
                }
            }
            if qs.len() < 2 {
                continue;
            }
            let ns = vec![n_base; qs.len()];
            if let Ok(comb) = rubin_full(pn.clone(), &qs, &us, &ns, df_c, nosmall, level) {
                out_val[r] = Cell::Number(comb.base.b_mi[0]);
                out_se[r] = Cell::Number(comb.base.se_mi[0]);
                out_lo[r] = Cell::Number(comb.ci_lo[0]);
                out_hi[r] = Cell::Number(comb.ci_hi[0]);
                out_fmi[r] = Cell::Number(comb.base.fmi_mi[0]);
                out_df[r] = Cell::Number(comb.base.df_mi[0]);
                out_rvi[r] = Cell::Number(comb.base.rvi_mi[0]);
            }
        }

        let write_m0_var = |ds: &mut Dataset, name: &str, m0: Vec<Cell>| -> Result<(), String> {
            let mut full = vec![Cell::Missing; ds.row_count()];
            match style {
                MiStyle::Wide => full = m0,
                MiStyle::Mlong | MiStyle::Flong => {
                    let m_col = ds.column_index("_mi_m")?;
                    let id_col = ds.column_index("_mi_id")?;
                    for (r_idx, row) in ds.rows.iter().enumerate() {
                        if row[m_col].as_number().unwrap_or(0.0) == 0.0 {
                            let id1 = row[id_col].as_number().unwrap_or(0.0).round() as usize;
                            if id1 >= 1 && id1 <= n_base {
                                full[r_idx] = m0[id1 - 1].clone();
                            }
                        }
                    }
                }
                MiStyle::Flongsep(_) => {
                    for (r_idx, c) in m0.into_iter().enumerate() {
                        if r_idx < full.len() {
                            full[r_idx] = c;
                        }
                    }
                }
            }
            if let Some(vc) = ds.variable_index(name) {
                for (r, c) in full.into_iter().enumerate() {
                    ds.rows[r][vc] = c;
                }
            } else {
                ds.add_variable(name.to_string(), VariableType::Double, full)?;
            }
            Ok(())
        };

        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        write_m0_var(ds, &newvar, out_val)?;
        if let Some((lo_n, hi_n)) = ci_vars {
            write_m0_var(ds, &lo_n, out_lo)?;
            write_m0_var(ds, &hi_n, out_hi)?;
        }
        if let Some(n) = fmi_var {
            write_m0_var(ds, &n, out_fmi)?;
        }
        if let Some(n) = df_var {
            write_m0_var(ds, &n, out_df)?;
        }
        if let Some(n) = se_var {
            write_m0_var(ds, &n, out_se)?;
        }
        if let Some(n) = rvi_var {
            write_m0_var(ds, &n, out_rvi)?;
        }
        Ok(())
    }
}
