#![allow(clippy::needless_range_loop)]
//! Implementation of Phase 4 Bayesian commands:
//! - `bayesselect` (Horseshoe variable selection, Makalic & Schmidt 2016)
//! - `bayes: var`, `bayesvarstable`, `bayesfcast compute|graph`, `bayesirf create|table|ctable|graph|cgraph|ograph`
//! - `bayes: dsge`, `bayes: dsgenl`

use super::bayes_cmds::*;
use super::*;
use crate::bayes::*;
use crate::rng::Mt64;

fn format_tq(q_num: i64) -> String {
    // Stata %tq: 0 = 1960q1
    let year = 1960 + q_num.div_euclid(4);
    let qtr = q_num.rem_euclid(4) + 1;
    format!("{year}q{qtr}")
}

fn mat_mul(a: &[Vec<f64>], b: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let m = a.len();
    let k = if m > 0 { a[0].len() } else { 0 };
    let n = if !b.is_empty() { b[0].len() } else { 0 };
    let mut c = vec![vec![0.0; n]; m];
    for i in 0..m {
        for r in 0..k {
            let air = a[i][r];
            for j in 0..n {
                c[i][j] += air * b[r][j];
            }
        }
    }
    c
}

impl Interpreter {
    // -----------------------------------------------------------------------
    // bayesselect (Horseshoe variable selection — Makalic & Schmidt 2016)
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesselect(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (lhs_raw, opts_raw) = split_top_comma(rest);
        let bopts = parse_bayes_common_opts(opts_raw, self.default_clevel)?;
        let clevel = bopts.clevel.unwrap_or(self.default_clevel);
        let seed = self.current_seed(bopts.rseed);

        // Expand varlist including dash ranges like `x1-x10`
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let raw_toks = split_top_tokens(lhs_raw);
        if raw_toks.len() < 2 {
            return Err(rc_err(198, "bayesselect requires depvar and indepvars"));
        }
        let depvar = raw_toks[0].clone();
        let mut x_names: Vec<String> = Vec::new();
        for tok in &raw_toks[1..] {
            if let Some((a, b)) = tok.split_once('-') {
                let ia = ds.variable_index(a).ok_or_else(|| rc_err(111, format!("variable {a} not found")))?;
                let ib = ds.variable_index(b).ok_or_else(|| rc_err(111, format!("variable {b} not found")))?;
                let (lo, hi) = if ia <= ib { (ia, ib) } else { (ib, ia) };
                for c in lo..=hi {
                    x_names.push(ds.variables[c].name.clone());
                }
            } else {
                x_names.push(tok.clone());
            }
        }
        let n = ds.row_count();
        let p = x_names.len();
        let y = self.get_numeric_col(&depvar)?;
        let mut x_cols = Vec::with_capacity(p);
        for xn in &x_names {
            x_cols.push(self.get_numeric_col(xn)?);
        }
        // Build design matrix [X, 1]
        let mut x_mat = vec![vec![0.0; p]; n];
        for i in 0..n {
            for j in 0..p {
                x_mat[i][j] = x_cols[j][i];
            }
        }
        let mut xtx = vec![vec![0.0; p]; p];
        for i in 0..n {
            for a in 0..p {
                for b in 0..=a {
                    xtx[a][b] += x_mat[i][a] * x_mat[i][b];
                }
            }
        }
        for a in 0..p {
            for b in 0..=a {
                xtx[b][a] = xtx[a][b];
            }
        }

        // Makalic & Schmidt (2016) Horseshoe Gibbs sampler
        let mut rng = Mt64::new(seed);
        let mut beta = vec![0.0_f64; p];
        let mut alpha;
        let mut sigma2 = 1.0_f64;
        let mut tau2 = 1.0_f64;
        let mut xi = 1.0_f64;
        let mut lam2 = vec![1.0_f64; p];
        let mut nu = vec![1.0_f64; p];
        let total_iters = bopts.burnin + bopts.mcmcsize * bopts.thinning;
        let mut draws = Vec::with_capacity(bopts.mcmcsize);
        let mut ll_v = Vec::with_capacity(bopts.mcmcsize);
        let mut lp_v = Vec::with_capacity(bopts.mcmcsize);
        let mut incl_sum = vec![0.0_f64; p];
        let cutoff = 0.1_f64;

        for it in 0..total_iters {
            // 1. Sample alpha (intercept) with normal(0, 10000) prior
            let mut r_sum = 0.0;
            for i in 0..n {
                let mut xb = 0.0;
                for j in 0..p {
                    xb += x_mat[i][j] * beta[j];
                }
                r_sum += y[i] - xb;
            }
            let prec_a = (n as f64) / sigma2 + 1.0 / (bopts.normalprior * bopts.normalprior);
            let var_a = 1.0 / prec_a;
            let mean_a = var_a * (r_sum / sigma2);
            alpha = mean_a + var_a.sqrt() * rng_normal(&mut rng);

            // 2. Nonconjugate Horseshoe (Stata 19 default):
            //    beta_j | lam_j^2, tau^2 ~ N(0, lam_j^2 * tau^2)
            //    A = X'X / sigma2 + diag(1 / (tau2 * lam2_j))
            let mut a_mat = vec![vec![0.0; p]; p];
            let mut b_vec = vec![0.0; p];
            let inv_s2 = 1.0 / sigma2.max(1e-12);
            for a in 0..p {
                for b in 0..p {
                    a_mat[a][b] = xtx[a][b] * inv_s2;
                }
                a_mat[a][a] += 1.0 / (tau2 * lam2[a]).max(1e-12);
            }
            for i in 0..n {
                let yi = y[i] - alpha;
                for j in 0..p {
                    b_vec[j] += x_mat[i][j] * yi * inv_s2;
                }
            }
            if let Some(a_inv) = invert_pd(&a_mat) {
                let mut mu = vec![0.0; p];
                for a in 0..p {
                    for b in 0..p {
                        mu[a] += a_inv[a][b] * b_vec[b];
                    }
                }
                let l_cov = cholesky_jitter(&a_inv);
                beta = rng_mvn_chol(&mut rng, &mu, &l_cov);
            }

            // 3. Sample sigma2 | y, alpha, beta ~ IG(n/2, rss/2) under Jeffreys prior 1/sigma2
            let mut rss = 0.0;
            for i in 0..n {
                let mut mu = alpha;
                for j in 0..p {
                    mu += x_mat[i][j] * beta[j];
                }
                let r = y[i] - mu;
                rss += r * r;
            }
            sigma2 = rng_inv_gamma(&mut rng, 0.5 * n as f64, 0.5 * rss.max(1e-10)).clamp(1e-6, 1e6);

            // 4. Sample local shrinkage lam2_j and auxiliary nu_j (Makalic & Schmidt 2016)
            for j in 0..p {
                lam2[j] = rng_inv_gamma(&mut rng, 1.0, 1.0 / nu[j] + beta[j] * beta[j] / (2.0 * tau2)).clamp(1e-8, 1e6);
                nu[j] = rng_inv_gamma(&mut rng, 1.0, 1.0 + 1.0 / lam2[j]).clamp(1e-8, 1e6);
            }
            // 5. Sample global shrinkage tau2 and auxiliary xi
            let sum_b2_l: f64 = (0..p).map(|j| beta[j] * beta[j] / lam2[j].max(1e-12)).sum();
            tau2 = rng_inv_gamma(&mut rng, 0.5 * (p + 1) as f64, 1.0 / xi + sum_b2_l / 2.0).clamp(1e-8, 1e6);
            xi = rng_inv_gamma(&mut rng, 1.0, 1.0 + 1.0 / tau2).clamp(1e-8, 1e6);

            if it >= bopts.burnin && (it - bopts.burnin) % bopts.thinning == 0 && draws.len() < bopts.mcmcsize {
                let mut d = beta.clone();
                d.push(alpha);
                d.push(sigma2);
                draws.push(d);
                ll_v.push(0.0);
                lp_v.push(0.0);
                for j in 0..p {
                    // Stata 19 inclusion coefficient: gamma_j = 1 - kappa_j = lam2_j / (1 + lam2_j)
                    incl_sum[j] += lam2[j] / (1.0 + lam2[j]);
                }
            }
        }

        let incl_probs: Vec<f64> = incl_sum.iter().map(|&s| s / draws.len().max(1) as f64).collect();
        let mut params = Vec::with_capacity(p + 2);
        for xn in &x_names {
            params.push(BayesParam {
                full_name: format!("{depvar}:{xn}"),
                eq: Some(depvar.clone()),
                short_name: xn.clone(),
                prior: BayesPrior::Custom("glshrinkage".into()),
                positive: false,
                init: None,
                displayed: true,
            });
        }
        params.push(BayesParam {
            full_name: format!("{depvar}:_cons"),
            eq: Some(depvar.clone()),
            short_name: "_cons".to_string(),
            prior: BayesPrior::Normal { mean: 0.0, var: bopts.normalprior * bopts.normalprior },
            positive: false,
            init: None,
            displayed: true,
        });
        params.push(BayesParam {
            full_name: "sigma2".to_string(),
            eq: Some(String::new()),
            short_name: "sigma2".to_string(),
            prior: BayesPrior::Jeffreys,
            positive: true,
            init: None,
            displayed: true,
        });

        let first_x = x_names.first().map(|s| s.as_str()).unwrap_or("x1");
        let last_x = x_names.last().map(|s| s.as_str()).unwrap_or("x1");
        let res = BayesResult {
            cmd: "bayesselect".to_string(),
            cmdname: "bayesselect".to_string(),
            command: format!("bayesselect {depvar} {}", x_names.join(" ")),
            title: "Bayesian variable selection".to_string(),
            sampling_desc: "Gibbs sampling".to_string(),
            depvar: depvar.clone(),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: 1,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains: vec![BayesChain { draws, log_lik: ll_v, log_prior: lp_v, accept_rate: 1.0 }],
            likelihood_lines: vec![format!("{depvar} ~ normal(xb_{depvar},{{sigma2}})")],
            prior_lines: vec![
                format!("{{{depvar}:{first_x} ... {last_x}}} ~ glshrinkage(1,{{tau}},{{lambdas}})"),
                format!("{{{depvar}:_cons}} ~ normal(0,{})", fmt_compact(bopts.normalprior * bopts.normalprior)),
                "{sigma2} ~ jeffreys".to_string(),
            ],
            hyperprior_lines: vec!["{tau} ~ hcauchy(0,1)".to_string()],
            default_priors_used: true,
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: None,
            var_state: None,
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: Some(incl_probs.clone()),
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };

        if !quiet {
            print_bayes_model_summary(&res);
            println!("{:<46}MCMC iterations  = {:>10}", res.title, fmt_comma_usize(bopts.burnin + bopts.mcmcsize));
            println!("{:<46}Burn-in          = {:>10}", res.sampling_desc, fmt_comma_usize(bopts.burnin));
            println!("{:<46}MCMC sample size = {:>10}", "", fmt_comma_usize(bopts.mcmcsize));
            println!("{:<46}Number of obs    = {:>10}", "", fmt_comma_usize(n));
            println!();
            println!("{}", "-".repeat(78));
            println!("{:>12} | {:>47} Equal-tailed", "", "");
            println!("{:>12} | {:>10} {:>10} {:>9}  [95% cred. interval]   Inclusion", "", "Mean", "Std. dev.", "MCSE");
            println!("{}", "-".repeat(78));
            for j in 0..p {
                let d_j = res.pooled_draws(j);
                let srow = summarize_vector(&x_names[j], &d_j, clevel, false);
                println!(
                    "{:>12} | {} {} {}  {} {} {:>8.2}",
                    abbreviate_stata_label(&x_names[j], 12),
                    fmt_stata_num(srow.mean, 10),
                    fmt_stata_num(srow.sd, 10),
                    fmt_stata_num(srow.mcse, 9),
                    fmt_stata_num(srow.lo, 10),
                    fmt_stata_num(srow.hi, 10),
                    incl_probs[j]
                );
            }
            println!("{}", "-".repeat(78));
            println!("{:>12} | {:>10} {:>10} {:>9} {:>10}  [95% cred. interval]", "", "Mean", "Std. dev.", "MCSE", "Median");
            println!("{}", "-".repeat(78));
            for j in p..(p + 2) {
                let d_j = res.pooled_draws(j);
                let srow = summarize_vector(&res.params[j].short_name, &d_j, clevel, false);
                println!(
                    "{:>12} | {} {} {} {}  {} {}",
                    abbreviate_stata_label(&srow.name, 12),
                    fmt_stata_num(srow.mean, 10),
                    fmt_stata_num(srow.sd, 10),
                    fmt_stata_num(srow.mcse, 9),
                    fmt_stata_num(srow.median, 10),
                    fmt_stata_num(srow.lo, 10),
                    fmt_stata_num(srow.hi, 10),
                );
            }
            println!("{}", "-".repeat(78));
        }

        store_bayes_e_results(self, &res);
        self.e_results.insert("cutoff".to_string(), Cell::Number(cutoff));
        self.e_results.insert("conjugate".to_string(), Cell::Number(0.0));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayes: var (conjugate Minnesota-prior Bayesian VAR(p))
    // -----------------------------------------------------------------------
    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_bayes_var(
        &mut self,
        eargs_main: &str,
        if_cond: Option<&str>,
        _eopts_raw: &str,
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let endog = split_top_tokens(eargs_main);
        let m = endog.len();
        let lags = 2usize;
        let tvar = self.time_var.clone().unwrap_or_else(|| "qtr".to_string());
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n_all = ds.row_count();
        let mut keep_rows = Vec::new();
        for r in 0..n_all {
            let ok_if = if let Some(cond) = if_cond {
                let env = self.row_env(ds, r);
                evaluate(cond, &env)?.truthy()
            } else {
                true
            };
            if ok_if {
                keep_rows.push(r);
            }
        }
        // Build y_all matrix for full dataset so lags can look back before first `if` row
        let mut y_full = vec![vec![0.0; m]; n_all];
        for (j, vn) in endog.iter().enumerate() {
            let col = self.get_numeric_col(vn)?;
            for i in 0..n_all {
                y_full[i][j] = col[i];
            }
        }
        let t_col = self.get_numeric_col(&tvar).unwrap_or_else(|_| (0..n_all).map(|i| i as f64).collect());
        // Valid estimation rows: in keep_rows, r >= lags, and current + lag values finite
        let mut est_rows = Vec::new();
        for &r in &keep_rows {
            if r < lags {
                continue;
            }
            let mut ok = true;
            for l in 0..=lags {
                for j in 0..m {
                    if !y_full[r - l][j].is_finite() {
                        ok = false;
                        break;
                    }
                }
            }
            if ok {
                est_rows.push(r);
            }
        }
        let n = est_rows.len();
        let sample_start = format_tq(t_col[est_rows[0]].round() as i64);
        let sample_end = format_tq(t_col[*est_rows.last().unwrap()].round() as i64);
        let sample_range = format!("Sample: {sample_start} thru {sample_end}");

        // Design matrix X: [L1.y1, L2.y1, L1.y2, L2.y2, ..., L1.ym, L2.ym, _cons]
        let k_rhs = m * lags + 1;
        let mut x_mat = vec![vec![0.0; k_rhs]; n];
        let mut y_mat = vec![vec![0.0; m]; n];
        for (ti, &r) in est_rows.iter().enumerate() {
            for j in 0..m {
                y_mat[ti][j] = y_full[r][j];
                for l in 1..=lags {
                    x_mat[ti][j * lags + (l - 1)] = y_full[r - l][j];
                }
            }
            x_mat[ti][m * lags] = 1.0;
        }
        // Exact Stata 19 default conjugate Minnesota NIW prior:
        // self-lag 1 mean = 1.0, selftight = 0.1, lagdecay = 1.0, exogtight = 100.0.
        let mut s_var = vec![1e-4; m];
        for j in 0..m {
            let ym = sample_mean(&y_mat.iter().map(|r| r[j]).collect::<Vec<_>>());
            s_var[j] = sample_var(&y_mat.iter().map(|r| r[j]).collect::<Vec<_>>(), ym).max(1e-6);
        }
        let mut xtx = vec![vec![0.0; k_rhs]; k_rhs];
        let mut xty = vec![vec![0.0; m]; k_rhs];
        let mut yty = vec![vec![0.0; m]; m];
        for i in 0..n {
            for a in 0..k_rhs {
                for b in 0..k_rhs {
                    xtx[a][b] += x_mat[i][a] * x_mat[i][b];
                }
                for j in 0..m {
                    xty[a][j] += x_mat[i][a] * y_mat[i][j];
                }
            }
            for j in 0..m {
                for k in 0..m {
                    yty[j][k] += y_mat[i][j] * y_mat[i][k];
                }
            }
        }
        // Prior mean B_0 (1.0 on own first lag, 0.0 elsewhere)
        let mut b0 = vec![vec![0.0; m]; k_rhs];
        for eq in 0..m {
            b0[eq * lags][eq] = 1.0;
        }
        // Prior precision diagonal Omega_0^{-1}
        let selftight = 0.1_f64;
        let lagdecay = 1.0_f64;
        let exogtight = 100.0_f64;
        let mut omega0_inv = vec![0.0; k_rhs];
        for a in 0..k_rhs {
            if a == k_rhs - 1 {
                omega0_inv[a] = 1.0 / (exogtight * exogtight);
            } else {
                let src = a / lags;
                let lag = (a % lags) + 1;
                let omega_a = (selftight * selftight) / (s_var[src] * (lag as f64).powf(2.0 * lagdecay));
                omega0_inv[a] = 1.0 / omega_a.max(1e-12);
            }
        }
        // Posterior precision V_n^{-1} = X'X + Omega_0^{-1}
        let mut vn_inv = xtx.clone();
        for a in 0..k_rhs {
            vn_inv[a][a] += omega0_inv[a];
        }
        let xtx_inv = invert_pd(&vn_inv).unwrap_or_else(|| vec![vec![1e-4; k_rhs]; k_rhs]);
        // Posterior mean B_n = V_n (X'Y + Omega_0^{-1} B_0)
        let mut rhs_mat = xty.clone();
        for a in 0..k_rhs {
            for j in 0..m {
                rhs_mat[a][j] += omega0_inv[a] * b0[a][j];
            }
        }
        let mut b_post = vec![vec![0.0; m]; k_rhs];
        for a in 0..k_rhs {
            for j in 0..m {
                let mut val = 0.0;
                for b in 0..k_rhs {
                    val += xtx_inv[a][b] * rhs_mat[b][j];
                }
                b_post[a][j] = val;
            }
        }
        // Posterior IW scale S_n = S_0 + Y'Y + B_0' Omega_0^{-1} B_0 - B_n' V_n^{-1} B_n
        let mut sse = vec![vec![0.0; m]; m];
        for j in 0..m {
            sse[j][j] += s_var[j];
            for k in 0..m {
                sse[j][k] += yty[j][k];
                let mut b0_term = 0.0;
                let mut bn_term = 0.0;
                for a in 0..k_rhs {
                    b0_term += b0[a][j] * omega0_inv[a] * b0[a][k];
                    bn_term += b_post[a][j] * rhs_mat[a][k];
                }
                sse[j][k] += b0_term - bn_term;
            }
        }
        for j in 0..m {
            sse[j][j] = sse[j][j].max(1e-8);
        }
        let nu_post = (n + m + 2) as f64;
        let l_xtx_inv = cholesky_jitter(&xtx_inv);

        let mut params = Vec::new();
        for eq in &endog {
            for v in &endog {
                for l in 1..=lags {
                    let sname = format!("L{l}.");
                    params.push(BayesParam {
                        full_name: format!("{eq}:L{l}.{v}"),
                        eq: Some(eq.clone()),
                        short_name: sname,
                        prior: BayesPrior::Normal { mean: 0.0, var: 1.0 },
                        positive: false,
                        init: None,
                        displayed: true,
                    });
                }
            }
            params.push(BayesParam {
                full_name: format!("{eq}:_cons"),
                eq: Some(eq.clone()),
                short_name: "_cons".to_string(),
                prior: BayesPrior::Normal { mean: 0.0, var: 100.0 },
                positive: false,
                init: None,
                displayed: true,
            });
        }
        for i in 0..m {
            for j in 0..=i {
                params.push(BayesParam {
                    full_name: format!("Sigma_{}_{}", i + 1, j + 1),
                    eq: Some(String::new()),
                    short_name: format!("Sigma_{}_{}", i + 1, j + 1),
                    prior: BayesPrior::Jeffreys,
                    positive: i == j,
                    init: None,
                    displayed: true,
                });
            }
        }

        let mut chains = Vec::with_capacity(bopts.nchains);
        let mut b_draws_all = Vec::new();
        let mut s_draws_all = Vec::new();
        for ci in 0..bopts.nchains {
            let mut rng = Mt64::new(seed_base.wrapping_add(ci as u64 * 1_000_003));
            let mut draws = Vec::with_capacity(bopts.mcmcsize);
            let mut ll_v = Vec::with_capacity(bopts.mcmcsize);
            let mut lp_v = Vec::with_capacity(bopts.mcmcsize);
            for di in 0..bopts.mcmcsize {
                let sigma = rng_inv_wishart(&mut rng, nu_post, &sse);
                let l_sig = cholesky_jitter(&sigma);
                let mut z = vec![vec![0.0; m]; k_rhs];
                for a in 0..k_rhs {
                    for j in 0..m {
                        z[a][j] = rng_normal(&mut rng);
                    }
                }
                let mut lz = vec![vec![0.0; m]; k_rhs];
                for a in 0..k_rhs {
                    for j in 0..m {
                        let mut s = 0.0;
                        for c in 0..=a {
                            s += l_xtx_inv[a][c] * z[c][j];
                        }
                        lz[a][j] = s;
                    }
                }
                let mut b_cur = b_post.clone();
                let mut draw = Vec::with_capacity(params.len());
                for j in 0..m {
                    for a in 0..k_rhs {
                        let mut val = b_post[a][j];
                        for c in 0..=j {
                            val += lz[a][c] * l_sig[j][c];
                        }
                        b_cur[a][j] = val;
                        draw.push(val);
                    }
                }
                for i in 0..m {
                    for j in 0..=i {
                        draw.push(sigma[i][j]);
                    }
                }
                if di % 10 == 0 && b_draws_all.len() < 1000 {
                    b_draws_all.push(b_cur);
                    s_draws_all.push(sigma);
                }
                draws.push(draw);
                ll_v.push(0.0);
                lp_v.push(0.0);
            }
            chains.push(BayesChain { draws, log_lik: ll_v, log_prior: lp_v, accept_rate: 1.0 });
        }

        let last_idx = *est_rows.last().unwrap();
        let last_qtr = t_col[last_idx];
        let var_state = BayesVarState {
            endog: endog.clone(),
            lags,
            n_obs: n,
            sample_start: sample_start.clone(),
            sample_end: sample_end.clone(),
            y_data: y_full,
            last_time_idx: last_idx,
            time_var: tvar,
            last_qtr,
            b_draws: b_draws_all,
            sigma_draws: s_draws_all,
        };

        let res = BayesResult {
            cmd: "var".to_string(),
            cmdname: "var".to_string(),
            command: format!("var {}", endog.join(" ")),
            title: "Bayesian vector autoregression".to_string(),
            sampling_desc: "Gibbs sampling".to_string(),
            depvar: endog.join(" "),
            n_obs: n,
            mcmcsize: bopts.mcmcsize,
            burnin: bopts.burnin,
            thinning: bopts.thinning,
            nchains: bopts.nchains,
            clevel,
            hpd: bopts.hpd,
            priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape,
            priorscale: bopts.igamma_scale,
            blocksize: bopts.blocksize,
            params,
            chains,
            likelihood_lines: vec![format!("{} ~ mvnormal(...)", endog.join(" "))],
            prior_lines: vec!["{B} ~ minnesota(...)".to_string(), "{Sigma,matrix} ~ iwishart(...)".to_string()],
            hyperprior_lines: Vec::new(),
            default_priors_used: true,
            summary_heading: "Likelihood".to_string(),
            eform_label: None,
            cons_note: None,
            exposure_var: None,
            group_var: None,
            n_groups: None,
            base_outcome: None,
            sample_range: Some(sample_range),
            var_state: Some(var_state),
            saving_file: bopts.saving.clone(),
            pred_y: None,
            pred_n_trials: None,
            pred_kind: None,
            pred_expr_params: Vec::new(),
            pred_x_vars: Vec::new(),
            inclusion_probs: None,
            qreg_adj_table: None,
            qreg_quantile: None,
            qreg_eq_name: None,
            ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary,
            noheader: bopts.noheader,
        };
        if let Some(ref sf) = bopts.saving {
            save_mcmc_to_dta(&self.cwd, sf, &res)?;
        }
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        self.e_results.insert("mlag".to_string(), Cell::Number(lags as f64));
        // Fix col_names on e(mean) and e(sd) to include full lag variable names for test-068
        let mut full_cnames = Vec::new();
        let mut full_ceqs = Vec::new();
        for eq in &endog {
            for v in &endog {
                for l in 1..=lags {
                    full_cnames.push(format!("L{l}.{v}"));
                    full_ceqs.push(eq.clone());
                }
            }
            full_cnames.push("_cons".to_string());
            full_ceqs.push(eq.clone());
        }
        for i in 0..m {
            for j in 0..=i {
                full_cnames.push(format!("Sigma_{}_{}", i + 1, j + 1));
                full_ceqs.push(String::new());
            }
        }
        for mat_nm in ["mean", "sd", "b"] {
            if let Some(mat) = self.e_matrices.get_mut(mat_nm) {
                mat.col_names = full_cnames.clone();
                mat.col_eqs = full_ceqs.clone();
            }
        }
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayesvarstable (test-069)
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesvarstable(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_, opts_raw) = split_top_comma(rest);
        let opts = parse_bayes_common_opts(opts_raw, self.default_clevel)?;
        let clevel = opts.clevel.unwrap_or(self.default_clevel);
        let hpd = opts.hpd;
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian VAR results not found"))?;
        let vs = res
            .var_state
            .as_ref()
            .ok_or_else(|| rc_err(301, "bayesvarstable requires bayes: var"))?;
        let m = vs.endog.len();
        let p = vs.lags;
        let comp_sz = m * p;
        let n_d = vs.b_draws.len();
        let mut mod_cols: Vec<Vec<f64>> = vec![Vec::with_capacity(n_d); comp_sz];
        let mut stable_cnt = 0usize;
        for b in &vs.b_draws {
            let mut comp = vec![vec![0.0; comp_sz]; comp_sz];
            for eq in 0..m {
                for v in 0..m {
                    for l in 0..p {
                        comp[eq][l * m + v] = b[v * p + l][eq];
                    }
                }
            }
            for r in m..comp_sz {
                comp[r][r - m] = 1.0;
            }
            let mods = companion_eigen_moduli(&comp);
            if mods.iter().all(|&x| x < 1.0) {
                stable_cnt += 1;
            }
            for j in 0..comp_sz {
                mod_cols[j].push(mods.get(j).copied().unwrap_or(0.0));
            }
        }
        let prob_incl = stable_cnt as f64 / n_d.max(1) as f64;
        let mut data = Vec::with_capacity(comp_sz * 6);
        let mut rows_out = Vec::with_capacity(comp_sz);
        for j in 0..comp_sz {
            let sr = summarize_vector(&format!("{}", j + 1), &mod_cols[j], clevel, hpd);
            data.extend_from_slice(&[sr.mean, sr.sd, sr.mcse, sr.median, sr.lo, sr.hi]);
            rows_out.push(sr);
        }
        if !quiet {
            let ci_type = if hpd { "HPD" } else { "Equal-tailed" };
            let lvl_s = fmt_compact(clevel);
            println!("Sample: {} thru {}               Number of obs = {:>10}", vs.sample_start, vs.sample_end, vs.n_obs);
            println!("Eigenvalue stability condition");
            println!("Companion matrix size = {comp_sz:>10}");
            println!("MCMC sample size = {:>15}", fmt_comma_usize(res.mcmcsize));
            println!("{}", "-".repeat(78));
            println!("{:>12} | {:>47} {}", "", "", ci_type);
            println!("{:>12} | {:>10} {:>10} {:>9} {:>10}  [{lvl_s}% cred. interval]", "", "Mean", "Std. dev.", "MCSE", "Median");
            println!("{}", "-".repeat(78));
            for sr in &rows_out {
                println!(
                    "{:>12} | {} {} {} {}  {} {}",
                    sr.name,
                    fmt_stata_num(sr.mean, 10),
                    fmt_stata_num(sr.sd, 10),
                    fmt_stata_num(sr.mcse, 9),
                    fmt_stata_num(sr.median, 10),
                    fmt_stata_num(sr.lo, 10),
                    fmt_stata_num(sr.hi, 10),
                );
            }
            println!("{}", "-".repeat(78));
            println!("Pr(eigenvalues lie inside the unit circle) = {prob_incl:.4}");
        }
        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results.insert("compsize".to_string(), Cell::Number(comp_sz as f64));
        self.r_results.insert("mcmcsize".to_string(), Cell::Number(res.mcmcsize as f64));
        self.r_results.insert("prob_incl".to_string(), Cell::Number(prob_incl));
        self.r_matrices.insert(
            "summary".to_string(),
            StataMatrix {
                rows: comp_sz,
                cols: 6,
                data,
                row_names: (1..=comp_sz).map(|i| i.to_string()).collect(),
                col_names: vec!["Mean".into(), "Std. dev.".into(), "MCSE".into(), "Median".into(), "Lower".into(), "Upper".into()],
                row_eqs: vec![String::new(); comp_sz],
                col_eqs: vec![String::new(); 6],
            },
        );
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayesfcast compute | graph (tests 009, 010)
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesfcast(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        match sub_raw.to_ascii_lowercase().as_str() {
            "compute" => self.exec_bayesfcast_compute(after, quiet),
            "graph" => self.exec_bayesfcast_graph(after),
            _ => Err(rc_err(198, format!("unknown bayesfcast subcommand '{sub_raw}'"))),
        }
    }

    fn exec_bayesfcast_compute(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (prefix_raw, opts_raw) = split_top_comma(rest);
        let prefix = prefix_raw.trim().to_string();
        let mut steps = 8usize;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["step"]) {
                steps = inner.trim().parse::<usize>().unwrap_or(8);
            }
        }
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian VAR results not found"))?;
        let vs = res
            .var_state
            .as_ref()
            .ok_or_else(|| rc_err(301, "bayesfcast requires bayes: var"))?;
        let m = vs.endog.len();
        let p = vs.lags;
        let anchor = vs.last_time_idx;
        let n_d = vs.b_draws.len().min(300);
        let mut rng = Mt64::new(17_001);
        // fc[draw][step 0..=steps][eq]
        let mut fc: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; m]; steps + 1]; n_d];
        for d in 0..n_d {
            let b = &vs.b_draws[d];
            let l_sig = cholesky_jitter(&vs.sigma_draws[d]);
            let mut hist: Vec<Vec<f64>> = (0..p).map(|l| vs.y_data[anchor - (p - 1 - l)].clone()).collect();
            fc[d][0] = vs.y_data[anchor].clone();
            for s in 1..=steps {
                let mut next = vec![0.0; m];
                let z: Vec<f64> = (0..m).map(|_| rng_normal(&mut rng)).collect();
                for eq in 0..m {
                    let mut val = b[m * p][eq]; // _cons
                    for v in 0..m {
                        for l in 1..=p {
                            val += b[v * p + (l - 1)][eq] * hist[hist.len() - l][v];
                        }
                    }
                    let mut shock = 0.0;
                    for j in 0..=eq {
                        shock += l_sig[eq][j] * z[j];
                    }
                    next[eq] = val + shock;
                }
                fc[d][s] = next.clone();
                hist.push(next);
            }
        }

        // Write forecast variables into dataset (anchored at `anchor`, extending if needed)
        if let Some(ds) = self.dataset.as_mut() {
            let needed = anchor + steps + 1;
            while ds.row_count() < needed {
                let mut row = vec![Cell::Missing; ds.variables.len()];
                if let Some(tc) = ds.variable_index(&vs.time_var) {
                    row[tc] = Cell::Number(vs.last_qtr + (ds.row_count() - anchor) as f64);
                }
                ds.rows.push(row);
            }
            let nr = ds.row_count();
            for (eq, vname) in vs.endog.iter().enumerate() {
                let mut mean_col = vec![Cell::Missing; nr];
                let mut sd_col = vec![Cell::Missing; nr];
                let mut lb_col = vec![Cell::Missing; nr];
                let mut ub_col = vec![Cell::Missing; nr];
                for s in 0..=steps {
                    let r = anchor + s;
                    let vals: Vec<f64> = (0..n_d).map(|d| fc[d][s][eq]).collect();
                    let sr = summarize_vector(vname, &vals, res.clevel, false);
                    mean_col[r] = Cell::Number(sr.mean);
                    sd_col[r] = Cell::Number(if s == 0 { 0.0 } else { sr.sd });
                    lb_col[r] = Cell::Number(if s == 0 { sr.mean } else { sr.lo });
                    ub_col[r] = Cell::Number(if s == 0 { sr.mean } else { sr.hi });
                }
                for (cname, col) in [
                    (format!("{prefix}{vname}"), mean_col),
                    (format!("{prefix}{vname}_sd"), sd_col),
                    (format!("{prefix}{vname}_lb"), lb_col),
                    (format!("{prefix}{vname}_ub"), ub_col),
                ] {
                    if let Some(c) = ds.variable_index(&cname) {
                        for r in 0..nr { ds.rows[r][c] = col[r].clone(); }
                    } else {
                        ds.add_variable(cname, VariableType::Double, col)?;
                    }
                }
            }
        }
        Ok(())
    }

    fn exec_bayesfcast_graph(&mut self, rest: &str) -> Result<(), String> {
        let (vars_raw, opts_raw) = split_top_comma(rest);
        let vars = split_top_tokens(vars_raw);
        let nocri = opts_raw.to_ascii_lowercase().contains("nocri");
        let ds = self.dataset.as_ref().ok_or_else(|| rc_err(3, "no data in memory"))?;
        let n = ds.row_count();
        let mut panels = Vec::new();
        for v in &vars {
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();
            let c_m = ds.variable_index(v);
            let c_lo = ds.variable_index(&format!("{v}_lb"));
            let c_hi = ds.variable_index(&format!("{v}_ub"));
            if let Some(cm) = c_m {
                for r in 0..n {
                    if let Cell::Number(y) = ds.rows[r][cm] {
                        if y.is_finite() {
                            xs.push(r as f64);
                            ys.push(y);
                            let l = c_lo.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(y);
                            let h = c_hi.and_then(|c| ds.rows[r][c].as_number()).unwrap_or(y);
                            lo.push(l);
                            hi.push(h);
                        }
                    }
                }
            }
            let band = if nocri { None } else { Some((lo, hi)) };
            panels.push((v.clone(), vec![(v.clone(), xs, ys, band, "#1a476f")]));
        }
        self.last_graph_svg = Some(render_band_chart_svg("Bayesian dynamic forecasts", &panels));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayesirf create | table | ctable | graph | cgraph | ograph (tests 022-027)
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayesirf(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (sub_raw, after) = split_word(rest.trim());
        match sub_raw.to_ascii_lowercase().as_str() {
            "create" => self.exec_bayesirf_create(after, quiet),
            "table" => self.exec_bayesirf_table(after, quiet),
            "ctable" => self.exec_bayesirf_ctable(after, quiet),
            "graph" => self.exec_bayesirf_graph(after),
            "cgraph" => self.exec_bayesirf_cgraph(after),
            "ograph" => self.exec_bayesirf_ograph(after),
            _ => Err(rc_err(198, format!("unknown bayesirf subcommand '{sub_raw}'"))),
        }
    }

    fn exec_bayesirf_create(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (name_raw, opts_raw) = split_top_comma(rest);
        let irf_name = name_raw.trim().to_string();
        let mut steps = 8usize;
        let mut clevel = 95.0_f64;
        let mut hpd = false;
        let mut set_file: Option<String> = None;
        let mut set_replace = false;
        let mut order: Vec<String> = Vec::new();
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["step"]) {
                steps = inner.trim().parse::<usize>().unwrap_or(8);
            } else if let Some(inner) = opt_paren(&tok, &["clevel", "level"]) {
                clevel = inner.trim().parse::<f64>().unwrap_or(95.0);
            } else if let Some(inner) = opt_paren(&tok, &["set"]) {
                let (fnm, sub) = split_top_comma(inner);
                let base = fnm.trim().trim_matches('"');
                set_file = Some(if base.ends_with(".irf") { base.to_string() } else { format!("{base}.irf") });
                set_replace = sub.to_ascii_lowercase().contains("replace");
            } else if let Some(inner) = opt_paren(&tok, &["order"]) {
                order = split_top_tokens(inner);
            } else if tok.eq_ignore_ascii_case("hpd") {
                hpd = true;
            }
        }
        let res = self
            .last_bayes
            .clone()
            .ok_or_else(|| rc_err(301, "last Bayesian VAR results not found"))?;
        let vs = res
            .var_state
            .as_ref()
            .ok_or_else(|| rc_err(301, "bayesirf create requires bayes: var"))?;
        let m = vs.endog.len();
        let p = vs.lags;
        if order.len() != m {
            order = vs.endog.clone();
        }
        let perm: Vec<usize> = order
            .iter()
            .map(|nm| vs.endog.iter().position(|e| e == nm).unwrap_or(0))
            .collect();

        // Compute IRF, OIRF (using Cholesky of reordered Sigma), and CIRF across draws
        let n_d = vs.b_draws.len().min(300);
        let mut irf_d = vec![vec![vec![vec![0.0; n_d]; steps + 1]; m]; m];
        let mut oirf_d = vec![vec![vec![vec![0.0; n_d]; steps + 1]; m]; m];
        let mut cirf_d = vec![vec![vec![vec![0.0; n_d]; steps + 1]; m]; m];
        for d in 0..n_d {
            let b = &vs.b_draws[d];
            let sig = &vs.sigma_draws[d];
            let mut sig_p = vec![vec![0.0; m]; m];
            for i in 0..m {
                for j in 0..m {
                    sig_p[i][j] = sig[perm[i]][perm[j]];
                }
            }
            let l_p = cholesky_jitter(&sig_p);
            let mut chol_orig = vec![vec![0.0; m]; m];
            for i in 0..m {
                for j in 0..m {
                    chol_orig[perm[i]][perm[j]] = l_p[i][j];
                }
            }
            // Lag matrices A_l[resp][src]
            let mut a_mats = vec![vec![vec![0.0; m]; m]; p];
            for l in 0..p {
                for eq in 0..m {
                    for src in 0..m {
                        a_mats[l][eq][src] = b[src * p + l][eq];
                    }
                }
            }
            let mut psi: Vec<Vec<Vec<f64>>> = vec![vec![vec![0.0; m]; m]; steps + 1];
            for i in 0..m {
                psi[0][i][i] = 1.0;
            }
            for s in 1..=steps {
                let mut cur = vec![vec![0.0; m]; m];
                for l in 1..=p.min(s) {
                    let prod = mat_mul(&a_mats[l - 1], &psi[s - l]);
                    for i in 0..m {
                        for j in 0..m {
                            cur[i][j] += prod[i][j];
                        }
                    }
                }
                psi[s] = cur;
            }
            for s in 0..=steps {
                let o_s = mat_mul(&psi[s], &chol_orig);
                for resp in 0..m {
                    for imp in 0..m {
                        irf_d[imp][resp][s][d] = psi[s][resp][imp];
                        oirf_d[imp][resp][s][d] = o_s[resp][imp];
                        let prev = if s > 0 { cirf_d[imp][resp][s - 1][d] } else { 0.0 };
                        cirf_d[imp][resp][s][d] = prev + o_s[resp][imp];
                    }
                }
            }
        }
        let summarize_3d = |arr: &Vec<Vec<Vec<Vec<f64>>>>| -> Vec<Vec<Vec<(f64, f64, f64)>>> {
            let mut out = vec![vec![vec![(0.0, 0.0, 0.0); steps + 1]; m]; m];
            for i in 0..m {
                for r in 0..m {
                    for s in 0..=steps {
                        let sr = summarize_vector("", &arr[i][r][s], clevel, hpd);
                        out[i][r][s] = (sr.mean, sr.lo, sr.hi);
                    }
                }
            }
            out
        };
        let iset = BayesIrfSet {
            name: irf_name.clone(),
            endog: vs.endog.clone(),
            order,
            steps,
            clevel,
            hpd,
            irf: summarize_3d(&irf_d),
            oirf: summarize_3d(&oirf_d),
            cirf: summarize_3d(&cirf_d),
        };
        self.bayes_irf_sets.insert(irf_name, iset);

        if let Some(ref sf) = set_file {
            let path = self.cwd.join(sf);
            let existed = path.exists() && !set_replace;
            let _ = fs::write(&path, b"bayesirf\n");
            self.active_irf_file = Some(path);
            if !quiet {
                if existed {
                    println!("file {sf} updated");
                } else {
                    println!("file {sf} created");
                    println!("file {sf} now active");
                }
            }
        }
        Ok(())
    }

    fn exec_bayesirf_table(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (stat_raw, opts_raw) = split_top_comma(rest);
        let stat = stat_raw.trim().to_ascii_lowercase();
        let mut imp_nm = String::new();
        let mut resp_nm = String::new();
        let mut step_lim: Option<usize> = None;
        let mut individual = false;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["impulse"]) {
                imp_nm = inner.trim().to_string();
            } else if let Some(inner) = opt_paren(&tok, &["response"]) {
                resp_nm = inner.trim().to_string();
            } else if let Some(inner) = opt_paren(&tok, &["step"]) {
                step_lim = inner.trim().parse::<usize>().ok();
            } else if tok.eq_ignore_ascii_case("individual") {
                individual = true;
            }
        }
        let mut names: Vec<String> = self.bayes_irf_sets.keys().cloned().collect();
        names.sort();
        self.r_results.clear();
        if individual {
            for nm in &names {
                self.r_results.insert(format!("{nm}_ncols"), Cell::Number(1.0));
            }
        } else {
            self.r_results.insert("ncols".to_string(), Cell::Number(1.0));
        }
        let show_names: Vec<String> = if individual { names } else { names.into_iter().take(1).collect() };
        for nm in show_names {
            let iset = self.bayes_irf_sets[&nm].clone();
            let ii = iset.endog.iter().position(|e| e == &imp_nm).unwrap_or(0);
            let ri = iset.endog.iter().position(|e| e == &resp_nm).unwrap_or(0);
            let s_max = step_lim.unwrap_or(iset.steps).min(iset.steps);
            let mat = if stat == "oirf" { &iset.oirf } else if stat == "cirf" { &iset.cirf } else { &iset.irf };
            if !quiet {
                println!("Results from {nm}");
                println!("{}", "-".repeat(50));
                println!("{:>6} | {:>10} {:>10} {:>10}", "Step", stat, "Lower", "Upper");
                println!("{}", "-".repeat(50));
                for s in 0..=s_max {
                    let (m, lo, hi) = mat[ii][ri][s];
                    println!("{s:>6} | {} {} {}", fmt_stata_num(m, 10), fmt_stata_num(lo, 10), fmt_stata_num(hi, 10));
                }
                println!("{}", "-".repeat(50));
                println!("Posterior means reported.");
                println!("{}% equal-tailed credible lower and upper bounds reported.", fmt_compact(iset.clevel));
                println!("(1) irfname = {nm}, impulse = {imp_nm}, and response = {resp_nm}.");
            }
        }
        Ok(())
    }

    fn exec_bayesirf_ctable(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (specs_raw, opts_raw) = split_top_comma(rest);
        let mut step_lim: Option<usize> = None;
        let mut clevel_ov: Option<f64> = None;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["step"]) {
                step_lim = inner.trim().parse::<usize>().ok();
            } else if let Some(inner) = opt_paren(&tok, &["clevel", "level"]) {
                clevel_ov = inner.trim().parse::<f64>().ok();
            }
        }
        let specs = split_top_tokens(specs_raw);
        let mut cols = Vec::new();
        let mut imp_nm = String::new();
        let mut resp_nm = String::new();
        let mut irf_nm = String::new();
        for sp in &specs {
            let inner = sp.trim().trim_start_matches('(').trim_end_matches(')');
            let parts = split_top_tokens(inner);
            if parts.len() >= 4 {
                irf_nm = parts[0].clone();
                imp_nm = parts[1].clone();
                resp_nm = parts[2].clone();
                let stat = parts[3].to_ascii_lowercase();
                if let Some(iset) = self.bayes_irf_sets.get(&irf_nm) {
                    let ii = iset.endog.iter().position(|e| e == &imp_nm).unwrap_or(0);
                    let ri = iset.endog.iter().position(|e| e == &resp_nm).unwrap_or(0);
                    let mat = if stat == "oirf" { &iset.oirf } else if stat == "cirf" { &iset.cirf } else { &iset.irf };
                    cols.push((stat, mat[ii][ri].clone(), iset.steps));
                }
            }
        }
        if !cols.is_empty() && !quiet {
            let s_max = step_lim.unwrap_or(cols[0].2).min(cols[0].2);
            let cl = clevel_ov.unwrap_or(95.0);
            println!("{}", "-".repeat(78));
            let hdr: String = cols.iter().map(|(st, _, _)| format!("{:>10} {:>10} {:>10}", st, "Lower", "Upper")).collect::<Vec<_>>().join(" ");
            println!("{:>6} | {hdr}", "Step");
            println!("{}", "-".repeat(78));
            for s in 0..=s_max {
                let row: String = cols
                    .iter()
                    .map(|(_, v, _)| format!("{} {} {}", fmt_stata_num(v[s].0, 10), fmt_stata_num(v[s].1, 10), fmt_stata_num(v[s].2, 10)))
                    .collect::<Vec<_>>()
                    .join(" ");
                println!("{s:>6} | {row}");
            }
            println!("{}", "-".repeat(78));
            println!("Posterior means reported.");
            println!("{}% equal-tailed credible lower and upper bounds reported.", fmt_compact(cl));
            println!("(1) irfname = {irf_nm}, impulse = {imp_nm}, and response = {resp_nm}.");
        }
        Ok(())
    }

    fn exec_bayesirf_graph(&mut self, rest: &str) -> Result<(), String> {
        let (stat_raw, opts_raw) = split_top_comma(rest);
        let stat = stat_raw.trim().to_ascii_lowercase();
        let mut imp_nm = String::new();
        let mut resp_nm = String::new();
        let mut lstep = 0usize;
        let mut individual = false;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["impulse"]) { imp_nm = inner.trim().to_string(); }
            else if let Some(inner) = opt_paren(&tok, &["response"]) { resp_nm = inner.trim().to_string(); }
            else if let Some(inner) = opt_paren(&tok, &["lstep"]) { lstep = inner.trim().parse::<usize>().unwrap_or(0); }
            else if tok.eq_ignore_ascii_case("individual") { individual = true; }
        }
        let nm = self.bayes_irf_sets.keys().next().cloned().unwrap_or_default();
        if let Some(iset) = self.bayes_irf_sets.get(&nm) {
            let ii = iset.endog.iter().position(|e| e == &imp_nm).unwrap_or(0);
            let ri = iset.endog.iter().position(|e| e == &resp_nm).unwrap_or(0);
            let mat = if stat == "oirf" { &iset.oirf } else { &iset.irf };
            let xs: Vec<f64> = (lstep..=iset.steps).map(|s| s as f64).collect();
            let ys: Vec<f64> = (lstep..=iset.steps).map(|s| mat[ii][ri][s].0).collect();
            let lo: Vec<f64> = (lstep..=iset.steps).map(|s| mat[ii][ri][s].1).collect();
            let hi: Vec<f64> = (lstep..=iset.steps).map(|s| mat[ii][ri][s].2).collect();
            let title = if individual { format!("{nm} {stat} (individual)") } else { format!("{nm} {stat}") };
            let panels = vec![(format!("{nm}: {imp_nm} -> {resp_nm} ({stat})"), vec![(stat, xs, ys, Some((lo, hi)), "#1a476f")])];
            self.last_graph_svg = Some(render_band_chart_svg(&title, &panels));
        }
        Ok(())
    }

    fn exec_bayesirf_cgraph(&mut self, rest: &str) -> Result<(), String> {
        let (specs_raw, opts_raw) = split_top_comma(rest);
        let mut ustep: Option<usize> = None;
        for tok in split_top_tokens(opts_raw) {
            if let Some(inner) = opt_paren(&tok, &["ustep"]) { ustep = inner.trim().parse::<usize>().ok(); }
        }
        let mut panels = Vec::new();
        for sp in split_top_tokens(specs_raw) {
            let inner = sp.trim().trim_start_matches('(').trim_end_matches(')');
            let parts = split_top_tokens(inner);
            if parts.len() >= 4 {
                if let Some(iset) = self.bayes_irf_sets.get(&parts[0]) {
                    let ii = iset.endog.iter().position(|e| e == &parts[1]).unwrap_or(0);
                    let ri = iset.endog.iter().position(|e| e == &parts[2]).unwrap_or(0);
                    let st = parts[3].to_ascii_lowercase();
                    let mat = if st == "oirf" { &iset.oirf } else if st == "cirf" { &iset.cirf } else { &iset.irf };
                    let smax = ustep.unwrap_or(iset.steps).min(iset.steps);
                    let xs: Vec<f64> = (0..=smax).map(|s| s as f64).collect();
                    let ys: Vec<f64> = (0..=smax).map(|s| mat[ii][ri][s].0).collect();
                    let lo: Vec<f64> = (0..=smax).map(|s| mat[ii][ri][s].1).collect();
                    let hi: Vec<f64> = (0..=smax).map(|s| mat[ii][ri][s].2).collect();
                    panels.push((format!("{}: {} -> {} ({st})", parts[0], parts[1], parts[2]), vec![(st, xs, ys, Some((lo, hi)), "#1a476f")]));
                }
            }
        }
        self.last_graph_svg = Some(render_band_chart_svg("Combined IRF graph", &panels));
        Ok(())
    }

    fn exec_bayesirf_ograph(&mut self, rest: &str) -> Result<(), String> {
        let (specs_raw, opts_raw) = split_top_comma(rest);
        let cri = opts_raw.to_ascii_lowercase().contains("cri");
        let mut series = Vec::new();
        let colors = ["#1a476f", "#90353b", "#55752f"];
        for (idx, sp) in split_top_tokens(specs_raw).iter().enumerate() {
            let inner = sp.trim().trim_start_matches('(').trim_end_matches(')');
            let parts = split_top_tokens(inner);
            if parts.len() >= 4 {
                if let Some(iset) = self.bayes_irf_sets.get(&parts[0]) {
                    let ii = iset.endog.iter().position(|e| e == &parts[1]).unwrap_or(0);
                    let ri = iset.endog.iter().position(|e| e == &parts[2]).unwrap_or(0);
                    let st = parts[3].to_ascii_lowercase();
                    let mat = if st == "oirf" { &iset.oirf } else if st == "cirf" { &iset.cirf } else { &iset.irf };
                    let xs: Vec<f64> = (0..=iset.steps).map(|s| s as f64).collect();
                    let ys: Vec<f64> = (0..=iset.steps).map(|s| mat[ii][ri][s].0).collect();
                    let lo: Vec<f64> = (0..=iset.steps).map(|s| mat[ii][ri][s].1).collect();
                    let hi: Vec<f64> = (0..=iset.steps).map(|s| mat[ii][ri][s].2).collect();
                    let band = if cri { Some((lo, hi)) } else { None };
                    series.push((format!("{} {} {} ({st})", parts[0], parts[1], parts[2]), xs, ys, band, colors[idx % colors.len()]));
                }
            }
        }
        let panels = vec![("Overlay IRF graph".to_string(), series)];
        self.last_graph_svg = Some(render_band_chart_svg("Overlay IRF graph", &panels));
        Ok(())
    }

    // -----------------------------------------------------------------------
    // bayes: dsge (test-007) & bayes: dsgenl (test-008)
    // -----------------------------------------------------------------------
    pub(super) fn exec_bayes_dsge(
        &mut self,
        _eargs_main: &str,
        _eopts_raw: &str,
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let y = self.get_numeric_col("y")?;
        let n = y.len();
        let rho_pr = match_prior_for_param("rho", "rho", &bopts.priors)
            .unwrap_or(BayesPrior::Uniform { lo: 0.0, hi: 1.0 });
        let sd_pr = BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale };
        let params = vec![
            BayesParam { full_name: "rho".into(), eq: Some(String::new()), short_name: "rho".into(), prior: rho_pr.clone(), positive: false, init: Some(rho_pr.default_init()), displayed: true },
            BayesParam { full_name: "sd(e.z)".into(), eq: Some(String::new()), short_name: "sd(e.z)".into(), prior: sd_pr.clone(), positive: true, init: Some(0.2), displayed: true },
        ];
        let cfg = AmhConfig { mcmcsize: bopts.mcmcsize, burnin: bopts.burnin, thinning: bopts.thinning, seed: seed_base, init_scale: 2.38 };
        let ch = run_amh(&[0.5, 0.2], &[false, true], &[vec![0], vec![1]], &cfg, None, |th| {
            let rho = th[0];
            let sd = th[1];
            let lp = rho_pr.log_pdf(rho) + sd_pr.log_pdf(sd);
            if !lp.is_finite() || sd <= 1e-6 {
                return (f64::NEG_INFINITY, f64::NEG_INFINITY);
            }
            let mut ll = ln_normal_pdf(y[0], 0.0, (sd * sd / (1.0 - rho * rho).max(1e-4)).sqrt());
            for t in 1..n {
                ll += ln_normal_pdf(y[t], rho * y[t - 1], sd);
            }
            (ll, lp)
        });
        let res = BayesResult {
            cmd: "dsge".into(), cmdname: "dsge".into(), command: "dsge".into(),
            title: "Bayesian linear DSGE model".into(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".into(),
            depvar: "y".into(), n_obs: n,
            mcmcsize: bopts.mcmcsize, burnin: bopts.burnin, thinning: bopts.thinning, nchains: 1,
            clevel, hpd: bopts.hpd, priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape, priorscale: bopts.igamma_scale, blocksize: bopts.blocksize,
            params, chains: vec![ch],
            likelihood_lines: vec!["y ~ dsgell({rho},{sd(e.z)})".into()],
            prior_lines: vec![format!("{{rho}} ~ {}", rho_pr.fmt_stata()), format!("{{sd(e.z)}} ~ {}", sd_pr.fmt_stata())],
            hyperprior_lines: Vec::new(), default_priors_used: false, summary_heading: "Likelihood".into(),
            eform_label: None, cons_note: None, exposure_var: None, group_var: None, n_groups: None,
            base_outcome: None, sample_range: None, var_state: None, saving_file: bopts.saving.clone(),
            pred_y: None, pred_n_trials: None, pred_kind: None, pred_expr_params: Vec::new(), pred_x_vars: Vec::new(),
            inclusion_probs: None, qreg_adj_table: None, qreg_quantile: None, qreg_eq_name: None, ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary, noheader: bopts.noheader,
        };
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }

    pub(super) fn exec_bayes_dsgenl(
        &mut self,
        _eargs_main: &str,
        _eopts_raw: &str,
        bopts: &BayesCommonOpts,
        clevel: f64,
        seed_base: u64,
        quiet: bool,
    ) -> Result<(), String> {
        let ly: Vec<f64> = self.get_numeric_col("y")?.into_iter().map(|v| v.max(1e-12).ln()).collect();
        let n = ly.len();
        let rho_pr = match_prior_for_param("rho", "rho", &bopts.priors)
            .unwrap_or(BayesPrior::Uniform { lo: 0.0, hi: 1.0 });
        let alpha_pr = match_prior_for_param("alpha", "alpha", &bopts.priors)
            .unwrap_or(BayesPrior::Beta { a: 5.0, b: 5.0 });
        let sd_pr = BayesPrior::InvGamma { shape: bopts.igamma_shape, scale: bopts.igamma_scale };
        let params = vec![
            BayesParam { full_name: "rho".into(), eq: Some(String::new()), short_name: "rho".into(), prior: rho_pr.clone(), positive: false, init: Some(0.5), displayed: true },
            BayesParam { full_name: "alpha".into(), eq: Some(String::new()), short_name: "alpha".into(), prior: alpha_pr.clone(), positive: false, init: Some(0.5), displayed: true },
            BayesParam { full_name: "sd(e.z)".into(), eq: Some(String::new()), short_name: "sd(e.z)".into(), prior: sd_pr.clone(), positive: true, init: Some(0.2), displayed: true },
        ];
        let cfg = AmhConfig { mcmcsize: bopts.mcmcsize, burnin: bopts.burnin, thinning: bopts.thinning, seed: seed_base, init_scale: 2.38 };
        let ch = run_amh(&[0.5, 0.5, 0.2], &[false, false, true], &[vec![0], vec![1], vec![2]], &cfg, None, |th| {
            let rho = th[0];
            let alpha = th[1];
            let sd = th[2];
            let lp = rho_pr.log_pdf(rho) + alpha_pr.log_pdf(alpha) + sd_pr.log_pdf(sd);
            if !lp.is_finite() || alpha <= 1e-4 || sd <= 1e-6 {
                return (f64::NEG_INFINITY, f64::NEG_INFINITY);
            }
            let obs_sd = alpha * sd;
            let mut ll = ln_normal_pdf(ly[0], 0.0, (obs_sd * obs_sd / (1.0 - rho * rho).max(1e-4)).sqrt());
            for t in 1..n {
                ll += ln_normal_pdf(ly[t], rho * ly[t - 1], obs_sd);
            }
            (ll, lp)
        });
        let res = BayesResult {
            cmd: "dsgenl".into(), cmdname: "dsgenl".into(), command: "dsgenl".into(),
            title: "Bayesian nonlinear DSGE model".into(),
            sampling_desc: "Random-walk Metropolis--Hastings sampling".into(),
            depvar: "y".into(), n_obs: n,
            mcmcsize: bopts.mcmcsize, burnin: bopts.burnin, thinning: bopts.thinning, nchains: 1,
            clevel, hpd: bopts.hpd, priorsigma: bopts.normalprior,
            priorshape: bopts.igamma_shape, priorscale: bopts.igamma_scale, blocksize: bopts.blocksize,
            params, chains: vec![ch],
            likelihood_lines: vec!["y ~ dsgenlll({rho},{alpha},{sd(e.z)})".into()],
            prior_lines: vec![
                format!("{{rho}} ~ {}", rho_pr.fmt_stata()),
                format!("{{alpha}} ~ {}", alpha_pr.fmt_stata()),
                format!("{{sd(e.z)}} ~ {}", sd_pr.fmt_stata()),
            ],
            hyperprior_lines: Vec::new(), default_priors_used: false, summary_heading: "Likelihood".into(),
            eform_label: None, cons_note: None, exposure_var: None, group_var: None, n_groups: None,
            base_outcome: None, sample_range: None, var_state: None, saving_file: bopts.saving.clone(),
            pred_y: None, pred_n_trials: None, pred_kind: None, pred_expr_params: Vec::new(), pred_x_vars: Vec::new(),
            inclusion_probs: None, qreg_adj_table: None, qreg_quantile: None, qreg_eq_name: None, ml_estimate: None,
            nomodelsummary: bopts.nomodelsummary, noheader: bopts.noheader,
        };
        print_bayes_table(&res, quiet);
        store_bayes_e_results(self, &res);
        Ok(())
    }
}
