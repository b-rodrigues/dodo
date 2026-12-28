use super::*;

#[derive(Default, Clone, Copy)]
struct TwowayOpts {
    chi2: bool,
    lrchi2: bool,
    v: bool,
    gamma: bool,
    taub: bool,
    exact: bool,
    show_row: bool,
    show_col: bool,
    show_cell: bool,
    nofreq: bool,
    nokey: bool,
    nolabel: bool,
}

fn stata_weighted_percentile(sorted_xw: &[(f64, f64)], total_w: f64, p: f64) -> f64 {
    if sorted_xw.is_empty() || total_w <= 0.0 {
        return f64::NAN;
    }
    let target = total_w * p / 100.0;
    let mut cum = 0.0;
    for i in 0..sorted_xw.len() {
        cum += sorted_xw[i].1;
        if (cum - target).abs() <= 1e-12 * total_w && i + 1 < sorted_xw.len() {
            return 0.5 * (sorted_xw[i].0 + sorted_xw[i + 1].0);
        }
        if cum > target {
            return sorted_xw[i].0;
        }
    }
    sorted_xw.last().unwrap().0
}

fn fisher_exact_2x2(a: usize, b: usize, c: usize, d: usize) -> (f64, f64) {
    let ai = a as i64;
    let r0 = (a + b) as i64;
    let r1 = (c + d) as i64;
    let c0 = (a + c) as i64;
    let total = r0 + r1;
    let lg = crate::regression::ln_gamma;
    let log_choose = |n: i64, k: i64| -> f64 {
        if k < 0 || k > n {
            f64::NEG_INFINITY
        } else {
            lg(n as f64 + 1.0) - lg(k as f64 + 1.0) - lg((n - k) as f64 + 1.0)
        }
    };
    let log_denom = log_choose(total, c0);
    let pmf = |x: i64| -> f64 {
        (log_choose(r0, x) + log_choose(r1, c0 - x) - log_denom).exp()
    };
    let x_min = (c0 - r1).max(0);
    let x_max = r0.min(c0);
    let p_obs = pmf(ai);
    let mut p_lo = 0.0;
    let mut p_hi = 0.0;
    let mut p_two = 0.0;
    for x in x_min..=x_max {
        let px = pmf(x);
        if x <= ai {
            p_lo += px;
        }
        if x >= ai {
            p_hi += px;
        }
        if px <= p_obs * (1.0 + 1e-10) {
            p_two += px;
        }
    }
    (p_two.min(1.0), p_lo.min(p_hi).min(1.0))
}

fn fisher_exact_rxc(table: &[Vec<usize>]) -> Option<f64> {
    let nr = table.len();
    let nc = table.first()?.len();
    if nr < 2 || nc < 2 {
        return Some(1.0);
    }
    if nr == 2 && nc == 2 {
        return Some(fisher_exact_2x2(table[0][0], table[0][1], table[1][0], table[1][1]).0);
    }

    let orig_r: Vec<usize> = table.iter().map(|row| row.iter().sum()).collect();
    let orig_c: Vec<usize> = (0..nc)
        .map(|ci| table.iter().map(|row| row[ci]).sum())
        .collect();
    let total: usize = orig_r.iter().sum();
    if total == 0 {
        return Some(1.0);
    }

    // Transpose if nr > nc so fewer rows are iterated; sort rows and cols ascending
    // to tighten the backtracking tree.
    let mut row_sums = if nr <= nc { orig_r.clone() } else { orig_c.clone() };
    let mut col_sums = if nr <= nc { orig_c.clone() } else { orig_r.clone() };
    row_sums.retain(|&v| v > 0);
    col_sums.retain(|&v| v > 0);
    let m = row_sums.len();
    let k = col_sums.len();
    if m < 2 || k < 2 {
        return Some(1.0);
    }
    row_sums.sort_unstable();
    col_sums.sort_unstable();

    let mut ln_fact = vec![0.0_f64; total + 1];
    for i in 1..=total {
        ln_fact[i] = ln_fact[i - 1] + (i as f64).ln();
    }

    let mut ln_c = -ln_fact[total];
    for &r in &row_sums {
        ln_c += ln_fact[r];
    }
    for &c in &col_sums {
        ln_c += ln_fact[c];
    }
    let mut obs_sum_lf = 0.0;
    for row in table {
        for &x in row {
            obs_sum_lf += ln_fact[x];
        }
    }
    let ln_p_obs = ln_c - obs_sum_lf;
    let cutoff = obs_sum_lf - 1e-10;

    struct EnumState<'a> {
        m: usize,
        k: usize,
        ln_fact: &'a [f64],
        ln_c: f64,
        cutoff: f64,
        p_sum: f64,
        nodes: usize,
        max_nodes: usize,
        aborted: bool,
    }

    impl<'a> EnumState<'a> {
        fn dfs(
            &mut self,
            i: usize,
            j: usize,
            rr: &mut [i64],
            cc: &mut [i64],
            cur_lf: f64,
        ) {
            if self.aborted {
                return;
            }
            self.nodes += 1;
            if self.nodes > self.max_nodes {
                self.aborted = true;
                return;
            }
            if i == self.m - 1 {
                let mut sum_lf = cur_lf;
                for &rem in cc.iter() {
                    if rem < 0 {
                        return;
                    }
                    sum_lf += self.ln_fact[rem as usize];
                }
                if sum_lf >= self.cutoff {
                    self.p_sum += (self.ln_c - sum_lf).exp();
                }
                return;
            }
            if j == self.k - 1 {
                let x = rr[i];
                if x < 0 || x > cc[j] {
                    return;
                }
                let saved_c = cc[j];
                cc[j] -= x;
                let saved_r = rr[i];
                rr[i] = 0;
                self.dfs(i + 1, 0, rr, cc, cur_lf + self.ln_fact[x as usize]);
                rr[i] = saved_r;
                cc[j] = saved_c;
                return;
            }
            let rem_c_after: i64 = cc[j + 1..].iter().sum();
            let rem_r_after: i64 = rr[i + 1..].iter().sum();
            let lo = (rr[i] - rem_c_after).max(cc[j] - rem_r_after).max(0);
            let hi = rr[i].min(cc[j]);
            if lo > hi {
                return;
            }
            for x in lo..=hi {
                rr[i] -= x;
                cc[j] -= x;
                self.dfs(i, j + 1, rr, cc, cur_lf + self.ln_fact[x as usize]);
                rr[i] += x;
                cc[j] += x;
                if self.aborted {
                    return;
                }
            }
        }
    }

    let _ = ln_p_obs;
    let mut state = EnumState {
        m,
        k,
        ln_fact: &ln_fact,
        ln_c,
        cutoff,
        p_sum: 0.0,
        nodes: 0,
        max_nodes: 20_000_000,
        aborted: false,
    };
    let mut rr: Vec<i64> = row_sums.iter().map(|&v| v as i64).collect();
    let mut cc: Vec<i64> = col_sums.iter().map(|&v| v as i64).collect();
    state.dfs(0, 0, &mut rr, &mut cc, 0.0);
    if state.aborted {
        None
    } else {
        Some(state.p_sum.min(1.0))
    }
}

fn render_twoway_table(
    row_var: &str,
    col_var: &str,
    row_labels: &[String],
    col_labels: &[String],
    table: &[Vec<usize>],
    opts: &TwowayOpts,
    quiet: bool,
) -> HashMap<String, Cell> {
    let nr = row_labels.len();
    let nc = col_labels.len();
    let row_totals: Vec<usize> = table.iter().map(|row| row.iter().sum()).collect();
    let col_totals: Vec<usize> = (0..nc)
        .map(|ci| table.iter().map(|row| row[ci]).sum())
        .collect();
    let grand_total: usize = row_totals.iter().sum();

    let mut r_map = HashMap::new();
    r_map.insert("N".to_string(), Cell::Number(grand_total as f64));
    r_map.insert("r".to_string(), Cell::Number(nr as f64));
    r_map.insert("c".to_string(), Cell::Number(nc as f64));

    let mut pearson_chi2: Option<f64> = None;
    let mut pearson_p: Option<f64> = None;
    let mut lr_chi2: Option<f64> = None;
    let mut lr_p: Option<f64> = None;
    let mut cramers_v: Option<f64> = None;
    let mut gamma_res: Option<(f64, f64)> = None;
    let mut taub_res: Option<(f64, f64)> = None;
    let mut exact_res: Option<(f64, Option<f64>)> = None;

    let df_usize = nr.saturating_sub(1) * nc.saturating_sub(1);
    let df_f = df_usize as f64;

    if grand_total > 0 && nr > 0 && nc > 0 {
        let n_f = grand_total as f64;
        if opts.chi2 || opts.v {
            let mut chi2 = 0.0;
            for (ri, row) in table.iter().enumerate() {
                for (ci, &obs) in row.iter().enumerate() {
                    let expected = (row_totals[ri] as f64) * (col_totals[ci] as f64) / n_f;
                    if expected > 0.0 {
                        let diff = (obs as f64) - expected;
                        chi2 += diff * diff / expected;
                    }
                }
            }
            if opts.chi2 {
                pearson_chi2 = Some(chi2);
                r_map.insert("chi2".to_string(), Cell::Number(chi2));
                if nr > 1 && nc > 1 {
                    let p = crate::regression::chi2_sf(chi2, df_f);
                    pearson_p = Some(p);
                    r_map.insert("p".to_string(), Cell::Number(p));
                }
            }
            if opts.v && nr > 1 && nc > 1 {
                let v = if nr == 2 && nc == 2 {
                    let a = table[0][0] as f64;
                    let b = table[0][1] as f64;
                    let c = table[1][0] as f64;
                    let d = table[1][1] as f64;
                    let denom = ((row_totals[0] as f64)
                        * (row_totals[1] as f64)
                        * (col_totals[0] as f64)
                        * (col_totals[1] as f64))
                        .sqrt();
                    if denom > 0.0 {
                        (a * d - b * c) / denom
                    } else {
                        0.0
                    }
                } else {
                    let m = (nr - 1).min(nc - 1) as f64;
                    (chi2 / (n_f * m)).sqrt()
                };
                cramers_v = Some(v);
                r_map.insert("CramersV".to_string(), Cell::Number(v));
            }
        }
        if opts.lrchi2 {
            let mut g2 = 0.0;
            for (ri, row) in table.iter().enumerate() {
                for (ci, &obs) in row.iter().enumerate() {
                    if obs > 0 {
                        let expected = (row_totals[ri] as f64) * (col_totals[ci] as f64) / n_f;
                        if expected > 0.0 {
                            g2 += 2.0 * (obs as f64) * ((obs as f64) / expected).ln();
                        }
                    }
                }
            }
            lr_chi2 = Some(g2);
            r_map.insert("chi2_lr".to_string(), Cell::Number(g2));
            if nr > 1 && nc > 1 {
                let p = crate::regression::chi2_sf(g2, df_f);
                lr_p = Some(p);
                r_map.insert("p_lr".to_string(), Cell::Number(p));
            }
        }
        if (opts.gamma || opts.taub) && nr > 1 && nc > 1 {
            let mut a_mat = vec![vec![0.0_f64; nc]; nr];
            let mut d_mat = vec![vec![0.0_f64; nc]; nr];
            let mut p2 = 0.0_f64;
            let mut q2 = 0.0_f64;
            for i in 0..nr {
                for j in 0..nc {
                    let mut conc = 0.0;
                    let mut disc = 0.0;
                    for k in 0..nr {
                        for l in 0..nc {
                            let val = table[k][l] as f64;
                            if (k > i && l > j) || (k < i && l < j) {
                                conc += val;
                            } else if (k > i && l < j) || (k < i && l > j) {
                                disc += val;
                            }
                        }
                    }
                    a_mat[i][j] = conc;
                    d_mat[i][j] = disc;
                    let nij = table[i][j] as f64;
                    p2 += nij * conc;
                    q2 += nij * disc;
                }
            }
            if opts.gamma && (p2 + q2) > 0.0 {
                let denom = p2 + q2;
                let g = (p2 - q2) / denom;
                let mut sum_sq = 0.0;
                for i in 0..nr {
                    for j in 0..nc {
                        let nij = table[i][j] as f64;
                        let term = q2 * a_mat[i][j] - p2 * d_mat[i][j];
                        sum_sq += nij * term * term;
                    }
                }
                let ase = 4.0 * sum_sq.sqrt() / (denom * denom);
                gamma_res = Some((g, ase));
                r_map.insert("gamma".to_string(), Cell::Number(g));
                r_map.insert("ase_gam".to_string(), Cell::Number(ase));
            }
            if opts.taub {
                let sum_r2: f64 = row_totals.iter().map(|&r| (r as f64) * (r as f64)).sum();
                let sum_c2: f64 = col_totals.iter().map(|&c| (c as f64) * (c as f64)).sum();
                let dr = n_f * n_f - sum_r2;
                let dc = n_f * n_f - sum_c2;
                let w = (dr * dc).sqrt();
                if w > 0.0 {
                    let tb = (p2 - q2) / w;
                    let mut sum_sq = 0.0;
                    for i in 0..nr {
                        let ri_bar = n_f - row_totals[i] as f64;
                        for j in 0..nc {
                            let cj_bar = n_f - col_totals[j] as f64;
                            let nij = table[i][j] as f64;
                            let dij = a_mat[i][j] - d_mat[i][j];
                            let phi = 2.0 * w * dij - tb * (dc * ri_bar + dr * cj_bar);
                            sum_sq += nij * phi * phi;
                        }
                    }
                    let ase = sum_sq.sqrt() / (w * w);
                    taub_res = Some((tb, ase));
                    r_map.insert("taub".to_string(), Cell::Number(tb));
                    r_map.insert("ase_taub".to_string(), Cell::Number(ase));
                }
            }
        }
        if opts.exact && nr > 1 && nc > 1 {
            if nr == 2 && nc == 2 {
                let (p_two, p_one) =
                    fisher_exact_2x2(table[0][0], table[0][1], table[1][0], table[1][1]);
                r_map.insert("p_exact".to_string(), Cell::Number(p_two));
                r_map.insert("p1_exact".to_string(), Cell::Number(p_one));
                exact_res = Some((p_two, Some(p_one)));
            } else if let Some(p_two) = fisher_exact_rxc(table) {
                r_map.insert("p_exact".to_string(), Cell::Number(p_two));
                exact_res = Some((p_two, None));
            }
        }
    }

    if !quiet {
        let show_freq = !opts.nofreq;
        let has_pcts = opts.show_row || opts.show_col || opts.show_cell;
        if !opts.nokey && has_pcts {
            println!("+-------------------+");
            println!("| Key               |");
            println!("|-------------------|");
            if show_freq {
                println!("|     frequency     |");
            }
            if opts.show_row {
                println!("|  row percentage   |");
            }
            if opts.show_col {
                println!("| column percentage |");
            }
            if opts.show_cell {
                println!("|  cell percentage  |");
            }
            println!("+-------------------+");
            println!();
        }
        let rwidth = row_labels
            .iter()
            .map(|s| s.len())
            .max()
            .unwrap_or(0)
            .max(row_var.len())
            .max(12);
        let cwidth = col_labels
            .iter()
            .map(|s| s.len())
            .max()
            .unwrap_or(0)
            .max(grand_total.to_string().len())
            .max(9);
        let sep_len = rwidth + 2 + (nc + 1) * (cwidth + 1) + 2;
        println!("{:>rwidth$}   {col_var}", "");
        print!("{row_var:>rwidth$}  ");
        for cl in col_labels {
            print!(" {:>cwidth$}", cl);
        }
        println!("   {:>cwidth$}", "Total");
        println!("{}", "-".repeat(sep_len));
        for (ri, rlabel) in row_labels.iter().enumerate() {
            let rsum = row_totals[ri];
            let mut label_printed = false;
            if show_freq {
                print!("{rlabel:>rwidth$}  ");
                label_printed = true;
                for &v in &table[ri] {
                    print!(" {:>cwidth$}", v);
                }
                println!("   {:>cwidth$}", rsum);
            }
            if opts.show_row {
                if label_printed {
                    print!("{:>rwidth$}  ", "");
                } else {
                    print!("{rlabel:>rwidth$}  ");
                    label_printed = true;
                }
                for &v in &table[ri] {
                    let pct = if rsum > 0 {
                        100.0 * v as f64 / rsum as f64
                    } else {
                        0.0
                    };
                    print!(" {:>cwidth$.2}", pct);
                }
                println!("   {:>cwidth$.2}", if rsum > 0 { 100.0 } else { 0.0 });
            }
            if opts.show_col {
                if label_printed {
                    print!("{:>rwidth$}  ", "");
                } else {
                    print!("{rlabel:>rwidth$}  ");
                    label_printed = true;
                }
                for (ci, &v) in table[ri].iter().enumerate() {
                    let ct = col_totals[ci];
                    let pct = if ct > 0 {
                        100.0 * v as f64 / ct as f64
                    } else {
                        0.0
                    };
                    print!(" {:>cwidth$.2}", pct);
                }
                let tot_pct = if grand_total > 0 {
                    100.0 * rsum as f64 / grand_total as f64
                } else {
                    0.0
                };
                println!("   {:>cwidth$.2}", tot_pct);
            }
            if opts.show_cell {
                if label_printed {
                    print!("{:>rwidth$}  ", "");
                } else {
                    print!("{rlabel:>rwidth$}  ");
                }
                for &v in &table[ri] {
                    let pct = if grand_total > 0 {
                        100.0 * v as f64 / grand_total as f64
                    } else {
                        0.0
                    };
                    print!(" {:>cwidth$.2}", pct);
                }
                let tot_pct = if grand_total > 0 {
                    100.0 * rsum as f64 / grand_total as f64
                } else {
                    0.0
                };
                println!("   {:>cwidth$.2}", tot_pct);
            }
            if has_pcts {
                println!("{}", "-".repeat(sep_len));
            }
        }
        if !has_pcts {
            println!("{}", "-".repeat(sep_len));
        }
        let mut tot_label_printed = false;
        if show_freq {
            print!("{:>rwidth$}  ", "Total");
            tot_label_printed = true;
            for &ct in &col_totals {
                print!(" {:>cwidth$}", coef_table::fmt_int_commas(ct));
            }
            println!("   {:>cwidth$}", coef_table::fmt_int_commas(grand_total));
        }
        if opts.show_row {
            if tot_label_printed {
                print!("{:>rwidth$}  ", "");
            } else {
                print!("{:>rwidth$}  ", "Total");
                tot_label_printed = true;
            }
            for &ct in &col_totals {
                let pct = if grand_total > 0 {
                    100.0 * ct as f64 / grand_total as f64
                } else {
                    0.0
                };
                print!(" {:>cwidth$.2}", pct);
            }
            println!("   {:>cwidth$.2}", if grand_total > 0 { 100.0 } else { 0.0 });
        }
        if opts.show_col {
            if tot_label_printed {
                print!("{:>rwidth$}  ", "");
            } else {
                print!("{:>rwidth$}  ", "Total");
                tot_label_printed = true;
            }
            for &ct in &col_totals {
                print!(" {:>cwidth$.2}", if ct > 0 { 100.0 } else { 0.0 });
            }
            println!("   {:>cwidth$.2}", if grand_total > 0 { 100.0 } else { 0.0 });
        }
        if opts.show_cell {
            if tot_label_printed {
                print!("{:>rwidth$}  ", "");
            } else {
                print!("{:>rwidth$}  ", "Total");
            }
            for &ct in &col_totals {
                let pct = if grand_total > 0 {
                    100.0 * ct as f64 / grand_total as f64
                } else {
                    0.0
                };
                print!(" {:>cwidth$.2}", pct);
            }
            println!("   {:>cwidth$.2}", if grand_total > 0 { 100.0 } else { 0.0 });
        }
        if pearson_chi2.is_some()
            || lr_chi2.is_some()
            || cramers_v.is_some()
            || gamma_res.is_some()
            || taub_res.is_some()
            || exact_res.is_some()
        {
            println!();
        }
        if let Some(chi2) = pearson_chi2 {
            let p = pearson_p.unwrap_or(1.0);
            println!("          Pearson chi2({df_usize}) = {chi2:>8.4}   Pr = {p:.3}");
        }
        if let Some(g2) = lr_chi2 {
            let p = lr_p.unwrap_or(1.0);
            println!(" Likelihood-ratio chi2({df_usize}) = {g2:>8.4}   Pr = {p:.3}");
        }
        if let Some(v) = cramers_v {
            println!("               Cramér's V = {v:>8.4}");
        }
        if let Some((g, ase)) = gamma_res {
            println!("                    gamma = {g:>8.4}  ASE = {ase:.3}");
        }
        if let Some((tb, ase)) = taub_res {
            println!("          Kendall's tau-b = {tb:>8.4}  ASE = {ase:.3}");
        }
        if let Some((p_two, p_one)) = exact_res {
            println!("           Fisher's exact =                 {p_two:.3}");
            if let Some(p1) = p_one {
                println!("   1-sided Fisher's exact =                 {p1:.3}");
            }
        }
    }

    r_map
}

impl Interpreter {

    pub(super) fn exec_summarize(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut meanonly = false;
        let mut detail = false;
        let mut use_format = false;
        for option in split_option_tokens(options) {
            if option.eq_ignore_ascii_case("meanonly") || option.eq_ignore_ascii_case("mean") {
                meanonly = true;
            } else if matches!(
                option.to_ascii_lowercase().as_str(),
                "d" | "de" | "det" | "deta" | "detai" | "detail"
            ) {
                detail = true;
            } else if matches!(
                option.to_ascii_lowercase().as_str(),
                "f" | "fo" | "for" | "form" | "forma" | "format"
            ) {
                use_format = true;
            } else if parse_paren_option(&option, &["separator", "sep"]).is_some() {
                // display-only separator rule frequency
            } else {
                return Err(format!("summarize option is not implemented: {option}"));
            }
        }
        let default_weight_assumed = {
            let mut found = false;
            let mut from = 0usize;
            while let Some(rel_open) = main[from..].find('[') {
                let open = from + rel_open;
                let Some(rel_close) = main[open..].find(']') else {
                    break;
                };
                let inside = main[open + 1..open + rel_close].trim();
                if let Some(eq) = inside.find('=') {
                    let wtype = inside[..eq].trim().to_ascii_lowercase();
                    if wtype == "w" || wtype == "weight" {
                        found = true;
                        break;
                    }
                }
                from = open + rel_close + 1;
            }
            found
        };
        let (main_nw, weight_raw) = split_weight_clause(main)?;
        let (main, qualifiers) = split_qualifiers(&main_nw)?;
        let (items, mask, partitions, key_columns, weight_spec) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            // Each item is `(display_name, col_index, optional_factor_level)`
            let items: Vec<(String, usize, Option<f64>)> = if main.trim().is_empty() {
                (0..dataset.variables.len())
                    .map(|c| (dataset.variables[c].name.clone(), c, None))
                    .collect()
            } else {
                let mut out = Vec::new();
                for tok in main.split_whitespace() {
                    if let Some((lvl_str, var_str)) = tok.split_once('.') {
                        if !lvl_str.is_empty() && !var_str.is_empty() && !var_str.contains('.') {
                            let ll = lvl_str.to_ascii_lowercase();
                            if ll == "i" || ll == "ibn" || ll.starts_with("ib") {
                                let col = dataset.column_index(var_str)?;
                                let vname = dataset.variables[col].name.clone();
                                let mut levels: Vec<f64> = Vec::new();
                                for r in 0..dataset.row_count() {
                                    if let Some(v) = dataset.rows[r][col].as_number() {
                                        if !levels.iter().any(|u| (*u - v).abs() < 1e-12) {
                                            levels.push(v);
                                        }
                                    }
                                }
                                levels.sort_by(f64::total_cmp);
                                for lv in levels {
                                    let lv_s = if (lv - lv.round()).abs() < 1e-9 {
                                        format!("{}", lv.round() as i64)
                                    } else {
                                        format!("{lv}")
                                    };
                                    let display_name = super::coef_table::lookup_value_label(
                                        Some(dataset),
                                        &vname,
                                        &lv_s,
                                    )
                                    .unwrap_or_else(|| format!("{lv_s}.{vname}"));
                                    out.push((display_name, col, Some(lv)));
                                }
                                continue;
                            }
                            let num_part = ll
                                .strip_suffix("bn")
                                .or_else(|| ll.strip_suffix('b'))
                                .unwrap_or(ll.as_str());
                            if let Ok(level) = num_part.parse::<f64>() {
                                let col = dataset.column_index(var_str)?;
                                out.push((tok.to_string(), col, Some(level)));
                                continue;
                            }
                        }
                    }
                    for c in expand_varlist_columns(dataset, tok)? {
                        out.push((dataset.variables[c].name.clone(), c, None));
                    }
                }
                out
            };
            let weight_spec = match &weight_raw {
                Some((kind, wvar)) => Some((*kind, dataset.column_index(wvar)?)),
                None => None,
            };
            if detail
                && matches!(
                    weight_spec,
                    Some((k, _)) if k != WeightKind::FWeight && k != WeightKind::AWeight
                )
            {
                return Err(crate::errors::rc_err(
                    198,
                    "summarize, detail is only implemented with fweights and aweights",
                ));
            }
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.clone();
            let partitions: Vec<Vec<usize>> = grouping
                .as_ref()
                .map(|grouping| grouping.groups.clone())
                .unwrap_or_else(|| vec![(0..dataset.row_count()).collect()]);
            let key_columns = grouping
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            (items, mask, partitions, key_columns, weight_spec)
        };

        let suppress_output = quiet || meanonly;
        let show_weight_col = matches!(
            weight_spec,
            Some((
                WeightKind::AWeight | WeightKind::PWeight | WeightKind::IWeight,
                _
            ))
        );
        let fmt_sum_w = |sw: f64| -> String {
            if sw.is_finite() && sw.fract() == 0.0 && sw.abs() < 1e15 {
                format!("{sw:.0}")
            } else {
                coef_table::fmt_g(sw, 9)
            }
        };
        let mut last_r: Option<HashMap<String, Cell>> = None;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        if default_weight_assumed && !suppress_output {
            println!("(analytic weights assumed)");
        }

        for rows_in_group in &partitions {
            if !suppress_output {
                print_group_header(dataset, &key_columns, rows_in_group);
                if !detail {
                    if show_weight_col {
                        println!(
                            "    Variable |        Obs        Weight        Mean   Std. dev.       Min        Max"
                        );
                    } else {
                        println!(
                            "    Variable        Obs        Mean    Std. dev.       Min        Max"
                        );
                    }
                }
            }
            for (item_name, index, factor_level) in &items {
                let index = *index;
                let mut values = Vec::new();
                let mut wts: Vec<f64> = Vec::new();
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    let Cell::Number(raw_val) = dataset.rows[row_index][index] else {
                        continue;
                    };
                    let value = match factor_level {
                        Some(lv) => {
                            if (raw_val - lv).abs() == 0.0 {
                                1.0
                            } else {
                                0.0
                            }
                        }
                        None => raw_val,
                    };
                    if let Some((_, wcol)) = weight_spec {
                        // zero/missing weights drop the observation, as in Stata
                        match dataset.rows[row_index][wcol].as_number() {
                            Some(w) if w > 0.0 => wts.push(w),
                            _ => continue,
                        }
                    }
                    values.push(value);
                }
                let stats = summary_stats(
                    &values,
                    weight_spec.map(|(_, _)| wts.as_slice()),
                    weight_spec.map(|(k, _)| k),
                );
                let count_f = stats.n;
                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(count_f));
                r_map.insert("sum_w".to_string(), Cell::Number(stats.sum_w));

                if values.is_empty() {
                    if !suppress_output {
                        println!("{:>12}  {:>10}", item_name, 0);
                    }
                    last_r = Some(r_map);
                    continue;
                }

                let (mean, min, max) = (stats.mean, stats.min, stats.max);
                let fmt_val = |x: f64| -> String {
                    if use_format {
                        let vfmt = dataset.variables[index].format.trim();
                        if !vfmt.is_empty() {
                            let s = format_cell_with_stata_fmt(&Cell::Number(x), vfmt);
                            if !s.is_empty() {
                                return s;
                            }
                        }
                    }
                    coef_table::fmt_g(x, 9)
                };
                r_map.insert("sum".to_string(), Cell::Number(stats.sum));
                r_map.insert("mean".to_string(), Cell::Number(mean));
                r_map.insert("min".to_string(), Cell::Number(min));
                r_map.insert("max".to_string(), Cell::Number(max));

                if let (Some(variance), false) = (stats.var, meanonly) {
                    let sd = if min == max { 0.0 } else { variance.sqrt() };
                    r_map.insert("Var".to_string(), Cell::Number(variance));
                    r_map.insert("sd".to_string(), Cell::Number(sd));
                    if !suppress_output && !detail {
                        let obs_s = coef_table::fmt_int_commas(count_f.round() as usize);
                        let disp_name = data::abbrev_name(item_name, 12);
                        if show_weight_col {
                            println!(
                                "{:>12}   {:>10} {:>12} {:>11} {:>11} {:>10} {:>10}",
                                disp_name,
                                obs_s,
                                fmt_sum_w(stats.sum_w),
                                fmt_val(mean),
                                fmt_val(sd),
                                fmt_val(min),
                                fmt_val(max)
                            );
                        } else {
                            println!(
                                "{:>12}   {:>10} {:>11} {:>11} {:>10} {:>10}",
                                disp_name,
                                obs_s,
                                fmt_val(mean),
                                fmt_val(sd),
                                fmt_val(min),
                                fmt_val(max)
                            );
                        }
                    }
                } else if !suppress_output {
                    println!(
                        "{:>12} | {:>10.0} {:>11.4}           . {:>10.4} {:>10.4}",
                        item_name, count_f, mean, min, max
                    );
                }

                if detail && !meanonly {
                    let (sorted, sorted_aw): (Vec<f64>, Option<Vec<(f64, f64)>>) =
                        match weight_spec.map(|(k, _)| k) {
                            Some(WeightKind::AWeight) => {
                                let mut pairs: Vec<(f64, f64)> =
                                    values.iter().copied().zip(wts.iter().copied()).collect();
                                pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
                                let vals: Vec<f64> = pairs.iter().map(|&(v, _)| v).collect();
                                (vals, Some(pairs))
                            }
                            Some(WeightKind::FWeight) => {
                                let total: f64 = wts.iter().sum();
                                if total > 5.0e7 {
                                    return Err(crate::errors::rc_err(
                                        198,
                                        "summarize, detail: frequency weights sum to too many observations",
                                    ));
                                }
                                let mut v = Vec::with_capacity(total as usize);
                                for (x, w) in values.iter().zip(&wts) {
                                    for _ in 0..(w.round() as usize) {
                                        v.push(*x);
                                    }
                                }
                                v.sort_by(|a, b| a.total_cmp(b));
                                (v, None)
                            }
                            _ => {
                                let mut v = values.clone();
                                v.sort_by(|a, b| a.total_cmp(b));
                                (v, None)
                            }
                        };
                    let p = |pct: f64| -> f64 {
                        if let Some(ref pairs) = sorted_aw {
                            stata_weighted_percentile(pairs, stats.sum_w, pct)
                        } else {
                            stata_percentile(&sorted, pct)
                        }
                    };
                    for &(pct, key) in &[
                        (1.0, "p1"),
                        (5.0, "p5"),
                        (10.0, "p10"),
                        (25.0, "p25"),
                        (50.0, "p50"),
                        (75.0, "p75"),
                        (90.0, "p90"),
                        (95.0, "p95"),
                        (99.0, "p99"),
                    ] {
                        r_map.insert(key.to_string(), Cell::Number(p(pct)));
                    }
                    if let (Some(skew), Some(kurt)) = (stats.skew, stats.kurt) {
                        r_map.insert("skewness".to_string(), Cell::Number(skew));
                        r_map.insert("kurtosis".to_string(), Cell::Number(kurt));
                    }
                    if !suppress_output {
                        let n_s = sorted.len();
                        let smallest = |k: usize| {
                            sorted
                                .get(k)
                                .copied()
                                .map(|v| coef_table::fmt_g(v, 9))
                                .unwrap_or_default()
                        };
                        let largest = |k: usize| {
                            if k < n_s {
                                coef_table::fmt_g(sorted[n_s - 1 - k], 9)
                            } else {
                                String::new()
                            }
                        };
                        let sd = stats
                            .var
                            .map(|v| if min == max { 0.0 } else { v.sqrt() })
                            .unwrap_or(f64::NAN);
                        let detail_hdr = {
                            let lbl = dataset.variables[index].label.trim();
                            if factor_level.is_none() && !lbl.is_empty() {
                                lbl
                            } else {
                                item_name.as_str()
                            }
                        };
                        println!("{:>28}", detail_hdr);
                        println!("{}", "-".repeat(61));
                        println!("      Percentiles      Smallest");
                        println!(" 1%  {:>10}    {:>10}", coef_table::fmt_g(p(1.0), 9), smallest(0));
                        println!(" 5%  {:>10}    {:>10}", coef_table::fmt_g(p(5.0), 9), smallest(1));
                        println!(
                            "10%  {:>10}    {:>10}       Obs          {:>10}",
                            coef_table::fmt_g(p(10.0), 9),
                            smallest(2),
                            coef_table::fmt_int_commas(count_f.round() as usize)
                        );
                        println!(
                            "25%  {:>10}    {:>10}       Sum of wgt.  {:>10}",
                            coef_table::fmt_g(p(25.0), 9),
                            smallest(3),
                            fmt_sum_w(stats.sum_w)
                        );
                        println!();
                        println!(
                            "50%  {:>10}                      Mean         {:>10}",
                            coef_table::fmt_g(p(50.0), 9),
                            coef_table::fmt_g(mean, 9)
                        );
                        println!(
                            "                        Largest       Std. dev.    {:>10}",
                            coef_table::fmt_g(sd, 9)
                        );
                        println!("75%  {:>10}    {:>10}", coef_table::fmt_g(p(75.0), 9), largest(3));
                        println!(
                            "90%  {:>10}    {:>10}       Variance     {:>10}",
                            coef_table::fmt_g(p(90.0), 9),
                            largest(2),
                            coef_table::fmt_g(stats.var.unwrap_or(f64::NAN), 9)
                        );
                        println!(
                            "95%  {:>10}    {:>10}       Skewness     {:>10}",
                            coef_table::fmt_g(p(95.0), 9),
                            largest(1),
                            coef_table::fmt_g(stats.skew.unwrap_or(f64::NAN), 9)
                        );
                        println!(
                            "99%  {:>10}    {:>10}       Kurtosis     {:>10}",
                            coef_table::fmt_g(p(99.0), 9),
                            largest(0),
                            coef_table::fmt_g(stats.kurt.unwrap_or(f64::NAN), 9)
                        );
                    }
                }

                last_r = Some(r_map);
            }
        }

        if let Some(r_map) = last_r {
            self.r_results = r_map;
        }
        Ok(())
    }

    pub(super) fn exec_tab1(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_no_w, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let vars = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            cols.into_iter().map(|c| ds.variables[c].name.clone()).collect::<Vec<_>>()
        };
        let w_sfx = match weight_clause {
            Some((WeightKind::FWeight, w)) => format!(" [fw={w}]"),
            Some((WeightKind::AWeight, w)) => format!(" [aw={w}]"),
            Some((WeightKind::PWeight, w)) => format!(" [pw={w}]"),
            Some((WeightKind::IWeight, w)) => format!(" [iw={w}]"),
            None => String::new(),
        };
        let q_sfx = {
            let mut s = String::new();
            if let Some(ref e) = qualifiers.condition { s.push_str(&format!(" if {e}")); }
            if let Some(ref e) = qualifiers.in_range { s.push_str(&format!(" in {e}")); }
            s
        };
        let o_sfx = if options.trim().is_empty() { String::new() } else { format!(", {}", options.trim()) };
        for v in vars {
            if !quiet {
                println!("\n-> tabulation of {v}");
            }
            self.exec_tabulate(&format!("{v}{w_sfx}{q_sfx}{o_sfx}"), quiet)?;
        }
        Ok(())
    }

    pub(super) fn exec_tab2(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_no_w, weight_clause) = split_weight_clause(main)?;
        let (var_str, qualifiers) = split_qualifiers(&main_no_w)?;
        let vars = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_str)?;
            cols.into_iter()
                .map(|c| ds.variables[c].name.clone())
                .collect::<Vec<_>>()
        };
        if vars.len() < 2 {
            return Err(crate::errors::rc_err(102, "too few variables specified"));
        }
        let w_sfx = match weight_clause {
            Some((WeightKind::FWeight, w)) => format!(" [fw={w}]"),
            Some((WeightKind::AWeight, w)) => format!(" [aw={w}]"),
            Some((WeightKind::PWeight, w)) => format!(" [pw={w}]"),
            Some((WeightKind::IWeight, w)) => format!(" [iw={w}]"),
            None => String::new(),
        };
        let q_sfx = {
            let mut s = String::new();
            if let Some(ref e) = qualifiers.condition {
                s.push_str(&format!(" if {e}"));
            }
            if let Some(ref e) = qualifiers.in_range {
                s.push_str(&format!(" in {e}"));
            }
            s
        };
        let o_sfx = if options.trim().is_empty() {
            String::new()
        } else {
            format!(", {}", options.trim())
        };
        for i in 0..vars.len() {
            for j in (i + 1)..vars.len() {
                if !quiet {
                    println!("\n-> tabulation of {} by {}", vars[i], vars[j]);
                }
                self.exec_tabulate(&format!("{} {}{w_sfx}{q_sfx}{o_sfx}", vars[i], vars[j]), quiet)?;
            }
        }
        Ok(())
    }

    pub(super) fn exec_tabi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut opts = TwowayOpts::default();
        let mut replace = false;
        let mut any_test_opt = false;
        for option_owned in split_option_tokens(options) {
            let option = option_owned.as_str();
            let low = option.to_ascii_lowercase();
            if low == "chi2" || low == "chi" {
                opts.chi2 = true;
                any_test_opt = true;
            } else if matches!(low.as_str(), "lrchi2" | "lrchi" | "lr") {
                opts.lrchi2 = true;
                any_test_opt = true;
            } else if low == "v" {
                opts.v = true;
                any_test_opt = true;
            } else if matches!(low.as_str(), "gamma" | "gam" | "ga") {
                opts.gamma = true;
                any_test_opt = true;
            } else if matches!(low.as_str(), "taub" | "tau") {
                opts.taub = true;
                any_test_opt = true;
            } else if matches!(low.as_str(), "exact" | "ex" | "exa" | "exac") {
                opts.exact = true;
                any_test_opt = true;
            } else if low == "all" {
                opts.chi2 = true;
                opts.lrchi2 = true;
                opts.v = true;
                opts.gamma = true;
                opts.taub = true;
                any_test_opt = true;
            } else if low == "row" {
                opts.show_row = true;
            } else if low == "col" || low == "column" {
                opts.show_col = true;
            } else if low == "cell" {
                opts.show_cell = true;
            } else if low == "nofreq" || low == "nof" {
                opts.nofreq = true;
            } else if low == "nokey" {
                opts.nokey = true;
            } else if low == "replace" || low == "rep" {
                replace = true;
            } else {
                return Err(format!("tabi option is not implemented: {option}"));
            }
        }

        let mut table: Vec<Vec<usize>> = Vec::new();
        for row_str in main.split('\\') {
            let trimmed = row_str.trim();
            if trimmed.is_empty() {
                continue;
            }
            let mut row = Vec::new();
            for tok in trimmed.split_whitespace() {
                let val: usize = tok
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid count in tabi: {tok}")))?;
                row.push(val);
            }
            if !row.is_empty() {
                table.push(row);
            }
        }
        if table.is_empty() || table[0].is_empty() {
            return Err(crate::errors::rc_err(198, "invalid tabi table"));
        }
        let nr = table.len();
        let nc = table[0].len();
        if table.iter().any(|r| r.len() != nc) {
            return Err(crate::errors::rc_err(
                198,
                "all rows in tabi must have the same number of columns",
            ));
        }
        // In Stata, `tabi` on a 2x2 table shows Fisher's exact test by default
        // when no explicit test option is given.
        if nr == 2 && nc == 2 && !any_test_opt {
            opts.exact = true;
        }

        let row_labels: Vec<String> = (1..=nr).map(|i| i.to_string()).collect();
        let col_labels: Vec<String> = (1..=nc).map(|j| j.to_string()).collect();
        let r_map = render_twoway_table("row", "col", &row_labels, &col_labels, &table, &opts, quiet);
        self.r_results = r_map;

        if replace {
            let max_count = table
                .iter()
                .flat_map(|r| r.iter())
                .copied()
                .max()
                .unwrap_or(0);
            let pop_type = if max_count <= i32::MAX as usize {
                VariableType::Long
            } else {
                VariableType::Double
            };
            let variables = vec![
                VariableMeta {
                    name: "row".to_string(),
                    storage_type: VariableType::Int,
                    format: crate::dataset::default_format(VariableType::Int).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                },
                VariableMeta {
                    name: "col".to_string(),
                    storage_type: VariableType::Int,
                    format: crate::dataset::default_format(VariableType::Int).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                },
                VariableMeta {
                    name: "pop".to_string(),
                    storage_type: pop_type,
                    format: crate::dataset::default_format(pop_type).to_string(),
                    label: String::new(),
                    value_label: String::new(),
                },
            ];
            let mut rows = Vec::with_capacity(nr * nc);
            for (ri, trow) in table.iter().enumerate() {
                for (ci, &cnt) in trow.iter().enumerate() {
                    rows.push(vec![
                        Cell::Number((ri + 1) as f64),
                        Cell::Number((ci + 1) as f64),
                        Cell::Number(cnt as f64),
                    ]);
                }
            }
            let n_obs = rows.len();
            self.dataset = Some(Dataset {
                release: Release::V118,
                byte_order: ByteOrder::LittleEndian,
                dataset_label: String::new(),
                timestamp: None,
                variables,
                rows,
                value_labels: Vec::new(),
                characteristics: Vec::new(),
                sort_order: (0..n_obs as u32).collect(),
                sort_preserve_tags: Vec::new(),
            });
            self.active_groups = None;
        }
        Ok(())
    }

    pub(super) fn exec_tabulate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main, weight_opt) = split_weight_clause(main)?;
        let fweight_var = match weight_opt {
            None => None,
            Some((WeightKind::FWeight, wvar)) => Some(wvar),
            Some((WeightKind::AWeight, _)) => {
                return Err(crate::errors::rc_err(101, "aweights not allowed"));
            }
            Some((WeightKind::PWeight, _)) => {
                return Err(crate::errors::rc_err(101, "pweights not allowed"));
            }
            Some((WeightKind::IWeight, _)) => {
                return Err(crate::errors::rc_err(101, "iweights not allowed"));
            }
        };
        let (main, qualifiers) = split_qualifiers(&main)?;
        let names = split_names(&main);
        let Some(name) = names.first() else {
            return Err("tabulate requires a variable name".to_string());
        };
        let is_twoway = names.len() == 2;
        let mut include_missing = false;
        let mut tw_opts = TwowayOpts::default();
        let mut sort_freq = false;
        let mut nofreq = false;
        let mut nolabel = false;
        let mut plot_opt = false;
        let mut subpop_var: Option<String> = None;
        let mut matcell_name: Option<String> = None;
        let mut matrow_name: Option<String> = None;
        let mut matcol_name: Option<String> = None;
        let mut summarize_var: Option<String> = None;
        let mut sum_explicit_stats = false;
        let mut sum_means = false;
        let mut sum_sd = false;
        let mut sum_freq = false;
        let mut sum_obs = false;
        let mut sum_nomeans = false;
        let mut sum_nosd = false;
        let mut sum_nofreq = false;
        let mut sum_noobs = false;
        let mut generate_stub: Option<String> = None;
        let mut collect_name: Option<String> = None;
        let mut collect_append = false;
        for option_owned in split_option_tokens(options) {
            let option = option_owned.as_str();
            let opt_low = option.to_ascii_lowercase();
            if matches!(
                opt_low.as_str(),
                "m" | "mi" | "mis" | "miss" | "missi" | "missin" | "missing"
            ) {
                include_missing = true;
            } else if opt_low == "nolabel" || opt_low == "nol" {
                nolabel = true;
                tw_opts.nolabel = true;
            } else if opt_low == "nofreq" || opt_low == "nof" {
                nofreq = true;
                tw_opts.nofreq = true;
                sum_nofreq = true;
            } else if opt_low == "sort" {
                sort_freq = true;
            } else if let Some(inner) = parse_paren_option(option, &["subpop"]) {
                subpop_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(option, &["matcell"]) {
                matcell_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(option, &["matrow"]) {
                matrow_name = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(option, &["matcol"]) {
                matcol_name = Some(inner.trim().to_string());
            } else if !is_twoway
                && parse_paren_option(
                    option,
                    &[
                        "generate", "generat", "genera", "gener", "gene", "gen", "ge", "g",
                    ],
                )
                .is_some()
            {
                generate_stub = parse_paren_option(
                    option,
                    &[
                        "generate", "generat", "genera", "gener", "gene", "gen", "ge", "g",
                    ],
                )
                .map(|s| s.trim().to_string());
            } else if is_twoway && opt_low == "row" {
                tw_opts.show_row = true;
            } else if is_twoway && (opt_low == "col" || opt_low == "column") {
                tw_opts.show_col = true;
            } else if is_twoway && opt_low == "cell" {
                tw_opts.show_cell = true;
            } else if is_twoway && opt_low == "nokey" {
                tw_opts.nokey = true;
            } else if is_twoway && (opt_low == "chi2" || opt_low == "chi") {
                tw_opts.chi2 = true;
            } else if is_twoway && matches!(opt_low.as_str(), "lrchi2" | "lrchi" | "lr") {
                tw_opts.lrchi2 = true;
            } else if is_twoway && opt_low == "v" {
                tw_opts.v = true;
            } else if is_twoway && matches!(opt_low.as_str(), "gamma" | "gam" | "ga") {
                tw_opts.gamma = true;
            } else if is_twoway && matches!(opt_low.as_str(), "taub" | "tau") {
                tw_opts.taub = true;
            } else if is_twoway && matches!(opt_low.as_str(), "exact" | "ex" | "exa" | "exac") {
                tw_opts.exact = true;
            } else if is_twoway && opt_low == "all" {
                tw_opts.chi2 = true;
                tw_opts.lrchi2 = true;
                tw_opts.v = true;
                tw_opts.gamma = true;
                tw_opts.taub = true;
            } else if is_twoway && opt_low == "collect" {
                collect_name = Some("Tabulate".to_string());
            } else if is_twoway && parse_paren_option(option, &["collect"]).is_some() {
                let inner = parse_paren_option(option, &["collect"]).unwrap();
                let (cname_part, copts_part) = split_comma(&inner);
                let cname = strip_quotes(cname_part.trim()).trim();
                collect_name = Some(if cname.is_empty() {
                    "Tabulate".to_string()
                } else {
                    cname.to_string()
                });
                for copt in split_option_tokens(copts_part) {
                    if copt.eq_ignore_ascii_case("append") {
                        collect_append = true;
                    }
                }
            } else if opt_low == "plot" || opt_low == "pl" {
                plot_opt = true;
            } else if let Some(inner) = parse_tab_summarize_option(option) {
                summarize_var = Some(inner);
            } else if opt_low == "means" || opt_low == "mean" {
                sum_explicit_stats = true;
                sum_means = true;
            } else if opt_low == "standard" || opt_low == "sd" || opt_low == "st" {
                sum_explicit_stats = true;
                sum_sd = true;
            } else if opt_low == "freq" {
                sum_explicit_stats = true;
                sum_freq = true;
            } else if opt_low == "obs" {
                sum_explicit_stats = true;
                sum_obs = true;
            } else if opt_low == "nomeans" {
                sum_nomeans = true;
            } else if opt_low == "nostandard" || opt_low == "nost" || opt_low == "nostd" {
                sum_nosd = true;
            } else if opt_low == "noobs" {
                sum_noobs = true;
            } else {
                return Err(format!("tabulate option is not implemented: {option}"));
            }
        }
        if is_twoway && summarize_var.is_none() {
            let collect_opt = collect_name.as_deref().map(|n| (n, collect_append));
            return self.exec_tabulate_twoway_opts(
                &names[0],
                &names[1],
                &qualifiers,
                fweight_var.as_deref(),
                include_missing,
                &tw_opts,
                matcell_name.as_deref(),
                matrow_name.as_deref(),
                matcol_name.as_deref(),
                collect_opt,
                quiet,
            );
        }
        let (index, summarize_index, weight_index, subpop_index, mask, partitions, key_columns) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let index = dataset.column_index(name)?;
            let summarize_index = match &summarize_var {
                Some(var_name) => Some(dataset.column_index(var_name)?),
                None => None,
            };
            let weight_index = match &fweight_var {
                Some(wvar) => Some(dataset.column_index(wvar)?),
                None => None,
            };
            let subpop_index = match &subpop_var {
                Some(svar) => Some(dataset.column_index(svar)?),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let grouping = self.active_groups.clone();
            let partitions: Vec<Vec<usize>> = grouping
                .as_ref()
                .map(|grouping| grouping.groups.clone())
                .unwrap_or_else(|| vec![(0..dataset.row_count()).collect()]);
            let key_columns = grouping
                .as_ref()
                .map(|grouping| grouping.key_columns.clone())
                .unwrap_or_default();
            (index, summarize_index, weight_index, subpop_index, mask, partitions, key_columns)
        };

        let mut matcell_out: Option<(String, StataMatrix)> = None;
        let mut matrow_out: Option<(String, StataMatrix)> = None;
        let mut last_r: Option<HashMap<String, Cell>> = None;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;

        if let Some(sum_col) = summarize_index {
            let show_m = if sum_explicit_stats { sum_means } else { !sum_nomeans };
            let show_s = if sum_explicit_stats { sum_sd } else { !sum_nosd };
            let show_f = if sum_explicit_stats { sum_freq } else { !sum_nofreq && !sum_noobs };
            let _ = sum_obs;
            let sum_name = &dataset.variables[sum_col].name;
            if is_twoway {
                let col_idx2 = dataset.column_index(&names[1])?;
                let row_name = &names[0];
                let col_name = &names[1];
                let sum_lbl = &dataset.variables[sum_col].label;
                let sum_title = if sum_lbl.is_empty() { sum_name.as_str() } else { sum_lbl.as_str() };
                for rows_in_group in partitions.iter() {
                    let mut row_keys: Vec<(Cell, String)> = Vec::new();
                    let mut col_keys: Vec<(Cell, String)> = Vec::new();
                    let mut cells_data: HashMap<(String, String), (Vec<f64>, Vec<f64>)> = HashMap::new();
                    let mut row_totals: HashMap<String, (Vec<f64>, Vec<f64>)> = HashMap::new();
                    let mut col_totals: HashMap<String, (Vec<f64>, Vec<f64>)> = HashMap::new();
                    let mut grand: (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
                    let mut total_w = 0usize;
                    let fmt_key = |cell: &Cell, vname: &str| -> String {
                        match cell {
                            Cell::Missing => ".".to_string(),
                            Cell::ExtendedMissing(v) => v.to_string(),
                            Cell::Number(v) => {
                                let raw = format_stata_number(*v);
                                if nolabel { raw } else {
                                    super::coef_table::lookup_value_label(Some(dataset), vname, &raw).unwrap_or(raw)
                                }
                            }
                            Cell::String(v) => v.clone(),
                        }
                    };
                    for &ri in rows_in_group {
                        if !mask[ri] { continue; }
                        let rc = &dataset.rows[ri][index];
                        let cc = &dataset.rows[ri][col_idx2];
                        if !include_missing && (rc.is_missing() || cc.is_missing()) { continue; }
                        let Cell::Number(val) = dataset.rows[ri][sum_col] else { continue; };
                        let w = match weight_index {
                            Some(wc) => fweight_for_row(dataset, wc, ri)?,
                            None => 1,
                        };
                        if w == 0 { continue; }
                        let rk = fmt_key(rc, row_name);
                        let ck = fmt_key(cc, col_name);
                        if !row_keys.iter().any(|(_, k)| k == &rk) { row_keys.push((rc.clone(), rk.clone())); }
                        if !col_keys.iter().any(|(_, k)| k == &ck) { col_keys.push((cc.clone(), ck.clone())); }
                        let e = cells_data.entry((rk.clone(), ck.clone())).or_default();
                        e.0.push(val); e.1.push(w as f64);
                        let re = row_totals.entry(rk).or_default();
                        re.0.push(val); re.1.push(w as f64);
                        let ce = col_totals.entry(ck).or_default();
                        ce.0.push(val); ce.1.push(w as f64);
                        grand.0.push(val); grand.1.push(w as f64);
                        total_w += w;
                    }
                    row_keys.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                    col_keys.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                    let mut r_map = HashMap::new();
                    r_map.insert("N".to_string(), Cell::Number(total_w as f64));
                    r_map.insert("r".to_string(), Cell::Number(row_keys.len() as f64));
                    r_map.insert("c".to_string(), Cell::Number(col_keys.len() as f64));
                    last_r = Some(r_map);
                    if !quiet {
                        print_group_header(dataset, &key_columns, rows_in_group);
                        let mut parts = Vec::new();
                        if show_m { parts.push("Means"); }
                        if show_s { parts.push("Standard Deviations"); }
                        if show_f { parts.push("Frequencies"); }
                        let desc = match parts.len() {
                            0 => String::new(),
                            1 => parts[0].to_string(),
                            2 => format!("{} and {}", parts[0], parts[1]),
                            _ => format!("{}, {} and {}", parts[0], parts[1], parts[2]),
                        };
                        println!("{desc} of {sum_title}");
                        let mut hdr = format!("{:>10} |", row_name);
                        for (_, ck) in &col_keys { hdr.push_str(&format!("  {ck:>10}")); }
                        hdr.push_str("  |     Total");
                        println!("{hdr}");
                        println!("{}", "-".repeat(hdr.len()));
                        let calc_msf = |pair: Option<&(Vec<f64>, Vec<f64>)>| -> (Option<f64>, Option<f64>, usize) {
                            let Some((vs, ws)) = pair else { return (None, None, 0); };
                            if vs.is_empty() { return (None, None, 0); }
                            let sw: f64 = ws.iter().sum();
                            let mean = vs.iter().zip(ws).map(|(v, w)| v * w).sum::<f64>() / sw;
                            let sd = if sw > 1.0 {
                                let ss = vs.iter().zip(ws).map(|(v, w)| w * (v - mean).powi(2)).sum::<f64>();
                                Some((ss / (sw - 1.0)).sqrt())
                            } else {
                                Some(0.0)
                            };
                            (Some(mean), sd, sw.round() as usize)
                        };
                        let print_row = |rlbl: &str, row_pair: &(Vec<f64>, Vec<f64>), is_total: bool| {
                            let row_stats: Vec<(Option<f64>, Option<f64>, usize)> = col_keys
                                .iter()
                                .map(|(_, ck)| {
                                    if is_total { calc_msf(col_totals.get(ck)) } else { calc_msf(cells_data.get(&(rlbl.to_string(), ck.clone()))) }
                                })
                                .collect();
                            let tot_stat = calc_msf(Some(row_pair));
                            if show_m {
                                print!("{rlbl:>10} |");
                                for (m, _, _) in &row_stats {
                                    print!("  {:>10}", m.map(|x| coef_table::fmt_g(x, 9)).unwrap_or_else(|| ".".to_string()));
                                }
                                println!("  | {:>9}", tot_stat.0.map(|x| coef_table::fmt_g(x, 9)).unwrap_or_else(|| ".".to_string()));
                            }
                            if show_s {
                                print!("{:>10} |", if show_m { "" } else { rlbl });
                                for (_, s, _) in &row_stats {
                                    print!("  {:>10}", s.map(|x| coef_table::fmt_g(x, 9)).unwrap_or_else(|| ".".to_string()));
                                }
                                println!("  | {:>9}", tot_stat.1.map(|x| coef_table::fmt_g(x, 9)).unwrap_or_else(|| ".".to_string()));
                            }
                            if show_f {
                                print!("{:>10} |", if show_m || show_s { "" } else { rlbl });
                                for (_, _, f) in &row_stats { print!("  {:>10}", f); }
                                println!("  | {:>9}", tot_stat.2);
                            }
                        };
                        for (_, rk) in &row_keys {
                            if let Some(rp) = row_totals.get(rk) {
                                print_row(rk, rp, false);
                            }
                        }
                        println!("{}", "-".repeat(hdr.len()));
                        print_row("Total", &grand, true);
                    }
                }
            } else {
            for rows_in_group in partitions.iter() {
                let mut grouped: Vec<(Cell, String, Vec<f64>, Vec<f64>)> = Vec::new();
                let mut all_values: Vec<f64> = Vec::new();
                let mut all_weights: Vec<f64> = Vec::new();
                let mut total_w = 0usize;
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    let cat_cell = &dataset.rows[row_index][index];
                    if !include_missing && cat_cell.is_missing() {
                        continue;
                    }
                    let Cell::Number(val) = dataset.rows[row_index][sum_col] else {
                        continue;
                    };
                    let w = match weight_index {
                        Some(wcol) => fweight_for_row(dataset, wcol, row_index)?,
                        None => 1,
                    };
                    if w == 0 {
                        continue;
                    }
                    let key = match cat_cell {
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                        Cell::Number(value) => {
                            let raw = format_stata_number(*value);
                            super::coef_table::lookup_value_label(Some(dataset), name, &raw)
                                .unwrap_or(raw)
                        }
                        Cell::String(value) => value.clone(),
                    };
                    if let Some(entry) = grouped
                        .iter_mut()
                        .find(|(cell, _, _, _)| crate::dataset::compare_cells(cell, cat_cell) == std::cmp::Ordering::Equal)
                    {
                        entry.2.push(val);
                        entry.3.push(w as f64);
                    } else {
                        grouped.push((cat_cell.clone(), key, vec![val], vec![w as f64]));
                    }
                    all_values.push(val);
                    all_weights.push(w as f64);
                    total_w += w;
                }

                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(total_w as f64));
                r_map.insert("r".to_string(), Cell::Number(grouped.len() as f64));
                last_r = Some(r_map);

                if !quiet {
                    print_group_header(dataset, &key_columns, rows_in_group);
                    let sum_lbl = &dataset.variables[sum_col].label;
                    let sum_title = if sum_lbl.is_empty() {
                        sum_name.as_str()
                    } else {
                        sum_lbl.as_str()
                    };
                    println!("             Summary of {sum_title}");
                    let grp_lbl = &dataset.variables[index].label;
                    let grp_hdr = if grp_lbl.is_empty() {
                        name.as_str()
                    } else {
                        grp_lbl.as_str()
                    };
                    println!("{:>12}          Mean    Std. dev.       Freq.", grp_hdr);
                    grouped.sort_by(|left, right| crate::dataset::compare_cells(&left.0, &right.0));
                    for (_, key, vals, ws) in grouped {
                        let w_opt = weight_index.map(|_| ws.as_slice());
                        print_tab_summary_row(&key, &vals, w_opt);
                    }
                    if !all_values.is_empty() {
                        let w_opt = weight_index.map(|_| all_weights.as_slice());
                        print_tab_summary_row("Total", &all_values, w_opt);
                    }
                }
            }
            }
        } else {
            for rows_in_group in partitions.iter() {
                let mut counts: Vec<(Cell, String, usize)> = Vec::new();
                let mut total_obs = 0usize;
                for &row_index in rows_in_group {
                    if !mask[row_index] {
                        continue;
                    }
                    let cell = &dataset.rows[row_index][index];
                    if !include_missing && cell.is_missing() {
                        continue;
                    }
                    let w = match weight_index {
                        Some(wcol) => fweight_for_row(dataset, wcol, row_index)?,
                        None => 1,
                    };
                    if w == 0 {
                        continue;
                    }
                    let in_subpop = match subpop_index {
                        Some(scol) => dataset.rows[row_index][scol].as_number().is_some_and(|v| v != 0.0),
                        None => true,
                    };
                    let key = match cell {
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(value) => value.to_string(),
                        Cell::Number(value) => format_stata_number(*value),
                        Cell::String(value) => value.clone(),
                    };
                    let add_w = if in_subpop { w } else { 0 };
                    if let Some(entry) = counts.iter_mut().find(|(_, k, _)| k == &key) {
                        entry.2 += add_w;
                    } else {
                        counts.push((cell.clone(), key, add_w));
                    }
                    total_obs += add_w;
                }

                if sort_freq {
                    counts.sort_by(|a, b| {
                        b.2.cmp(&a.2)
                            .then_with(|| crate::dataset::compare_cells(&a.0, &b.0))
                    });
                } else {
                    counts.sort_by(|a, b| crate::dataset::compare_cells(&a.0, &b.0));
                }

                let mut r_map = HashMap::new();
                r_map.insert("N".to_string(), Cell::Number(total_obs as f64));
                r_map.insert("r".to_string(), Cell::Number(counts.len() as f64));
                last_r = Some(r_map);

                if let Some(ref mc_name) = matcell_name {
                    let r_n = counts.len();
                    if r_n > 0 {
                        let data: Vec<f64> = counts.iter().map(|(_, _, c)| *c as f64).collect();
                        matcell_out = Some((
                            mc_name.clone(),
                            StataMatrix {
                                rows: r_n,
                                cols: 1,
                                data,
                                row_names: (1..=r_n).map(|i| format!("r{i}")).collect(),
                                col_names: vec!["c1".to_string()],
                                row_eqs: vec![String::new(); r_n],
                                col_eqs: vec![String::new()],
                            },
                        ));
                    }
                }
                if let Some(ref mr_name) = matrow_name {
                    let r_n = counts.len();
                    if r_n > 0 {
                        let data: Vec<f64> = counts
                            .iter()
                            .enumerate()
                            .map(|(i, (cell, _, _))| match cell {
                                Cell::Number(v) => *v,
                                Cell::Missing | Cell::ExtendedMissing(_) => f64::NAN,
                                Cell::String(_) => (i + 1) as f64,
                            })
                            .collect();
                        matrow_out = Some((
                            mr_name.clone(),
                            StataMatrix {
                                rows: r_n,
                                cols: 1,
                                data,
                                row_names: (1..=r_n).map(|i| format!("r{i}")).collect(),
                                col_names: vec!["c1".to_string()],
                                row_eqs: vec![String::new(); r_n],
                                col_eqs: vec![String::new()],
                            },
                        ));
                    }
                }

                if !quiet {
                    print_group_header(dataset, &key_columns, rows_in_group);
                    let raw_lbl = dataset.variables[index].label.trim();
                    let hdr_lines: Vec<String> = if raw_lbl.is_empty() || raw_lbl.len() <= 12 {
                        vec![if raw_lbl.is_empty() { name.to_string() } else { raw_lbl.to_string() }]
                    } else {
                        let mut lines = Vec::new();
                        let mut cur = String::new();
                        for word in raw_lbl.split_whitespace() {
                            if !cur.is_empty() && cur.len() + 1 + word.len() > 12 {
                                lines.push(cur);
                                cur = word.to_string();
                            } else {
                                if !cur.is_empty() { cur.push(' '); }
                                cur.push_str(word);
                            }
                        }
                        if !cur.is_empty() { lines.push(cur); }
                        lines
                    };
                    if plot_opt {
                        for (li, line) in hdr_lines.iter().enumerate() {
                            if li + 1 == hdr_lines.len() {
                                println!("{line:>12}        Freq.");
                            } else {
                                println!("{line:>12}");
                            }
                        }
                        println!("{}", "-".repeat(49));
                        let max_c = counts.iter().map(|(_, _, c)| *c).max().unwrap_or(1).max(1);
                        let max_stars = 32usize;
                        for (_, value, count) in counts {
                            let disp_val = if nolabel {
                                value.clone()
                            } else {
                                super::coef_table::lookup_value_label(Some(dataset), name, &value)
                                    .unwrap_or_else(|| value.clone())
                            };
                            let n_stars = if max_c <= max_stars {
                                count
                            } else {
                                ((count as f64 / max_c as f64) * max_stars as f64).round() as usize
                            };
                            println!("{disp_val:>12}   {count:>10}  {}", "*".repeat(n_stars));
                        }
                        println!("{}", "-".repeat(49));
                        println!("{:>12}   {total_obs:>10}", "Total");
                    } else {
                        for (li, line) in hdr_lines.iter().enumerate() {
                            if li + 1 == hdr_lines.len() {
                                if nofreq {
                                    println!("{line:>12}     Percent        Cum.");
                                } else {
                                    println!("{line:>12}        Freq.     Percent        Cum.");
                                }
                            } else {
                                println!("{line:>12}");
                            }
                        }
                        println!("{}", "-".repeat(if nofreq { 36 } else { 49 }));
                        let mut cum_pct = 0.0;
                        for (_, value, count) in counts {
                            let pct = if total_obs > 0 {
                                (count as f64) * 100.0 / (total_obs as f64)
                            } else {
                                0.0
                            };
                            cum_pct += pct;
                            let disp_val = if nolabel {
                                value.clone()
                            } else {
                                super::coef_table::lookup_value_label(Some(dataset), name, &value)
                                    .unwrap_or_else(|| value.clone())
                            };
                            if nofreq {
                                println!("{disp_val:>12}   {pct:>10.2} {cum_pct:>10.2}");
                            } else {
                                println!(
                                    "{disp_val:>12}   {:>10} {pct:>10.2} {cum_pct:>10.2}",
                                    coef_table::fmt_int_commas(count)
                                );
                            }
                        }
                        println!("{}", "-".repeat(if nofreq { 36 } else { 49 }));
                        if nofreq {
                            println!(
                                "{:>12}   {:>10.2}",
                                "Total",
                                if total_obs > 0 { 100.0 } else { 0.0 }
                            );
                        } else {
                            println!(
                                "{:>12}   {:>10} {:>10.2}",
                                "Total",
                                coef_table::fmt_int_commas(total_obs),
                                if total_obs > 0 { 100.0 } else { 0.0 }
                            );
                        }
                    }
                }
            }
        }
        if let Some((mname, mat)) = matcell_out {
            self.matrices.insert(mname, mat);
        }
        if let Some((mname, mat)) = matrow_out {
            self.matrices.insert(mname, mat);
        }

        if let Some(stub) = generate_stub {
            let levels: Vec<Cell> = {
                let ds = self.dataset.as_ref().unwrap();
                let mut uniq: Vec<Cell> = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if !mask[r] {
                        continue;
                    }
                    let c = &row[index];
                    if !include_missing && c.is_missing() {
                        continue;
                    }
                    if !uniq
                        .iter()
                        .any(|u| crate::dataset::compare_cells(u, c) == std::cmp::Ordering::Equal)
                    {
                        uniq.push(c.clone());
                    }
                }
                uniq.sort_by(crate::dataset::compare_cells);
                uniq
            };
            let (n_rows, orig_name, orig_vlabel_name) = {
                let ds = self.dataset.as_ref().unwrap();
                (
                    ds.row_count(),
                    ds.variables[index].name.clone(),
                    ds.variables[index].value_label.clone(),
                )
            };
            for (k, lvl) in levels.iter().enumerate() {
                let new_name = format!("{stub}{}", k + 1);
                let lvl_display = {
                    let ds = self.dataset.as_ref().unwrap();
                    match lvl {
                        Cell::Number(v) => {
                            let mut found = None;
                            if !orig_vlabel_name.is_empty() && v.fract() == 0.0 {
                                let code = *v as i32;
                                if let Some(set) =
                                    ds.value_labels.iter().find(|s| s.name() == orig_vlabel_name)
                                {
                                    if let Some(entry) =
                                        set.entries().iter().find(|e| e.value() == code)
                                    {
                                        found = Some(entry.label().to_string());
                                    }
                                }
                            }
                            found.unwrap_or_else(|| format_stata_number(*v))
                        }
                        Cell::String(s) => s.clone(),
                        Cell::Missing => ".".to_string(),
                        Cell::ExtendedMissing(m) => m.to_string(),
                    }
                };
                let vals: Vec<Cell> = {
                    let ds = self.dataset.as_ref().unwrap();
                    (0..n_rows)
                        .map(|r| {
                            if !mask[r] {
                                Cell::Missing
                            } else {
                                let c = &ds.rows[r][index];
                                if !include_missing && c.is_missing() {
                                    Cell::Missing
                                } else if crate::dataset::compare_cells(c, lvl)
                                    == std::cmp::Ordering::Equal
                                {
                                    Cell::Number(1.0)
                                } else {
                                    Cell::Number(0.0)
                                }
                            }
                        })
                        .collect()
                };
                let ds = self.dataset.as_mut().unwrap();
                ds.add_variable(new_name, VariableType::Byte, vals)?;
                if let Some(meta) = ds.variables.last_mut() {
                    meta.label = format!("{orig_name}=={lvl_display}");
                }
            }
        }

        if let Some(r_map) = last_r {
            self.r_results = r_map;
        }
        Ok(())
    }

    /// `[MV] cluster kmeans` and `cluster drop` — Lloyd's k-means clustering.
    pub(super) fn exec_cluster(&mut self, rest: &str, _quiet: bool) -> Result<(), String> {
        let (sub, after) = split_word(rest.trim());
        match sub.to_ascii_lowercase().as_str() {
            "drop" => Ok(()),
            "kmeans" | "kmean" => {
                let (main, options) = split_comma(after.trim());
                let (varlist_str, qualifiers) = split_qualifiers(main)?;
                let mut k_opt: Option<usize> = None;
                let mut gen_name: Option<String> = None;
                let mut cl_name: Option<String> = None;
                let mut seed_opt: Option<u64> = None;
                let mut max_iter: usize = 10_000;
                let mut use_l1 = false;
                for opt in split_option_tokens(options) {
                    if let Some(inner) = parse_paren_option(&opt, &["k"]) {
                        let kv: usize = inner
                            .trim()
                            .parse()
                            .map_err(|_| crate::errors::rc_err(198, format!("invalid k({inner})")))?;
                        if kv == 0 {
                            return Err(crate::errors::rc_err(198, "k() must be positive"));
                        }
                        k_opt = Some(kv);
                    } else if let Some(inner) = parse_paren_option(
                        &opt,
                        &["generate", "generat", "genera", "gener", "gene", "gen", "ge", "g"],
                    ) {
                        gen_name = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["name"]) {
                        cl_name = Some(inner.trim().to_string());
                    } else if let Some(inner) = parse_paren_option(&opt, &["start"]) {
                        let low = inner.trim().to_ascii_lowercase();
                        if let Some(s) = low
                            .strip_prefix("krandom(")
                            .and_then(|r| r.strip_suffix(')'))
                        {
                            seed_opt = s.trim().parse::<u64>().ok();
                        }
                    } else if let Some(inner) = parse_paren_option(&opt, &["iterate", "iter"]) {
                        max_iter = inner.trim().parse::<usize>().unwrap_or(10_000);
                    } else if let Some(inner) = parse_paren_option(&opt, &["measure", "meas"]) {
                        let m = inner.trim().to_ascii_lowercase();
                        if m == "l1" || m == "abs" || m == "absolute" {
                            use_l1 = true;
                        }
                    } else if opt.eq_ignore_ascii_case("keepcenters") {
                        // accepted
                    } else {
                        return Err(format!("cluster kmeans option is not implemented: {opt}"));
                    }
                }
                let k = k_opt.ok_or_else(|| crate::errors::rc_err(198, "option k() required"))?;
                let target_var = gen_name
                    .or(cl_name)
                    .unwrap_or_else(|| "_clus_1".to_string());
                let (n_rows, obs_indices, x_rows, p) = {
                    let ds = self
                        .dataset
                        .as_ref()
                        .ok_or_else(|| crate::errors::rc_err(2000, "no data in memory"))?;
                    let cols = expand_varlist_columns(ds, varlist_str.trim())?;
                    if cols.is_empty() {
                        return Err(crate::errors::rc_err(100, "cluster kmeans requires varlist"));
                    }
                    let mask = self.selected_mask(ds, &qualifiers)?;
                    let mut obs = Vec::new();
                    let mut data = Vec::new();
                    for (r, &selected) in mask.iter().enumerate().take(ds.row_count()) {
                        if !selected {
                            continue;
                        }
                        let mut row_v = Vec::with_capacity(cols.len());
                        let mut ok = true;
                        for &c in &cols {
                            if let Some(v) = ds.rows[r][c].as_number() {
                                row_v.push(v);
                            } else {
                                ok = false;
                                break;
                            }
                        }
                        if ok {
                            obs.push(r);
                            data.push(row_v);
                        }
                    }
                    (ds.row_count(), obs, data, cols.len())
                };
                let n = obs_indices.len();
                if n < k {
                    return Err(crate::errors::rc_err(
                        2001,
                        format!("insufficient observations ({n}) for k({k})"),
                    ));
                }
                if let Some(seed) = seed_opt {
                    self.rng_state.borrow_mut().reseed(seed);
                }
                // Pick k distinct initial observations using the active MT64 RNG.
                let mut pool: Vec<usize> = (0..n).collect();
                let mut centroids: Vec<Vec<f64>> = Vec::with_capacity(k);
                for c in 0..k {
                    let rem = n - c;
                    let pick = c + (self.rng_state.borrow_mut().next_u64() as usize) % rem;
                    pool.swap(c, pick);
                    centroids.push(x_rows[pool[c]].clone());
                }
                let mut assign = vec![0usize; n];
                for _iter in 0..max_iter {
                    let mut changed = false;
                    for i in 0..n {
                        let mut best_c = 0usize;
                        let mut best_d = f64::INFINITY;
                        for (c, cent) in centroids.iter().enumerate() {
                            let d: f64 = if use_l1 {
                                x_rows[i].iter().zip(cent).map(|(a, b)| (a - b).abs()).sum()
                            } else {
                                x_rows[i].iter().zip(cent).map(|(a, b)| (a - b).powi(2)).sum()
                            };
                            if d < best_d {
                                best_d = d;
                                best_c = c;
                            }
                        }
                        if assign[i] != best_c {
                            assign[i] = best_c;
                            changed = true;
                        }
                    }
                    if !changed {
                        break;
                    }
                    let mut sums = vec![vec![0.0; p]; k];
                    let mut counts = vec![0usize; k];
                    for i in 0..n {
                        let c = assign[i];
                        counts[c] += 1;
                        for j in 0..p {
                            sums[c][j] += x_rows[i][j];
                        }
                    }
                    for c in 0..k {
                        if counts[c] > 0 {
                            for j in 0..p {
                                centroids[c][j] = sums[c][j] / counts[c] as f64;
                            }
                        }
                    }
                }
                let mut vals = vec![Cell::Missing; n_rows];
                for (idx, &row_i) in obs_indices.iter().enumerate() {
                    vals[row_i] = Cell::Number((assign[idx] + 1) as f64);
                }
                self.dataset
                    .as_mut()
                    .unwrap()
                    .add_variable(target_var, VariableType::Long, vals)?;
                Ok(())
            }
            other => Err(subcommand_err("cluster", other)),
        }
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn exec_tabulate_twoway(
        &mut self,
        row_var: &str,
        col_var: &str,
        qualifiers: &Qualifiers,
        fweight_var: Option<&str>,
        include_missing: bool,
        compute_chi2: bool,
        show_row: bool,
        show_col: bool,
        show_cell: bool,
        nofreq: bool,
        nolabel: bool,
        matcell_name: Option<&str>,
        matrow_name: Option<&str>,
        matcol_name: Option<&str>,
        quiet: bool,
    ) -> Result<(), String> {
        let opts = TwowayOpts {
            chi2: compute_chi2,
            show_row,
            show_col,
            show_cell,
            nofreq,
            nolabel,
            ..TwowayOpts::default()
        };
        self.exec_tabulate_twoway_opts(
            row_var,
            col_var,
            qualifiers,
            fweight_var,
            include_missing,
            &opts,
            matcell_name,
            matrow_name,
            matcol_name,
            None,
            quiet,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn exec_tabulate_twoway_opts(
        &mut self,
        row_var: &str,
        col_var: &str,
        qualifiers: &Qualifiers,
        fweight_var: Option<&str>,
        include_missing: bool,
        opts: &TwowayOpts,
        matcell_name: Option<&str>,
        matrow_name: Option<&str>,
        matcol_name: Option<&str>,
        collect_opt: Option<(&str, bool)>,
        quiet: bool,
    ) -> Result<(), String> {
        let (r_col, c_col, w_col, mask, partitions, key_columns) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let r_col = dataset.column_index(row_var)?;
            let c_col = dataset.column_index(col_var)?;
            let w_col = match fweight_var {
                Some(wvar) => Some(dataset.column_index(wvar)?),
                None => None,
            };
            let mask = self.selected_mask(dataset, qualifiers)?;
            let grouping = self.active_groups.clone();
            let partitions: Vec<Vec<usize>> = grouping
                .as_ref()
                .map(|g| g.groups.clone())
                .unwrap_or_else(|| vec![(0..dataset.row_count()).collect()]);
            let key_columns = grouping
                .as_ref()
                .map(|g| g.key_columns.clone())
                .unwrap_or_default();
            (r_col, c_col, w_col, mask, partitions, key_columns)
        };

        let mut last_r: Option<HashMap<String, Cell>> = None;
        let mut last_mats: Option<(Vec<Cell>, Vec<Cell>, Vec<Vec<usize>>)> = None;

        {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            for (group_idx, rows_in_group) in partitions.iter().enumerate() {
                let mut row_vals: Vec<Cell> = Vec::new();
                let mut col_vals: Vec<Cell> = Vec::new();
                let mut counts: HashMap<(String, String), usize> = HashMap::new();
                for &r in rows_in_group {
                    if !mask[r] {
                        continue;
                    }
                    let rc = &dataset.rows[r][r_col];
                    let cc = &dataset.rows[r][c_col];
                    if !include_missing && (rc.is_missing() || cc.is_missing()) {
                        continue;
                    }
                    let w = match w_col {
                        Some(wc) => fweight_for_row(dataset, wc, r)?,
                        None => 1,
                    };
                    if w == 0 {
                        continue;
                    }
                    if !row_vals
                        .iter()
                        .any(|x| crate::dataset::compare_cells(x, rc) == std::cmp::Ordering::Equal)
                    {
                        row_vals.push(rc.clone());
                    }
                    if !col_vals
                        .iter()
                        .any(|x| crate::dataset::compare_cells(x, cc) == std::cmp::Ordering::Equal)
                    {
                        col_vals.push(cc.clone());
                    }
                    let rk = format_cell_for_display(rc);
                    let ck = format_cell_for_display(cc);
                    *counts.entry((rk, ck)).or_insert(0) += w;
                }
                row_vals.sort_by(crate::dataset::compare_cells);
                col_vals.sort_by(crate::dataset::compare_cells);
                let rkeys: Vec<String> = row_vals.iter().map(format_cell_for_display).collect();
                let ckeys: Vec<String> = col_vals.iter().map(format_cell_for_display).collect();
                let rlabels: Vec<String> = rkeys
                    .iter()
                    .map(|k| {
                        if opts.nolabel {
                            k.clone()
                        } else {
                            super::coef_table::lookup_value_label(Some(dataset), row_var, k)
                                .unwrap_or_else(|| k.clone())
                        }
                    })
                    .collect();
                let clabels: Vec<String> = ckeys
                    .iter()
                    .map(|k| {
                        if opts.nolabel {
                            k.clone()
                        } else {
                            super::coef_table::lookup_value_label(Some(dataset), col_var, k)
                                .unwrap_or_else(|| k.clone())
                        }
                    })
                    .collect();
                let mut tbl = vec![vec![0usize; ckeys.len()]; rkeys.len()];
                for (ri, rk) in rkeys.iter().enumerate() {
                    for (ci, ck) in ckeys.iter().enumerate() {
                        tbl[ri][ci] = counts.get(&(rk.clone(), ck.clone())).copied().unwrap_or(0);
                    }
                }
                if !quiet {
                    print_group_header(dataset, &key_columns, rows_in_group);
                }
                let mut r_map = render_twoway_table(
                    row_var, col_var, &rlabels, &clabels, &tbl, opts, quiet,
                );
                if let Some((cname, cappend)) = collect_opt {
                    let eff_append = cappend || group_idx > 0;
                    super::table_collect::populate_tabulate_twoway_collection(
                        dataset,
                        row_var,
                        col_var,
                        r_col,
                        c_col,
                        &rkeys,
                        &ckeys,
                        &rlabels,
                        &clabels,
                        &tbl,
                        &r_map,
                        cname,
                        eff_append,
                    );
                    r_map.insert("collection".to_string(), Cell::String(cname.to_string()));
                }
                last_r = Some(r_map);
                last_mats = Some((row_vals, col_vals, tbl));
            }
        }

        if let Some((row_cells, col_cells, table)) = last_mats {
            let nr = row_cells.len();
            let nc = col_cells.len();
            if let Some(mc) = matcell_name {
                let mut data = Vec::with_capacity(nr * nc);
                for row in &table {
                    for &v in row {
                        data.push(v as f64);
                    }
                }
                self.matrices
                    .insert(mc.to_string(), StataMatrix::new(nr, nc, data));
            }
            if let Some(mr) = matrow_name {
                let data: Vec<f64> = row_cells
                    .iter()
                    .map(|c| c.as_number().unwrap_or(f64::NAN))
                    .collect();
                self.matrices
                    .insert(mr.to_string(), StataMatrix::new(nr, 1, data));
            }
            if let Some(mcol) = matcol_name {
                let data: Vec<f64> = col_cells
                    .iter()
                    .map(|c| c.as_number().unwrap_or(f64::NAN))
                    .collect();
                self.matrices
                    .insert(mcol.to_string(), StataMatrix::new(1, nc, data));
            }
        }

        if let Some(r_map) = last_r {
            self.r_results = r_map;
        }
        Ok(())
    }

    pub(super) fn exec_pwcorr(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut show_obs = false;
        let mut show_sig = false;
        let mut print_alpha: Option<f64> = None;
        let mut star_alpha: Option<f64> = None;
        let mut bonferroni = false;
        let mut sidak = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "obs" {
                show_obs = true;
            } else if low == "sig" {
                show_sig = true;
            } else if matches!(low.as_str(), "bon" | "bonf" | "bonfe" | "bonfer" | "bonferr" | "bonferro" | "bonferron" | "bonferroni") {
                bonferroni = true;
            } else if matches!(low.as_str(), "sid" | "sida" | "sidak") {
                sidak = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["print", "prin", "pri", "pr"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid print({inner})")))?;
                print_alpha = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["star", "sta", "st"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid star({inner})")))?;
                star_alpha = Some(v);
            } else if low == "listwise" || low == "casewise" {
                // accepted
            } else {
                return Err(format!("pwcorr option is not implemented: {opt}"));
            }
        }
        let (main, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&main);
        let (var_names, corr, pvals, counts, n_pair_01) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                dataset
                    .variables
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !is_string_type(v.storage_type))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                let mut out = Vec::new();
                for name in &names {
                    out.push(dataset.column_index(name)?);
                }
                out
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let k = indices.len();
            let mut corr = vec![vec![f64::NAN; k]; k];
            let mut pvals = vec![vec![f64::NAN; k]; k];
            let mut counts = vec![vec![0usize; k]; k];
            let mut n01 = 0usize;
            for i in 0..k {
                corr[i][i] = 1.0;
                pvals[i][i] = 0.0;
                counts[i][i] = mask.iter().enumerate().filter(|(r, &sel)| sel && dataset.rows[*r][indices[i]].as_number().is_some()).count();
                for j in 0..i {
                    let mut xs = Vec::new();
                    let mut ys = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        if let (Some(x), Some(y)) = (
                            dataset.rows[r][indices[i]].as_number(),
                            dataset.rows[r][indices[j]].as_number(),
                        ) {
                            xs.push(x);
                            ys.push(y);
                        }
                    }
                    let n = xs.len();
                    counts[i][j] = n;
                    counts[j][i] = n;
                    if i == 1 && j == 0 {
                        n01 = n;
                    }
                    if n >= 2 {
                        let mx = xs.iter().sum::<f64>() / n as f64;
                        let my = ys.iter().sum::<f64>() / n as f64;
                        let mut cov = 0.0;
                        let mut vx = 0.0;
                        let mut vy = 0.0;
                        for (x, y) in xs.iter().zip(&ys) {
                            let dx = x - mx;
                            let dy = y - my;
                            cov += dx * dy;
                            vx += dx * dx;
                            vy += dy * dy;
                        }
                        let denom = (vx * vy).sqrt();
                        let val = if denom > 0.0 { cov / denom } else { f64::NAN };
                        corr[i][j] = val;
                        corr[j][i] = val;
                        if val.is_finite() && n > 2 {
                            let pv = if val.abs() >= 1.0 {
                                0.0
                            } else {
                                let t = val.abs() * ((n - 2) as f64 / (1.0 - val * val)).sqrt();
                                crate::regression::t_two_sided_p(t, (n - 2) as f64)
                            };
                            pvals[i][j] = pv;
                            pvals[j][i] = pv;
                        }
                    }
                }
            }
            let n_pairs = (k * k.saturating_sub(1)) / 2;
            if bonferroni && n_pairs > 1 {
                for i in 0..k {
                    for j in 0..k {
                        if i != j && pvals[i][j].is_finite() {
                            pvals[i][j] = (pvals[i][j] * n_pairs as f64).min(1.0);
                        }
                    }
                }
            } else if sidak && n_pairs > 1 {
                for i in 0..k {
                    for j in 0..k {
                        if i != j && pvals[i][j].is_finite() {
                            pvals[i][j] = (1.0 - (1.0 - pvals[i][j]).powi(n_pairs as i32)).clamp(0.0, 1.0);
                        }
                    }
                }
            }
            let var_names: Vec<String> = indices
                .iter()
                .map(|&i| dataset.variables[i].name.clone())
                .collect();
            (var_names, corr, pvals, counts, n01)
        };

        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n_pair_01 as f64));
        if corr.len() >= 2 && corr[0][1].is_finite() {
            r_map.insert("rho".to_string(), Cell::Number(corr[0][1]));
        }
        self.r_results = r_map;
        let k = var_names.len();
        if k > 0 {
            let mut c_data = Vec::with_capacity(k * k);
            let mut s_data = Vec::with_capacity(k * k);
            for i in 0..k {
                for j in 0..k {
                    c_data.push(corr[i][j]);
                    s_data.push(if i == j { f64::NAN } else { pvals[i][j] });
                }
            }
            let mut c_mat = StataMatrix::new(k, k, c_data);
            c_mat.row_names = var_names.clone();
            c_mat.col_names = var_names.clone();
            let mut s_mat = StataMatrix::new(k, k, s_data);
            s_mat.row_names = var_names.clone();
            s_mat.col_names = var_names.clone();
            self.r_matrices.insert("C".to_string(), c_mat);
            self.r_matrices.insert("sig".to_string(), s_mat);
        }

        if !quiet {
            print!("{:>12}  ", "");
            for name in &var_names {
                print!(" {:>9}", name);
            }
            println!();
            for (i, row_corr) in corr.iter().enumerate() {
                print!("{:>12}  ", var_names[i]);
                for (j, &val) in row_corr.iter().enumerate().take(i + 1) {
                    if !val.is_finite() {
                        print!(" {:>9}", ".");
                    } else if i == j {
                        print!(" {:>9.4}", val);
                    } else {
                        let pv = pvals[i][j];
                        let hide = print_alpha.is_some_and(|pa| pv.is_finite() && pv > pa);
                        if hide {
                            print!(" {:>9}", "");
                        } else {
                            let star = star_alpha.is_some_and(|sa| pv.is_finite() && pv <= sa);
                            if star {
                                print!(" {:>8.4}*", val);
                            } else {
                                print!(" {:>9.4}", val);
                            }
                        }
                    }
                }
                println!();
                if show_sig && i > 0 {
                    print!("{:>12}  ", "");
                    for j in 0..i {
                        let pv = pvals[i][j];
                        if pv.is_finite() {
                            print!(" {:>9.4}", pv);
                        } else {
                            print!(" {:>9}", "");
                        }
                    }
                    println!();
                }
                if show_obs {
                    print!("{:>12}  ", "");
                    for j in 0..=i {
                        print!(" {:>9}", counts[i][j]);
                    }
                    println!();
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_correlate(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut covariance = false;
        let mut show_means = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "covariance"
                || low == "covarianc"
                || low == "covarian"
                || low == "covaria"
                || low == "covari"
                || low == "covar"
                || low == "cova"
                || low == "cov"
                || low == "co"
                || low == "c"
            {
                covariance = true;
            } else if low == "means" || low == "mean" || low == "m" {
                show_means = true;
            } else if low == "noformat" || low == "wrap" {
                // accepted display options
            } else {
                return Err(format!("correlate option is not implemented: {opt}"));
            }
        }
        let _ = show_means;
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let (main, qualifiers) = split_qualifiers(&main_nw)?;
        let names = split_names(&main);
        let (indices, var_names, complete_rows, row_weights, has_weight) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let indices: Vec<usize> = if names.is_empty() {
                dataset
                    .variables
                    .iter()
                    .enumerate()
                    .filter(|(_, v)| !is_string_type(v.storage_type))
                    .map(|(i, _)| i)
                    .collect()
            } else {
                expand_varlist_columns(dataset, &main)?
            };
            let wcol = match &weight_clause {
                Some((_, wv)) => Some(dataset.column_index(wv)?),
                None => None,
            };
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut complete_rows: Vec<Vec<f64>> = Vec::new();
            let mut row_weights: Vec<f64> = Vec::new();
            for (r, row) in dataset.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                let w = match wcol {
                    Some(wc) => match row[wc].as_number() {
                        Some(wv) if wv > 0.0 => wv,
                        _ => continue,
                    },
                    None => 1.0,
                };
                let mut vals = Vec::with_capacity(indices.len());
                let mut ok = true;
                for &col in &indices {
                    if let Some(v) = row[col].as_number() {
                        vals.push(v);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    complete_rows.push(vals);
                    row_weights.push(w);
                }
            }
            let var_names: Vec<String> = indices
                .iter()
                .map(|&i| dataset.variables[i].name.clone())
                .collect();
            (indices, var_names, complete_rows, row_weights, weight_clause.is_some())
        };

        let n = complete_rows.len();
        let sum_w: f64 = row_weights.iter().sum();
        let k = indices.len();
        let mut r_map = HashMap::new();
        r_map.insert("N".to_string(), Cell::Number(n as f64));
        r_map.insert("sum_w".to_string(), Cell::Number(sum_w));

        let mut means = vec![0.0; k];
        if n > 0 && sum_w > 0.0 {
            for (ri, row) in complete_rows.iter().enumerate() {
                let w = row_weights[ri];
                for j in 0..k {
                    means[j] += w * row[j];
                }
            }
            for mean in &mut means {
                *mean /= sum_w;
            }
        }

        let mut mat = vec![vec![f64::NAN; k]; k];
        if n >= 2 && sum_w > 0.0 {
            let mut ss = vec![0.0; k];
            for (ri, row) in complete_rows.iter().enumerate() {
                let w = row_weights[ri];
                for j in 0..k {
                    let d = row[j] - means[j];
                    ss[j] += w * d * d;
                }
            }
            let cov_denom = if has_weight {
                sum_w * ((n - 1) as f64 / n as f64)
            } else {
                (n - 1) as f64
            };
            for i in 0..k {
                if covariance {
                    mat[i][i] = ss[i] / cov_denom;
                } else {
                    mat[i][i] = 1.0;
                }
                for j in 0..i {
                    let mut cp = 0.0;
                    for (ri, row) in complete_rows.iter().enumerate() {
                        let w = row_weights[ri];
                        cp += w * (row[i] - means[i]) * (row[j] - means[j]);
                    }
                    let val = if covariance {
                        cp / cov_denom
                    } else {
                        let denom = (ss[i] * ss[j]).sqrt();
                        if denom > 0.0 { cp / denom } else { f64::NAN }
                    };
                    mat[i][j] = val;
                    mat[j][i] = val;
                }
            }
        }

        if covariance {
            if k >= 1 && mat[0][0].is_finite() {
                r_map.insert("Var_1".to_string(), Cell::Number(mat[0][0]));
            }
            if k >= 2 && mat[1][1].is_finite() {
                r_map.insert("Var_2".to_string(), Cell::Number(mat[1][1]));
            }
            if k >= 2 && mat[0][1].is_finite() {
                r_map.insert("cov_12".to_string(), Cell::Number(mat[0][1]));
            }
        } else if k >= 2 && mat[0][1].is_finite() {
            r_map.insert("rho".to_string(), Cell::Number(mat[0][1]));
        }
        let mut flat = Vec::with_capacity(k * k);
        for row_v in &mat {
            flat.extend_from_slice(row_v);
        }
        self.r_results = r_map;
        self.r_matrices.clear();
        self.r_matrices.insert(
            "C".to_string(),
            StataMatrix {
                rows: k,
                cols: k,
                data: flat,
                row_names: var_names.clone(),
                col_names: var_names.clone(),
                row_eqs: Vec::new(),
                col_eqs: Vec::new(),
            },
        );
        let corr = mat;

        if !quiet {
            if has_weight {
                println!("(analytic weights assumed)");
                let fmt_commas = |x: f64| -> String {
                    let s = format!("{x:.0}");
                    let mut out = String::new();
                    let bytes = s.as_bytes();
                    for (idx, &b) in bytes.iter().enumerate() {
                        if idx > 0 && (bytes.len() - idx) % 3 == 0 && b != b'-' {
                            out.push(',');
                        }
                        out.push(b as char);
                    }
                    out
                };
                println!("(sum of wgt is {})", fmt_commas(sum_w));
            }
            println!("(obs={})", coef_table::fmt_int_commas(n));
            let block = 7usize;
            let mut c0 = 0usize;
            while c0 < k {
                let c1 = (c0 + block).min(k);
                if c0 > 0 {
                    println!();
                }
                print!("{:>12}  ", "");
                for name in &var_names[c0..c1] {
                    print!(" {:>9}", name);
                }
                println!();
                for (i, row_corr) in corr.iter().enumerate().skip(c0) {
                    print!("{:>12}  ", var_names[i]);
                    let end = (i + 1).min(c1);
                    for &val in row_corr.iter().take(end).skip(c0) {
                        if val.is_finite() {
                            if covariance {
                                print!(" {:>9}", coef_table::fmt_g(val, 8));
                            } else {
                                print!(" {:>9.4}", val);
                            }
                        } else {
                            print!(" {:>9}", ".");
                        }
                    }
                    println!();
                }
                c0 += block;
            }
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_spearman(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum SpearStat {
            Rho,
            Obs,
            P,
        }

        fn spearman_beta_p(rx: &[f64], ry: &[f64], rho: f64, sxx: f64, syy: f64, t_c: f64) -> (f64, f64, f64) {
            let n = rx.len();
            if n < 3 || sxx <= 0.0 || syy <= 0.0 {
                return (0.0, 0.0, 1.0);
            }
            if n >= 4 {
                let nf = n as f64;
                let mx = rx.iter().sum::<f64>() / nf;
                let my = ry.iter().sum::<f64>() / nf;
                let mut sx2 = 0.0;
                let mut sx3 = 0.0;
                let mut sx4 = 0.0;
                let mut sy2 = 0.0;
                let mut sy3 = 0.0;
                let mut sy4 = 0.0;
                for i in 0..n {
                    let dx = rx[i] - mx;
                    let dx2 = dx * dx;
                    sx2 += dx2;
                    sx3 += dx2 * dx;
                    sx4 += dx2 * dx2;
                    let dy = ry[i] - my;
                    let dy2 = dy * dy;
                    sy2 += dy2;
                    sy3 += dy2 * dy;
                    sy4 += dy2 * dy2;
                }
                let v = sx2 * sy2 / (nf - 1.0);
                if v > 0.0 {
                    let mu3 = nf * sx3 * sy3 / ((nf - 1.0) * (nf - 2.0));
                    let bx = sx2 * sx2;
                    let by = sy2 * sy2;
                    let mu4 = sx4 * sy4 / nf
                        + 4.0 * sx4 * sy4 / (nf * (nf - 1.0))
                        + 3.0 * (bx - sx4) * (by - sy4) / (nf * (nf - 1.0))
                        + 6.0 * (2.0 * sx4 - bx) * (2.0 * sy4 - by)
                            / (nf * (nf - 1.0) * (nf - 2.0))
                        + 9.0 * (2.0 * sx4 - bx) * (2.0 * sy4 - by)
                            / (nf * (nf - 1.0) * (nf - 2.0) * (nf - 3.0));
                    let g3 = mu3 / (v * v.sqrt());
                    let g4 = mu4 / (v * v);
                    let denom_r = 6.0 + 3.0 * g3 * g3 - 2.0 * g4;
                    if denom_r > 0.0 {
                        let r = 6.0 * (g4 - g3 * g3 - 1.0) / denom_r;
                        let d_denom = (r + 2.0) * (r + 3.0) * g4 - 3.0 * (r - 6.0) * (r + 1.0);
                        if r > 0.0 && d_denom > 0.0 {
                            let d = (1.0 - 24.0 * (r + 1.0) / d_denom).max(0.0);
                            if d < 1.0 {
                                let sd = d.sqrt();
                                let a = 0.5 * r * (1.0 - sd);
                                let b = 0.5 * r * (1.0 + sd);
                                let (alpha, beta) = if g3 > 0.0 { (a, b) } else { (b, a) };
                                if alpha > 0.0 && beta > 0.0 {
                                    let sc = (v * (alpha + beta + 1.0) / (alpha * beta)).sqrt();
                                    let l = -alpha * sc;
                                    let u = beta * sc;
                                    let span = u - l;
                                    if span > 0.0 && span.is_finite() {
                                        let s = ((t_c - l) / span).clamp(0.0, 1.0);
                                        let p_l = crate::regression::reg_incomplete_beta(s, alpha, beta);
                                        let p_u = crate::regression::reg_incomplete_beta(1.0 - s, beta, alpha);
                                        let p_two = (2.0 * p_l.min(p_u)).min(1.0);
                                        return (p_l, p_u, p_two);
                                    }
                                }
                            }
                        }
                    }
                }
            }
            if rho.abs() >= 1.0 {
                if rho >= 0.0 { (1.0, 0.0, 0.0) } else { (0.0, 1.0, 0.0) }
            } else {
                let t = rho * (((n - 2) as f64) / (1.0 - rho * rho)).sqrt();
                let p_two = t_two_sided_p(t.abs(), (n - 2) as f64);
                let p_u = if t >= 0.0 { 0.5 * p_two } else { 1.0 - 0.5 * p_two };
                let p_l = 1.0 - p_u;
                (p_l, p_u, p_two)
            }
        }

        let (main, options) = split_comma(rest);
        let mut pairwise = false;
        let mut force_matrix = false;
        let mut bonferroni = false;
        let mut sidak = false;
        let mut print_alpha: Option<f64> = None;
        let mut star_alpha: Option<f64> = None;
        let mut stats: Vec<SpearStat> = vec![SpearStat::Rho];
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "pw" {
                pairwise = true;
            } else if matches!(low.as_str(), "mat" | "matr" | "matri" | "matrix") {
                force_matrix = true;
            } else if matches!(low.as_str(), "bon" | "bonf" | "bonfe" | "bonfer" | "bonferr" | "bonferro" | "bonferron" | "bonferroni") {
                bonferroni = true;
            } else if matches!(low.as_str(), "sid" | "sida" | "sidak") {
                sidak = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stats", "stat"]) {
                let mut parsed = Vec::new();
                for tok in inner.split_whitespace() {
                    match tok.to_ascii_lowercase().as_str() {
                        "rho" => parsed.push(SpearStat::Rho),
                        "obs" => parsed.push(SpearStat::Obs),
                        "p" => parsed.push(SpearStat::P),
                        other => return Err(rc_err(198, format!("invalid stats({other})"))),
                    }
                }
                if parsed.is_empty() || parsed.len() > 3 {
                    return Err(rc_err(198, format!("invalid stats({inner})")));
                }
                stats = parsed;
            } else if let Some(inner) = parse_paren_option(&opt, &["print", "prin", "pri", "pr"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid print({inner})")))?;
                print_alpha = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["star", "sta", "st"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid star({inner})")))?;
                star_alpha = Some(v);
            } else {
                return Err(format!("spearman option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (cols, col_names, data_cols) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            if cols.len() < 2 {
                return Err("spearman requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut raw_cols: Vec<Vec<Option<f64>>> = vec![Vec::new(); cols.len()];
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if !pairwise && cols.iter().any(|&c| row[c].as_number().is_none()) {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    raw_cols[j].push(row[c].as_number());
                }
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (cols.len(), names, raw_cols)
        };

        let compute_midranks = |vals: &[f64]| -> Vec<f64> {
            let n = vals.len();
            let mut idx: Vec<usize> = (0..n).collect();
            idx.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
            let mut ranks = vec![0.0; n];
            let mut i = 0usize;
            while i < n {
                let mut j = i + 1;
                while j < n && (vals[idx[j]] - vals[idx[i]]).abs() == 0.0 {
                    j += 1;
                }
                let avg = 0.5 * ((i + 1) as f64 + (j as f64));
                for &k in &idx[i..j] {
                    ranks[k] = avg;
                }
                i = j;
            }
            ranks
        };

        let mut rho_mat = vec![0.0; cols * cols];
        let mut p_mat = vec![f64::NAN; cols * cols];
        let mut nobs_mat = vec![0.0; cols * cols];
        let mut last_n = 0usize;
        let mut last_rho = 0.0;
        let mut last_p = 1.0;
        let mut last_p_l = 0.0;
        let mut last_p_u = 0.0;
        let mut min_n = usize::MAX;
        let mut max_n = 0usize;
        let mut sum_pair_n = 0usize;
        let mut pair_count = 0usize;

        for a in 0..cols {
            let n_diag = data_cols[a].iter().filter(|v| v.is_some()).count();
            rho_mat[a * cols + a] = 1.0;
            p_mat[a * cols + a] = f64::NAN;
            nobs_mat[a * cols + a] = n_diag as f64;
            for b in (a + 1)..cols {
                let mut xv = Vec::new();
                let mut yv = Vec::new();
                for i in 0..data_cols[a].len() {
                    if let (Some(x), Some(y)) = (data_cols[a][i], data_cols[b][i]) {
                        xv.push(x);
                        yv.push(y);
                    }
                }
                let n = xv.len();
                min_n = min_n.min(n);
                max_n = max_n.max(n);
                sum_pair_n += n;
                pair_count += 1;
                let (rho, p_l, p_u, p) = if n >= 3 {
                    let rx = compute_midranks(&xv);
                    let ry = compute_midranks(&yv);
                    let mx = rx.iter().sum::<f64>() / (n as f64);
                    let my = ry.iter().sum::<f64>() / (n as f64);
                    let mut sxx = 0.0;
                    let mut syy = 0.0;
                    let mut sxy = 0.0;
                    for i in 0..n {
                        let dx = rx[i] - mx;
                        let dy = ry[i] - my;
                        sxx += dx * dx;
                        syy += dy * dy;
                        sxy += dx * dy;
                    }
                    let r = if sxx > 0.0 && syy > 0.0 {
                        (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0)
                    } else {
                        0.0
                    };
                    let (pl, pu, pv) = spearman_beta_p(&rx, &ry, r, sxx, syy, sxy);
                    (r, pl, pu, pv)
                } else {
                    (0.0, 0.0, 0.0, 1.0)
                };
                rho_mat[a * cols + b] = rho;
                rho_mat[b * cols + a] = rho;
                p_mat[a * cols + b] = p;
                p_mat[b * cols + a] = p;
                nobs_mat[a * cols + b] = n as f64;
                nobs_mat[b * cols + a] = n as f64;
                last_n = n;
                last_rho = rho;
                last_p_l = p_l;
                last_p_u = p_u;
                last_p = p;
            }
        }
        if min_n == usize::MAX {
            min_n = 0;
        }
        let avg_n = if pair_count > 0 {
            (sum_pair_n as f64 / pair_count as f64).round() as usize
        } else {
            0
        };

        if pair_count > 1 && (bonferroni || sidak) {
            let kf = pair_count as f64;
            for a in 0..cols {
                for b in (a + 1)..cols {
                    let p_raw = p_mat[a * cols + b];
                    let p_adj = if !p_raw.is_finite() {
                        p_raw
                    } else if bonferroni {
                        (p_raw * kf).min(1.0)
                    } else if p_raw >= 1.0 {
                        1.0
                    } else if p_raw <= 0.0 {
                        0.0
                    } else {
                        (-(kf * (-p_raw).ln_1p()).exp_m1()).clamp(0.0, 1.0)
                    };
                    p_mat[a * cols + b] = p_adj;
                    p_mat[b * cols + a] = p_adj;
                }
            }
            last_p = p_mat[(cols - 2) * cols + (cols - 1)];
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("rho".to_string(), Cell::Number(last_rho));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        self.r_results
            .insert("p_l".to_string(), Cell::Number(last_p_l));
        self.r_results
            .insert("p_u".to_string(), Cell::Number(last_p_u));
        self.r_matrices.insert(
            "Nobs".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: nobs_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "Rho".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: rho_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "P".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: p_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        if !quiet {
            if cols == 2 && !force_matrix {
                println!("Number of observations = {:>6}", last_n);
                println!("        Spearman's rho = {:>6.4}", last_rho);
                println!(
                    "Test of H0: {} and {} are independent",
                    col_names[0], col_names[1]
                );
                println!("                  Prob = {:>6.4}", last_p);
            } else {
                if min_n == max_n {
                    println!("Number of observations = {min_n}");
                } else {
                    println!("Number of observations:");
                    println!("                      min = {min_n}");
                    println!("                      avg = {avg_n}");
                    println!("                      max = {max_n}");
                }
                if stats.len() > 1 {
                    println!("\n   Key\n");
                    for st in &stats {
                        let label = match st {
                            SpearStat::Rho => "rho",
                            SpearStat::Obs => "Number of obs",
                            SpearStat::P => "p-value",
                        };
                        println!("    {label}");
                    }
                }
                println!();
                let abbrev8 = |name: &str| -> String {
                    let chars: Vec<char> = name.chars().collect();
                    if chars.len() <= 8 {
                        name.to_string()
                    } else {
                        let mut s: String = chars[..6].iter().collect();
                        s.push('~');
                        s.push(chars[chars.len() - 1]);
                        s
                    }
                };
                let w = col_names.iter().map(|s| s.len()).max().unwrap_or(8).max(12);
                print!("{:>w$}  ", "");
                for cn in &col_names {
                    print!(" {:>9}", abbrev8(cn));
                }
                println!();
                for r in 0..cols {
                    for (si, st) in stats.iter().enumerate() {
                        if si == 0 {
                            let rn: String = col_names[r].chars().take(w).collect();
                            print!("{rn:>w$}  ");
                        } else {
                            print!("{:>w$}  ", "");
                        }
                        for c in 0..=r {
                            let idx = r * cols + c;
                            let pv = p_mat[idx];
                            let hide = c < r && print_alpha.is_some_and(|pa| pv.is_finite() && pv > pa);
                            match st {
                                SpearStat::Rho => {
                                    if hide {
                                        print!(" {:>9}", "");
                                    } else if c < r && star_alpha.is_some_and(|sa| pv.is_finite() && pv <= sa) {
                                        print!(" {:>8.4}*", rho_mat[idx]);
                                    } else {
                                        print!(" {:>9.4}", rho_mat[idx]);
                                    }
                                }
                                SpearStat::Obs => {
                                    print!(" {:>9.0}", nobs_mat[idx]);
                                }
                                SpearStat::P => {
                                    if c == r || !pv.is_finite() {
                                        print!(" {:>9}", ".");
                                    } else {
                                        print!(" {:>9.4}", pv);
                                    }
                                }
                            }
                        }
                        println!();
                    }
                    if r + 1 < cols {
                        println!();
                    }
                }
            }
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_ktau(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        #[derive(Clone, Copy, PartialEq, Eq)]
        enum KtauStat {
            TauA,
            TauB,
            Score,
            Se,
            Obs,
            P,
        }

        let (main, options) = split_comma(rest);
        let mut pairwise = false;
        let mut force_matrix = false;
        let mut bonferroni = false;
        let mut sidak = false;
        let mut print_alpha: Option<f64> = None;
        let mut star_alpha: Option<f64> = None;
        let mut stats: Vec<KtauStat> = vec![KtauStat::TauA];
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "pw" {
                pairwise = true;
            } else if matches!(low.as_str(), "mat" | "matr" | "matri" | "matrix") {
                force_matrix = true;
            } else if matches!(low.as_str(), "bon" | "bonf" | "bonfe" | "bonfer" | "bonferr" | "bonferro" | "bonferron" | "bonferroni") {
                bonferroni = true;
            } else if matches!(low.as_str(), "sid" | "sida" | "sidak") {
                sidak = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["stats", "stat"]) {
                let mut parsed = Vec::new();
                for tok in inner.split_whitespace() {
                    match tok.to_ascii_lowercase().as_str() {
                        "taua" => parsed.push(KtauStat::TauA),
                        "taub" => parsed.push(KtauStat::TauB),
                        "score" => parsed.push(KtauStat::Score),
                        "se" => parsed.push(KtauStat::Se),
                        "obs" => parsed.push(KtauStat::Obs),
                        "p" => parsed.push(KtauStat::P),
                        other => return Err(rc_err(198, format!("invalid stats({other})"))),
                    }
                }
                if parsed.is_empty() || parsed.len() > 6 {
                    return Err(rc_err(198, format!("invalid stats({inner})")));
                }
                stats = parsed;
            } else if let Some(inner) = parse_paren_option(&opt, &["print", "prin", "pri", "pr"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid print({inner})")))?;
                print_alpha = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["star", "sta", "st"]) {
                let v = inner.trim().parse::<f64>().map_err(|_| rc_err(198, format!("invalid star({inner})")))?;
                star_alpha = Some(v);
            } else {
                return Err(format!("ktau option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (cols, col_names, data_cols) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            if cols.len() < 2 {
                return Err("ktau requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut raw_cols: Vec<Vec<Option<f64>>> = vec![Vec::new(); cols.len()];
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if !pairwise && cols.iter().any(|&c| row[c].as_number().is_none()) {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    raw_cols[j].push(row[c].as_number());
                }
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (cols.len(), names, raw_cols)
        };

        let tie_terms = |vals: &[f64]| -> (f64, f64, f64, f64) {
            let mut s = vals.to_vec();
            s.sort_by(|a, b| a.total_cmp(b));
            let mut t_pairs = 0.0;
            let mut v1 = 0.0;
            let mut v2 = 0.0;
            let mut v3 = 0.0;
            let mut i = 0usize;
            while i < s.len() {
                let mut j = i + 1;
                while j < s.len() && (s[j] - s[i]).abs() == 0.0 {
                    j += 1;
                }
                let t = (j - i) as f64;
                if t > 1.0 {
                    t_pairs += t * (t - 1.0) / 2.0;
                    v1 += t * (t - 1.0) * (2.0 * t + 5.0);
                    v2 += t * (t - 1.0) * (t - 2.0);
                    v3 += t * (t - 1.0);
                }
                i = j;
            }
            (t_pairs, v1, v2, v3)
        };

        let mut tau_a_mat = vec![0.0; cols * cols];
        let mut tau_b_mat = vec![0.0; cols * cols];
        let mut score_mat = vec![0.0; cols * cols];
        let mut se_score_mat = vec![0.0; cols * cols];
        let mut nobs_mat = vec![0.0; cols * cols];
        let mut p_mat = vec![f64::NAN; cols * cols];
        let mut last_n = 0usize;
        let mut last_tau_a = 0.0;
        let mut last_tau_b = 0.0;
        let mut last_score = 0.0;
        let mut last_se = 0.0;
        let mut last_p = 1.0;
        let mut min_n = usize::MAX;
        let mut max_n = 0usize;
        let mut sum_pair_n = 0usize;
        let mut pair_count = 0usize;

        for a in 0..cols {
            let xv: Vec<f64> = data_cols[a].iter().filter_map(|&v| v).collect();
            let n = xv.len();
            let nf = n as f64;
            let n0 = nf * (nf - 1.0) / 2.0;
            let (tx, vx1, vx2, vx3) = tie_terms(&xv);
            let var_diag = if n >= 3 {
                (nf * (nf - 1.0) * (2.0 * nf + 5.0) - vx1 - vx1) / 18.0
                    + (vx2 * vx2) / (9.0 * nf * (nf - 1.0) * (nf - 2.0))
                    + (vx3 * vx3) / (2.0 * nf * (nf - 1.0))
            } else {
                0.0
            };
            tau_a_mat[a * cols + a] = if n0 > 0.0 { (n0 - tx) / n0 } else { 1.0 };
            tau_b_mat[a * cols + a] = 1.0;
            score_mat[a * cols + a] = n0 - tx;
            se_score_mat[a * cols + a] = var_diag.max(0.0).sqrt();
            nobs_mat[a * cols + a] = nf;
            p_mat[a * cols + a] = f64::NAN;
            for b in (a + 1)..cols {
                let mut xv = Vec::new();
                let mut yv = Vec::new();
                for i in 0..data_cols[a].len() {
                    if let (Some(x), Some(y)) = (data_cols[a][i], data_cols[b][i]) {
                        xv.push(x);
                        yv.push(y);
                    }
                }
                let n = xv.len();
                min_n = min_n.min(n);
                max_n = max_n.max(n);
                sum_pair_n += n;
                pair_count += 1;
                let nf = n as f64;
                let mut concordant = 0.0;
                let mut discordant = 0.0;
                for i in 0..n {
                    for j in (i + 1)..n {
                        let dx = xv[j] - xv[i];
                        let dy = yv[j] - yv[i];
                        let prod = dx * dy;
                        if prod > 0.0 {
                            concordant += 1.0;
                        } else if prod < 0.0 {
                            discordant += 1.0;
                        }
                    }
                }
                let score = concordant - discordant;
                let n0 = nf * (nf - 1.0) / 2.0;
                let (tx, vx1, vx2, vx3) = tie_terms(&xv);
                let (ty, vy1, vy2, vy3) = tie_terms(&yv);
                let tau_a = if n0 > 0.0 { score / n0 } else { 0.0 };
                let denom_b = ((n0 - tx) * (n0 - ty)).max(0.0).sqrt();
                let tau_b = if denom_b > 0.0 { score / denom_b } else { 0.0 };
                let var_s = if n >= 3 {
                    (nf * (nf - 1.0) * (2.0 * nf + 5.0) - vx1 - vy1) / 18.0
                        + (vx2 * vy2) / (9.0 * nf * (nf - 1.0) * (nf - 2.0))
                        + (vx3 * vy3) / (2.0 * nf * (nf - 1.0))
                } else {
                    0.0
                };
                let se_score = var_s.max(0.0).sqrt();
                let p_val = if se_score > 0.0 {
                    let z = ((score.abs() - 1.0).max(0.0)) / se_score;
                    2.0 * (1.0 - normal_cdf(z))
                } else {
                    1.0
                };
                tau_a_mat[a * cols + b] = tau_a;
                tau_a_mat[b * cols + a] = tau_a;
                tau_b_mat[a * cols + b] = tau_b;
                tau_b_mat[b * cols + a] = tau_b;
                score_mat[a * cols + b] = score;
                score_mat[b * cols + a] = score;
                se_score_mat[a * cols + b] = se_score;
                se_score_mat[b * cols + a] = se_score;
                nobs_mat[a * cols + b] = nf;
                nobs_mat[b * cols + a] = nf;
                p_mat[a * cols + b] = p_val;
                p_mat[b * cols + a] = p_val;
                last_n = n;
                last_tau_a = tau_a;
                last_tau_b = tau_b;
                last_score = score;
                last_se = se_score;
                last_p = p_val;
            }
        }
        if min_n == usize::MAX {
            min_n = 0;
        }
        let avg_n = if pair_count > 0 {
            (sum_pair_n as f64 / pair_count as f64).round() as usize
        } else {
            0
        };

        if pair_count > 1 && (bonferroni || sidak) {
            let kf = pair_count as f64;
            for a in 0..cols {
                for b in (a + 1)..cols {
                    let p_raw = p_mat[a * cols + b];
                    let p_adj = if !p_raw.is_finite() {
                        p_raw
                    } else if bonferroni {
                        (p_raw * kf).min(1.0)
                    } else if p_raw >= 1.0 {
                        1.0
                    } else if p_raw <= 0.0 {
                        0.0
                    } else {
                        (-(kf * (-p_raw).ln_1p()).exp_m1()).clamp(0.0, 1.0)
                    };
                    p_mat[a * cols + b] = p_adj;
                    p_mat[b * cols + a] = p_adj;
                }
            }
            last_p = p_mat[(cols - 2) * cols + (cols - 1)];
        }

        self.r_results.clear();
        self.r_matrices.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("tau_a".to_string(), Cell::Number(last_tau_a));
        self.r_results
            .insert("tau_b".to_string(), Cell::Number(last_tau_b));
        self.r_results
            .insert("score".to_string(), Cell::Number(last_score));
        self.r_results
            .insert("se_score".to_string(), Cell::Number(last_se));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        self.r_matrices.insert(
            "Nobs".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: nobs_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "Tau_a".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: tau_a_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "Tau_b".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: tau_b_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "Score".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: score_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "Se_Score".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: se_score_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        self.r_matrices.insert(
            "P".to_string(),
            StataMatrix {
                rows: cols,
                cols,
                data: p_mat.clone(),
                row_names: col_names.clone(),
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); cols],
                col_eqs: vec![String::new(); cols],
            },
        );
        if !quiet {
            if cols == 2 && !force_matrix {
                println!("Number of observations = {:>6}", last_n);
                println!("       Kendall's tau-a = {:>6.4}", last_tau_a);
                println!("       Kendall's tau-b = {:>6.4}", last_tau_b);
                println!("       Kendall's score = {:>6.0}", last_score);
                println!("           SE of score = {:>6.3}", last_se);
                println!(
                    "Test of H0: {} and {} are independent",
                    col_names[0], col_names[1]
                );
                println!("                  Prob = {:>6.4}", last_p);
            } else {
                if min_n == max_n {
                    println!("Number of observations = {min_n}");
                } else {
                    println!("Number of observations:");
                    println!("                      min = {min_n}");
                    println!("                      avg = {avg_n}");
                    println!("                      max = {max_n}");
                }
                if stats.len() > 1 {
                    println!("\n   Key\n");
                    for st in &stats {
                        let label = match st {
                            KtauStat::TauA => "tau_a",
                            KtauStat::TauB => "tau_b",
                            KtauStat::Score => "score",
                            KtauStat::Se => "se of score",
                            KtauStat::Obs => "Number of obs",
                            KtauStat::P => "p-value",
                        };
                        println!("    {label}");
                    }
                }
                println!();
                let abbrev8 = |name: &str| -> String {
                    let chars: Vec<char> = name.chars().collect();
                    if chars.len() <= 8 {
                        name.to_string()
                    } else {
                        let mut s: String = chars[..6].iter().collect();
                        s.push('~');
                        s.push(chars[chars.len() - 1]);
                        s
                    }
                };
                let w = col_names.iter().map(|s| s.len()).max().unwrap_or(8).max(12);
                print!("{:>w$}  ", "");
                for cn in &col_names {
                    print!(" {:>9}", abbrev8(cn));
                }
                println!();
                for r in 0..cols {
                    for (si, st) in stats.iter().enumerate() {
                        if si == 0 {
                            let rn: String = col_names[r].chars().take(w).collect();
                            print!("{rn:>w$}  ");
                        } else {
                            print!("{:>w$}  ", "");
                        }
                        for c in 0..=r {
                            let idx = r * cols + c;
                            let pv = p_mat[idx];
                            let hide = c < r && print_alpha.is_some_and(|pa| pv.is_finite() && pv > pa);
                            let star = c < r && star_alpha.is_some_and(|sa| pv.is_finite() && pv <= sa);
                            match st {
                                KtauStat::TauA => {
                                    if hide {
                                        print!(" {:>9}", "");
                                    } else if star {
                                        print!(" {:>8.4}*", tau_a_mat[idx]);
                                    } else {
                                        print!(" {:>9.4}", tau_a_mat[idx]);
                                    }
                                }
                                KtauStat::TauB => {
                                    if hide {
                                        print!(" {:>9}", "");
                                    } else if star {
                                        print!(" {:>8.4}*", tau_b_mat[idx]);
                                    } else {
                                        print!(" {:>9.4}", tau_b_mat[idx]);
                                    }
                                }
                                KtauStat::Score => {
                                    print!(" {:>9.4}", score_mat[idx]);
                                }
                                KtauStat::Se => {
                                    print!(" {:>9.4}", se_score_mat[idx]);
                                }
                                KtauStat::Obs => {
                                    print!(" {:>9.0}", nobs_mat[idx]);
                                }
                                KtauStat::P => {
                                    if c == r || !pv.is_finite() {
                                        print!(" {:>9}", ".");
                                    } else {
                                        print!(" {:>9.4}", pv);
                                    }
                                }
                            }
                        }
                        println!();
                    }
                    if r + 1 < cols {
                        println!();
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_sdtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else {
                return Err(format!("sdtest option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let sample_sd = |vals: &[f64]| -> (usize, f64, f64) {
            let n = vals.len();
            if n == 0 {
                return (0, 0.0, 0.0);
            }
            let mean = vals.iter().sum::<f64>() / (n as f64);
            if n < 2 {
                return (n, mean, 0.0);
            }
            let var = vals.iter().map(|&v| (v - mean).powi(2)).sum::<f64>() / ((n - 1) as f64);
            (n, mean, var.sqrt())
        };
        let print_var_ratio = |col_hdr: &str, lbl1: &str, lbl2: &str, v1: &[f64], v2: &[f64], lvl: f64| {
            let (n1, m1, sd1) = sample_sd(v1);
            let (n2, m2, sd2) = sample_sd(v2);
            let mut combined = Vec::with_capacity(n1 + n2);
            combined.extend_from_slice(v1);
            combined.extend_from_slice(v2);
            let (nc, mc, sdc) = sample_sd(&combined);
            let df1 = (n1 - 1) as f64;
            let df2 = (n2 - 1) as f64;
            let dfc = (nc - 1) as f64;
            let alpha = 1.0 - lvl / 100.0;
            let se1 = sd1 / (n1 as f64).sqrt();
            let se2 = sd2 / (n2 as f64).sqrt();
            let sec = sdc / (nc as f64).sqrt();
            let t1 = crate::regression::t_inv_two_sided(alpha, df1);
            let t2 = crate::regression::t_inv_two_sided(alpha, df2);
            let tc = crate::regression::t_inv_two_sided(alpha, dfc);
            let f = (sd1 * sd1) / (sd2 * sd2);
            let p_u = f_sf(f, df1, df2);
            let p_l = 1.0 - p_u;
            let p = (2.0 * p_l.min(p_u)).min(1.0);
            let two_lbl = if p_l <= p_u { "2*Pr(F < f)" } else { "2*Pr(F > f)" };
            let lvl_txt = coef_table::fmt_level(lvl);
            println!("Variance ratio test");
            println!();
            println!("{col_hdr:>8}     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
            println!("---------------------------------------------------------------------------");
            println!(
                "{lbl1:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                n1,
                coef_table::fmt_g(m1, 9),
                coef_table::fmt_g(se1, 9),
                coef_table::fmt_g(sd1, 9),
                coef_table::fmt_g(m1 - t1 * se1, 9),
                coef_table::fmt_g(m1 + t1 * se1, 9),
            );
            println!(
                "{lbl2:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                n2,
                coef_table::fmt_g(m2, 9),
                coef_table::fmt_g(se2, 9),
                coef_table::fmt_g(sd2, 9),
                coef_table::fmt_g(m2 - t2 * se2, 9),
                coef_table::fmt_g(m2 + t2 * se2, 9),
            );
            println!("---------------------------------------------------------------------------");
            println!(
                "Combined   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                nc,
                coef_table::fmt_g(mc, 9),
                coef_table::fmt_g(sec, 9),
                coef_table::fmt_g(sdc, 9),
                coef_table::fmt_g(mc - tc * sec, 9),
                coef_table::fmt_g(mc + tc * sec, 9),
            );
            println!("---------------------------------------------------------------------------");
            println!("    ratio = sd({lbl1}) / sd({lbl2})                                f = {f:>8.4}");
            println!("H0: ratio = 1                                   Degrees of freedom = {df1:>4.0}, {df2:.0}");
            println!();
            println!("    Ha: ratio < 1               Ha: ratio != 1               Ha: ratio > 1");
            println!("  Pr(F < f) = {p_l:.4}          {two_lbl} = {p:.4}          Pr(F > f) = {p_u:.4}");
        };

        if let Some(eq_pos) = spec_str.find("==") {
            let lhs = spec_str[..eq_pos].trim();
            let rhs = spec_str[eq_pos + 2..].trim();
            let (name1, v1, rhs_is_var, name2, v2, sd0) = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let c1 = ds.column_index(lhs)?;
                let name1 = ds.variables[c1].name.clone();
                let mask = self.selected_mask(ds, &qualifiers)?;
                let vals1: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c1].as_number())
                    .collect();
                if let Some(c2) = ds.variable_index(rhs) {
                    let name2 = ds.variables[c2].name.clone();
                    let vals2: Vec<f64> = ds
                        .rows
                        .iter()
                        .enumerate()
                        .filter(|&(r, _)| mask[r])
                        .filter_map(|(_, row)| row[c2].as_number())
                        .collect();
                    (name1, vals1, true, name2, vals2, 0.0)
                } else {
                    let env = self.scalar_env();
                    let sd0 = evaluate(rhs, &env)?
                        .as_number()
                        .ok_or_else(|| format!("invalid sdtest null value: {rhs}"))?;
                    (name1, vals1, false, String::new(), Vec::new(), sd0)
                }
            };
            self.r_results.clear();
            if !rhs_is_var {
                let (n, mean_v, sd) = sample_sd(&v1);
                if n < 2 || sd0 <= 0.0 {
                    return Err("sdtest requires at least 2 observations and positive null sd".to_string());
                }
                let df = (n - 1) as f64;
                let chi2 = df * (sd * sd) / (sd0 * sd0);
                let p_u = chi2_sf(chi2, df);
                let p_l = 1.0 - p_u;
                let p = (2.0 * p_l.min(p_u)).min(1.0);
                let two_lbl = if p_u <= p_l { "2*Pr(C > c)" } else { "2*Pr(C < c)" };
                self.r_results.insert("N".to_string(), Cell::Number(n as f64));
                self.r_results.insert("sd".to_string(), Cell::Number(sd));
                self.r_results.insert("df".to_string(), Cell::Number(df));
                self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
                self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
                self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
                self.r_results.insert("p".to_string(), Cell::Number(p));
                if !quiet {
                    let se_v = sd / (n as f64).sqrt();
                    let t_c = crate::regression::t_inv_two_sided(1.0 - level / 100.0, df);
                    let lvl_txt = coef_table::fmt_level(level);
                    let sd0_txt = coef_table::fmt_g(sd0, 9);
                    println!("One-sample test of variance");
                    println!();
                    println!("Variable     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
                    println!("---------------------------------------------------------------------------");
                    println!(
                        "{name1:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                        n,
                        coef_table::fmt_g(mean_v, 9),
                        coef_table::fmt_g(se_v, 9),
                        coef_table::fmt_g(sd, 9),
                        coef_table::fmt_g(mean_v - t_c * se_v, 9),
                        coef_table::fmt_g(mean_v + t_c * se_v, 9),
                    );
                    println!("---------------------------------------------------------------------------");
                    println!("    sd = sd({name1})                                        c = chi2 = {chi2:>8.4}");
                    println!("H0: sd = {sd0_txt}                                    Degrees of freedom = {df:>8.0}");
                    println!();
                    println!("    Ha: sd < {sd0_txt}             Ha: sd != {sd0_txt}             Ha: sd > {sd0_txt}");
                    println!("  Pr(C < c) = {p_l:.4}      {two_lbl} = {p:.4}        Pr(C > c) = {p_u:.4}");
                }
                return Ok(());
            } else {
                let (n1, _m1, sd1) = sample_sd(&v1);
                let (n2, _m2, sd2) = sample_sd(&v2);
                if n1 < 2 || n2 < 2 || sd2 <= 0.0 {
                    return Err("sdtest requires at least 2 observations per group".to_string());
                }
                let df1 = (n1 - 1) as f64;
                let df2 = (n2 - 1) as f64;
                let f = (sd1 * sd1) / (sd2 * sd2);
                let p_u = f_sf(f, df1, df2);
                let p_l = 1.0 - p_u;
                let p = (2.0 * p_l.min(p_u)).min(1.0);
                self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
                self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
                self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
                self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
                self.r_results.insert("df_1".to_string(), Cell::Number(df1));
                self.r_results.insert("df_2".to_string(), Cell::Number(df2));
                self.r_results.insert("F".to_string(), Cell::Number(f));
                self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
                self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
                self.r_results.insert("p".to_string(), Cell::Number(p));
                if !quiet {
                    print_var_ratio("Variable", &name1, &name2, &v1, &v2, level);
                }
                return Ok(());
            }
        }

        let gvar = by_var.ok_or_else(|| "sdtest requires '== #' or 'by(groupvar)'".to_string())?;
        let vname = spec_str.trim();
        let (lbl1, v1, lbl2, v2) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let gname = ds.variables[gc].name.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, (String, Vec<f64>)> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let (k, lbl) = match &row[gc] {
                            Cell::Number(v) => {
                                let disp = coef_table::fmt_g(*v, 9);
                                let l = coef_table::lookup_value_label(Some(ds), &gname, &disp)
                                    .unwrap_or(disp);
                                (format!("{v:020.6}"), l)
                            }
                            Cell::String(s) => (s.clone(), s.clone()),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                        }
                        gmap.entry(k).or_insert_with(|| (lbl, Vec::new())).1.push(xv);
                    }
                }
            }
            gkeys.sort();
            if gkeys.len() != 2 {
                return Err(format!("sdtest by({gvar}) requires exactly 2 groups, found {}", gkeys.len()));
            }
            let (l1, vals1) = gmap.remove(&gkeys[0]).unwrap_or_default();
            let (l2, vals2) = gmap.remove(&gkeys[1]).unwrap_or_default();
            (l1, vals1, l2, vals2)
        };
        let (n1, _m1, sd1) = sample_sd(&v1);
        let (n2, _m2, sd2) = sample_sd(&v2);
        if n1 < 2 || n2 < 2 || sd2 <= 0.0 {
            return Err("sdtest requires at least 2 observations per group".to_string());
        }
        let df1 = (n1 - 1) as f64;
        let df2 = (n2 - 1) as f64;
        let f = (sd1 * sd1) / (sd2 * sd2);
        let p_u = f_sf(f, df1, df2);
        let p_l = 1.0 - p_u;
        let p = (2.0 * p_l.min(p_u)).min(1.0);
        self.r_results.clear();
        self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
        self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
        self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
        self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        self.r_results.insert("F".to_string(), Cell::Number(f));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if !quiet {
            print_var_ratio("Group", &lbl1, &lbl2, &v1, &v2, level);
        }
        Ok(())
    }

    /// `[R] sdtest` immediate `sdtesti` (4-arg one-sample & 6-arg two-sample variance-comparison test).
    pub(super) fn exec_sdtesti(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else {
                return Err(crate::errors::rc_err(198, format!("sdtesti option is not implemented: {opt}")));
            }
        }
        let env = self.scalar_env();
        let toks: Vec<&str> = main.split_whitespace().collect();
        let parse_req_num = |tok: &str| -> Result<f64, String> {
            match evaluate(tok, &env)? {
                Cell::Number(v) if v.is_finite() => Ok(v),
                _ => Err(crate::errors::rc_err(198, format!("sdtesti invalid numeric argument '{tok}'"))),
            }
        };
        let parse_opt_mean = |tok: &str| -> Result<Option<f64>, String> {
            if tok == "." {
                return Ok(None);
            }
            match evaluate(tok, &env)? {
                Cell::Number(v) if v.is_finite() => Ok(Some(v)),
                Cell::Missing | Cell::ExtendedMissing(_) => Ok(None),
                _ => Err(crate::errors::rc_err(198, format!("sdtesti invalid mean argument '{tok}'"))),
            }
        };
        let fmt_opt_g = |v: Option<f64>| -> String {
            match v {
                Some(x) => coef_table::fmt_g(x, 9),
                None => ".".to_string(),
            }
        };
        let alpha = 1.0 - level / 100.0;
        let lvl_txt = coef_table::fmt_level(level);

        if toks.len() == 4 {
            let n = parse_req_num(toks[0])?;
            let mean = parse_opt_mean(toks[1])?;
            let sd = parse_req_num(toks[2])?;
            let sd0 = parse_req_num(toks[3])?;
            if n < 2.0 || sd < 0.0 || sd0 <= 0.0 {
                return Err(crate::errors::rc_err(198, "sdtesti requires N >= 2, sd >= 0, and positive null sd"));
            }
            let df = n - 1.0;
            let se = sd / n.sqrt();
            let chi2 = df * (sd * sd) / (sd0 * sd0);
            let p_u = chi2_sf(chi2, df);
            let p_l = 1.0 - p_u;
            let p = (2.0 * p_l.min(p_u)).min(1.0);
            let two_lbl = if p_u <= p_l { "2*Pr(C > c)" } else { "2*Pr(C < c)" };
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("sd".to_string(), Cell::Number(sd));
            self.r_results.insert("df".to_string(), Cell::Number(df));
            self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            if !quiet {
                let (lb, ub) = match mean {
                    Some(m) => {
                        let tc = crate::regression::t_inv_two_sided(alpha, df);
                        (Some(m - tc * se), Some(m + tc * se))
                    }
                    None => (None, None),
                };
                let sd0_txt = coef_table::fmt_g(sd0, 9);
                println!("One-sample test of variance");
                println!();
                println!("             Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
                println!("---------------------------------------------------------------------------");
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "x",
                    n,
                    fmt_opt_g(mean),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(sd, 9),
                    fmt_opt_g(lb),
                    fmt_opt_g(ub),
                );
                println!("---------------------------------------------------------------------------");
                println!("    sd = sd(x)                                              c = chi2 = {chi2:>8.4}");
                println!("H0: sd = {sd0_txt}                                    Degrees of freedom = {df:>8.0}");
                println!();
                println!("    Ha: sd < {sd0_txt}             Ha: sd != {sd0_txt}             Ha: sd > {sd0_txt}");
                println!("  Pr(C < c) = {p_l:.4}      {two_lbl} = {p:.4}        Pr(C > c) = {p_u:.4}");
            }
            Ok(())
        } else if toks.len() == 6 {
            let n1 = parse_req_num(toks[0])?;
            let m1 = parse_opt_mean(toks[1])?;
            let sd1 = parse_req_num(toks[2])?;
            let n2 = parse_req_num(toks[3])?;
            let m2 = parse_opt_mean(toks[4])?;
            let sd2 = parse_req_num(toks[5])?;
            if n1 < 2.0 || n2 < 2.0 || sd1 < 0.0 || sd2 <= 0.0 {
                return Err(crate::errors::rc_err(198, "sdtesti requires N >= 2, sd1 >= 0, and sd2 > 0"));
            }
            let df1 = n1 - 1.0;
            let df2 = n2 - 1.0;
            let se1 = sd1 / n1.sqrt();
            let se2 = sd2 / n2.sqrt();
            let f = (sd1 * sd1) / (sd2 * sd2);
            let p_u = f_sf(f, df1, df2);
            let p_l = 1.0 - p_u;
            let p = (2.0 * p_l.min(p_u)).min(1.0);
            let two_lbl = if p_l <= p_u { "2*Pr(F < f)" } else { "2*Pr(F > f)" };
            self.r_results.clear();
            self.r_results.insert("N_1".to_string(), Cell::Number(n1));
            self.r_results.insert("N_2".to_string(), Cell::Number(n2));
            self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
            self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
            self.r_results.insert("df_1".to_string(), Cell::Number(df1));
            self.r_results.insert("df_2".to_string(), Cell::Number(df2));
            self.r_results.insert("F".to_string(), Cell::Number(f));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            if !quiet {
                let (lb1, ub1) = match m1 {
                    Some(m) => {
                        let t1 = crate::regression::t_inv_two_sided(alpha, df1);
                        (Some(m - t1 * se1), Some(m + t1 * se1))
                    }
                    None => (None, None),
                };
                let (lb2, ub2) = match m2 {
                    Some(m) => {
                        let t2 = crate::regression::t_inv_two_sided(alpha, df2);
                        (Some(m - t2 * se2), Some(m + t2 * se2))
                    }
                    None => (None, None),
                };
                let nc = n1 + n2;
                let (mc, sec, sdc, lbc, ubc) = match (m1, m2) {
                    (Some(a), Some(b)) => {
                        let muc = (n1 * a + n2 * b) / nc;
                        let sd_comb = ((df1 * sd1 * sd1
                            + df2 * sd2 * sd2
                            + n1 * (a - muc).powi(2)
                            + n2 * (b - muc).powi(2))
                            / (nc - 1.0))
                            .sqrt();
                        let se_comb = sd_comb / nc.sqrt();
                        let tc = crate::regression::t_inv_two_sided(alpha, nc - 1.0);
                        (
                            Some(muc),
                            Some(se_comb),
                            Some(sd_comb),
                            Some(muc - tc * se_comb),
                            Some(muc + tc * se_comb),
                        )
                    }
                    _ => (None, None, None, None, None),
                };
                println!("Variance ratio test");
                println!();
                println!("             Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
                println!("---------------------------------------------------------------------------");
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "x",
                    n1,
                    fmt_opt_g(m1),
                    coef_table::fmt_g(se1, 9),
                    coef_table::fmt_g(sd1, 9),
                    fmt_opt_g(lb1),
                    fmt_opt_g(ub1),
                );
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "y",
                    n2,
                    fmt_opt_g(m2),
                    coef_table::fmt_g(se2, 9),
                    coef_table::fmt_g(sd2, 9),
                    fmt_opt_g(lb2),
                    fmt_opt_g(ub2),
                );
                println!("---------------------------------------------------------------------------");
                println!(
                    "Combined   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    nc,
                    fmt_opt_g(mc),
                    fmt_opt_g(sec),
                    fmt_opt_g(sdc),
                    fmt_opt_g(lbc),
                    fmt_opt_g(ubc),
                );
                println!("---------------------------------------------------------------------------");
                println!("    ratio = sd(x) / sd(y)                                      f = {f:>8.4}");
                println!("H0: ratio = 1                                   Degrees of freedom = {df1:>4.0}, {df2:.0}");
                println!();
                println!("    Ha: ratio < 1               Ha: ratio != 1               Ha: ratio > 1");
                println!("  Pr(F < f) = {p_l:.4}          {two_lbl} = {p:.4}          Pr(F > f) = {p_u:.4}");
            }
            Ok(())
        } else {
            Err(crate::errors::rc_err(198, "sdtesti requires 4 or 6 numeric arguments"))
        }
    }

    pub(super) fn exec_sktest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noadjust = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noadjust") {
                noadjust = true;
            } else {
                return Err(format!("sktest option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let series: Vec<(String, Vec<f64>)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let vals: Vec<f64> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(_, row)| row[c].as_number())
                    .collect();
                out.push((ds.variables[c].name.clone(), vals));
            }
            out
        };
        if series.is_empty() {
            return Err("sktest requires at least one variable".to_string());
        }

        let mut last_n = 0usize;
        let mut last_pskew = 1.0;
        let mut last_pkurt = 1.0;
        let mut last_chi2 = 0.0;
        let mut last_pchi2 = 1.0;

        if !quiet {
            let chi2_hdr = if noadjust { "    chi2(2)" } else { "Adj chi2(2)" };
            println!("Skewness and kurtosis tests for normality");
            println!("                                                          Joint test");
            println!("    Variable       Obs  Pr(skewness)  Pr(kurtosis)  {chi2_hdr}  Prob>chi2");
        }
        for (name, vals) in &series {
            let n = vals.len();
            if n < 8 {
                return Err(format!("sktest requires at least 8 observations for {name}"));
            }
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / nf;
            let m3 = vals.iter().map(|&x| (x - mean).powi(3)).sum::<f64>() / nf;
            let m4 = vals.iter().map(|&x| (x - mean).powi(4)).sum::<f64>() / nf;
            let g1 = m3 / m2.powf(1.5);
            let b2 = m4 / (m2 * m2);

            // Skewness Z1 (D'Agostino, Belanger & D'Agostino 1990)
            let y = g1 * (((nf + 1.0) * (nf + 3.0)) / (6.0 * (nf - 2.0))).sqrt();
            let beta2_g1 = (3.0 * (nf * nf + 27.0 * nf - 70.0) * (nf + 1.0) * (nf + 3.0))
                / ((nf - 2.0) * (nf + 5.0) * (nf + 7.0) * (nf + 9.0));
            let w2 = -1.0 + (2.0 * (beta2_g1 - 1.0)).sqrt();
            let delta = 1.0 / (0.5 * w2.ln()).sqrt();
            let alpha = (2.0 / (w2 - 1.0)).sqrt();
            let ya = y / alpha;
            let z1 = delta * (ya + (ya * ya + 1.0).sqrt()).ln();
            let p_skew = 2.0 * (1.0 - normal_cdf(z1.abs()));

            // Kurtosis Z2 (Anscombe & Glynn 1983 / D'Agostino 1990)
            let e_b2 = 3.0 * (nf - 1.0) / (nf + 1.0);
            let var_b2 = (24.0 * nf * (nf - 2.0) * (nf - 3.0))
                / ((nf + 1.0).powi(2) * (nf + 3.0) * (nf + 5.0));
            let x_k = (b2 - e_b2) / var_b2.sqrt();
            let sqrt_beta1 = (6.0 * (nf * nf - 5.0 * nf + 2.0) / ((nf + 7.0) * (nf + 9.0)))
                * ((6.0 * (nf + 3.0) * (nf + 5.0)) / (nf * (nf - 2.0) * (nf - 3.0))).sqrt();
            let a_k = 6.0
                + (8.0 / sqrt_beta1)
                    * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
            let inner = (1.0 - 2.0 / a_k) / (1.0 + x_k * (2.0 / (a_k - 4.0)).sqrt());
            let cbrt_inner = inner.signum() * inner.abs().powf(1.0 / 3.0);
            let z2 = ((1.0 - 2.0 / (9.0 * a_k)) - cbrt_inner) / (2.0 / (9.0 * a_k)).sqrt();
            let p_kurt = 2.0 * (1.0 - normal_cdf(z2.abs()));

            let k2_raw = z1 * z1 + z2 * z2;
            let (chi2, p_chi2) = if noadjust {
                (k2_raw, (-0.5 * k2_raw).exp())
            } else {
                // Royston (1991c) empirical adjustment (Stata 19 [R] sktest p. 5)
                // Compute in log space so extreme k2 values never clamp at normal_inv_cdf's 1e-15 floor.
                let ln_p_raw = -0.5 * k2_raw;
                let zc = {
                    let t = (-2.0 * ln_p_raw).max(0.0).sqrt();
                    let mut z = if t > 1.0 {
                        t - (2.515517 + 0.802853 * t + 0.010328 * t * t)
                            / (1.0 + 1.432788 * t + 0.189269 * t * t + 0.001308 * t * t * t)
                    } else {
                        -normal_inv_cdf(ln_p_raw.exp().clamp(1e-15, 1.0 - 1e-15))
                    };
                    if t > 5.0 {
                        let half_ln_2pi = 0.5 * (2.0 * std::f64::consts::PI).ln();
                        for _ in 0..6 {
                            let f = crate::regression::ln_normal_cdf(-z) - ln_p_raw;
                            let lp = -0.5 * z * z - half_ln_2pi;
                            let deriv = -(lp - crate::regression::ln_normal_cdf(-z)).exp();
                            if !deriv.is_finite() || deriv.abs() < 1e-30 {
                                break;
                            }
                            let step = (f / deriv).clamp(-2.0, 2.0);
                            z -= step;
                            if step.abs() < 1e-12 {
                                break;
                            }
                        }
                    } else {
                        z = -normal_inv_cdf(ln_p_raw.exp().clamp(1e-15, 1.0 - 1e-15));
                    }
                    z
                };
                let lnn = nf.ln();
                let zt = 0.55 * nf.powf(0.2) - 0.21;
                let a1 = (-5.0 + 3.46 * lnn) * (-1.37 * lnn).exp();
                let b1 = 1.0 + (0.854 - 0.148 * lnn) * (-0.55 * lnn).exp();
                let denom = 1.0 - 2.37 * lnn;
                let a2 = a1 - (2.13 / denom) * zt;
                let b2_r = 2.13 / denom + b1;
                let z_adj = if zc < -1.0 {
                    zc
                } else if zc < zt {
                    a1 + b1 * zc
                } else {
                    a2 + b2_r * zc
                };
                let ln_p_adj = crate::regression::ln_normal_cdf(-z_adj).min(0.0);
                let p_adj = ln_p_adj.exp().clamp(0.0, 1.0);
                (-2.0 * ln_p_adj, p_adj)
            };

            if !quiet {
                println!(
                    "{name:>12}   {:>7}        {p_skew:>6.4}        {p_kurt:>6.4}       {chi2:>6.2}     {p_chi2:>6.4}",
                    coef_table::fmt_int_commas(n)
                );
            }
            last_n = n;
            last_pskew = p_skew;
            last_pkurt = p_kurt;
            last_chi2 = chi2;
            last_pchi2 = p_chi2;
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("p_skew".to_string(), Cell::Number(last_pskew));
        self.r_results
            .insert("p_kurt".to_string(), Cell::Number(last_pkurt));
        self.r_results
            .insert("chi2".to_string(), Cell::Number(last_chi2));
        self.r_results
            .insert("p_chi2".to_string(), Cell::Number(last_pchi2));
        Ok(())
    }

    pub(super) fn exec_ksmirnov(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut exact = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("exact") {
                exact = true;
            } else {
                return Err(format!("ksmirnov option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;

        let ks_asymp_p = |d: f64, m_eff: f64| -> f64 {
            if d <= 0.0 {
                return 1.0;
            }
            let z2 = m_eff * d * d;
            let mut sum = 0.0;
            for i in 1..=5 {
                let sign = if i % 2 == 1 { 1.0 } else { -1.0 };
                sum += sign * (-2.0 * (i as f64).powi(2) * z2).exp();
            }
            (2.0 * sum).clamp(0.0, 1.0)
        };

        let ks_exact_p = |n1: usize, n2: usize, d_obs: f64| -> f64 {
            if n1 == 0 || n2 == 0 || d_obs <= 0.0 {
                return 1.0;
            }
            let fn1 = n1 as f64;
            let fn2 = n2 as f64;
            let thresh = d_obs - 1e-12;
            let mut dp = vec![vec![0.0_f64; n2 + 1]; n1 + 1];
            dp[0][0] = 1.0;
            for i in 0..=n1 {
                for j in 0..=n2 {
                    if i == 0 && j == 0 {
                        continue;
                    }
                    let diff = (i as f64 / fn1 - j as f64 / fn2).abs();
                    if diff < thresh {
                        let from_up = if i > 0 { dp[i - 1][j] } else { 0.0 };
                        let from_left = if j > 0 { dp[i][j - 1] } else { 0.0 };
                        dp[i][j] = from_up + from_left;
                    }
                }
            }
            let mut log_binom = 0.0_f64;
            let k = n1.min(n2);
            let total = n1 + n2;
            for i in 0..k {
                log_binom += ((total - i) as f64).ln() - ((i + 1) as f64).ln();
            }
            let total_paths = log_binom.exp();
            if !total_paths.is_finite() || total_paths <= 0.0 {
                return ks_asymp_p(d_obs, (fn1 * fn2) / (fn1 + fn2));
            }
            (1.0 - dp[n1][n2] / total_paths).clamp(0.0, 1.0)
        };

        if let Some(eq_pos) = find_top_level_char(&spec_str, '=') {
            // One-sample test: ksmirnov varname = exp
            let vname = spec_str[..eq_pos].trim();
            let rhs_expr = spec_str[eq_pos + 1..].trim();
            let mut pairs: Vec<(f64, f64)> = {
                let ds = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let vc = ds.column_index(vname)?;
                let mask = self.selected_mask(ds, &qualifiers)?;
                let mut out = Vec::new();
                for (r, row) in ds.rows.iter().enumerate() {
                    if !mask[r] {
                        continue;
                    }
                    if let Some(xv) = row[vc].as_number() {
                        let env = self.row_env(ds, r);
                        if let Some(gv) = evaluate(rhs_expr, &env)?.as_number() {
                            out.push((xv, gv));
                        }
                    }
                }
                out
            };
            let n = pairs.len();
            if n == 0 {
                return Err("ksmirnov: no observations".to_string());
            }
            pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
            let nf = n as f64;
            let mut d1 = 0.0_f64;
            let mut d2 = 0.0_f64;
            for (i, &(_, g)) in pairs.iter().enumerate() {
                let f_hi = ((i + 1) as f64) / nf;
                let f_lo = (i as f64) / nf;
                d1 = d1.max(f_hi - g);
                d2 = d2.min(f_lo - g);
            }
            let d = d1.abs().max(d2.abs());
            let p1 = (-2.0 * nf * d1 * d1).exp().clamp(0.0, 1.0);
            let p2 = (-2.0 * nf * d2 * d2).exp().clamp(0.0, 1.0);
            let p = ks_asymp_p(d, nf);

            self.r_results.clear();
            self.r_results.insert("D_1".to_string(), Cell::Number(d1));
            self.r_results.insert("p_1".to_string(), Cell::Number(p1));
            self.r_results.insert("D_2".to_string(), Cell::Number(d2));
            self.r_results.insert("p_2".to_string(), Cell::Number(p2));
            self.r_results.insert("D".to_string(), Cell::Number(d));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            if !quiet {
                println!(
                    "One-sample Kolmogorov- Smirnov test against theoretical distribution"
                );
                println!("            {rhs_expr}");
                println!();
                println!("Smaller group             D     p-value");
                println!("{}", "-".repeat(39));
                println!("{vname:<16} {:>10.4}  {:>10.3}", d1, p1);
                println!("{:<16} {:>10.4}  {:>10.3}", "Cumulative", d2, p2);
                println!("{}", "-".repeat(39));
                println!("{:<16} {:>10.4}  {:>10.3}", "Combined K-S", d, p);
            }
            return Ok(());
        }

        // Two-sample test: ksmirnov varname, by(groupvar)
        let gvar = by_var.ok_or_else(|| "ksmirnov requires '= exp' or 'by(groupvar)'".to_string())?;
        let vname = spec_str.trim();
        let (mut v1, mut v2, g1_label, g2_label) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, Vec<f64>> = HashMap::new();
            let mut glabel_map: HashMap<String, String> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let k = match &row[gc] {
                            Cell::Number(v) => format!("{v:020.6}"),
                            Cell::String(s) => s.clone(),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                            let raw = format_cell_for_display(&row[gc]);
                            let lbl = super::coef_table::lookup_value_label(Some(ds), &gvar, &raw)
                                .unwrap_or(raw);
                            glabel_map.insert(k.clone(), lbl);
                        }
                        gmap.entry(k).or_default().push(xv);
                    }
                }
            }
            gkeys.sort();
            if gkeys.len() != 2 {
                return Err(format!(
                    "ksmirnov by({gvar}) requires exactly 2 groups, found {}",
                    gkeys.len()
                ));
            }
            (
                gmap.remove(&gkeys[0]).unwrap_or_default(),
                gmap.remove(&gkeys[1]).unwrap_or_default(),
                glabel_map.remove(&gkeys[0]).unwrap_or_default(),
                glabel_map.remove(&gkeys[1]).unwrap_or_default(),
            )
        };
        v1.sort_by(|a, b| a.total_cmp(b));
        v2.sort_by(|a, b| a.total_cmp(b));
        let n1_u = v1.len();
        let n2_u = v2.len();
        let n1 = n1_u as f64;
        let n2 = n2_u as f64;
        let mut all_x: Vec<f64> = v1.iter().chain(&v2).copied().collect();
        all_x.sort_by(|a, b| a.total_cmp(b));
        all_x.dedup_by(|a, b| (*a - *b).abs() == 0.0);

        let mut d1 = 0.0_f64;
        let mut d2 = 0.0_f64;
        for x in all_x {
            let f1 = (v1.iter().filter(|&&v| v <= x).count() as f64) / n1;
            let f2 = (v2.iter().filter(|&&v| v <= x).count() as f64) / n2;
            let diff = f1 - f2;
            d1 = d1.max(diff);
            d2 = d2.min(diff);
        }
        let d = d1.abs().max(d2.abs());
        let m_eff = (n1 * n2) / (n1 + n2);
        let p1 = (-2.0 * m_eff * d1 * d1).exp().clamp(0.0, 1.0);
        let p2 = (-2.0 * m_eff * d2 * d2).exp().clamp(0.0, 1.0);
        let p = ks_asymp_p(d, m_eff);
        let p_exact = if exact {
            Some(ks_exact_p(n1_u, n2_u, d))
        } else {
            None
        };

        self.r_results.clear();
        self.r_results.insert("D_1".to_string(), Cell::Number(d1));
        self.r_results.insert("p_1".to_string(), Cell::Number(p1));
        self.r_results.insert("D_2".to_string(), Cell::Number(d2));
        self.r_results.insert("p_2".to_string(), Cell::Number(p2));
        self.r_results.insert("D".to_string(), Cell::Number(d));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        if let Some(pe) = p_exact {
            self.r_results.insert("p_exact".to_string(), Cell::Number(pe));
        }
        if !quiet {
            println!("Two-sample Kolmogorov- Smirnov test for equality of distribution functions");
            println!();
            if let Some(pe) = p_exact {
                println!("Smaller group             D     p-value      Exact");
                println!("{}", "-".repeat(50));
                println!("{g1_label:<16} {:>10.4}  {:>10.3}", d1, p1);
                println!("{g2_label:<16} {:>10.4}  {:>10.3}", d2, p2);
                println!("{}", "-".repeat(50));
                println!("{:<16} {:>10.4}  {:>10.3}  {:>9.3}", "Combined K-S", d, p, pe);
            } else {
                println!("Smaller group             D     p-value");
                println!("{}", "-".repeat(39));
                println!("{g1_label:<16} {:>10.4}  {:>10.3}", d1, p1);
                println!("{g2_label:<16} {:>10.4}  {:>10.3}", d2, p2);
                println!("{}", "-".repeat(39));
                println!("{:<16} {:>10.4}  {:>10.3}", "Combined K-S", d, p);
            }
        }
        Ok(())
    }

    pub(super) fn exec_swilk(&mut self, rest: &str, quiet: bool, is_francia: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut noties = false;
        let mut lnnormal = false;
        let mut boxcox = false;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("noties") {
                noties = true;
            } else if opt.eq_ignore_ascii_case("lnnormal") {
                if is_francia {
                    return Err("option lnnormal not allowed with sfrancia".to_string());
                }
                lnnormal = true;
            } else if opt.eq_ignore_ascii_case("boxcox") {
                if !is_francia {
                    return Err("option boxcox not allowed with swilk".to_string());
                }
                boxcox = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["generate", "gen"]) {
                if is_francia {
                    return Err("option generate() not allowed with sfrancia".to_string());
                }
                let nm = inner.trim();
                if nm.is_empty() {
                    return Err("generate() requires a variable name".to_string());
                }
                gen_var = Some(nm.to_string());
            } else {
                return Err(format!("swilk/sfrancia option is not implemented: {opt}"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let (total_rows, series): (usize, Vec<(String, Vec<(usize, f64)>)>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &varlist_str)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut out = Vec::with_capacity(cols.len());
            for c in cols {
                let vals: Vec<(usize, f64)> = ds
                    .rows
                    .iter()
                    .enumerate()
                    .filter(|&(r, _)| mask[r])
                    .filter_map(|(r, row)| row[c].as_number().map(|v| (r, v)))
                    .collect();
                out.push((ds.variables[c].name.clone(), vals));
            }
            (ds.rows.len(), out)
        };
        if series.is_empty() {
            return Err("swilk/sfrancia requires at least one variable".to_string());
        }
        if gen_var.is_some() && series.len() != 1 {
            return Err("swilk: generate() allowed with a single variable".to_string());
        }

        let mut last_n = 0usize;
        let mut last_w = 1.0;
        let mut last_v = 1.0;
        let mut last_z = 0.0;
        let mut last_p = 1.0;
        let mut gen_coef_col: Option<Vec<Cell>> = None;

        if !quiet {
            let title = if is_francia {
                "Shapiro-Francia W' test for normal data"
            } else if lnnormal {
                "Shapiro-Wilk W test for 3-parameter lognormal data"
            } else {
                "Shapiro-Wilk W test for normal data"
            };
            println!("{title}");
            if is_francia {
                println!(
                    "{:>12} | {:>5}  {:>8}  {:>7}  {:>7}  {:>8}",
                    "Variable", "Obs", "W'", "V'", "z", "Prob>z"
                );
            } else {
                println!(
                    "{:>12} | {:>5}  {:>8}  {:>7}  {:>7}  {:>8}",
                    "Variable", "Obs", "W", "V", "z", "Prob>z"
                );
            }
            println!("{:-<13}+{:-<45}", "", "");
        }

        for (name, mut pairs) in series {
            let n = pairs.len();
            if n < 4 {
                return Err(format!("swilk requires at least 4 observations for {name}"));
            }
            pairs.sort_by(|a, b| a.1.total_cmp(&b.1).then_with(|| a.0.cmp(&b.0)));
            let vals: Vec<f64> = pairs.iter().map(|&(_, v)| v).collect();
            let nf = n as f64;
            let mean = vals.iter().sum::<f64>() / nf;
            let ss_x: f64 = vals.iter().map(|&x| (x - mean).powi(2)).sum();

            // Blom normal scores m_i = invnormal((r_i - 3/8)/(n + 1/4)), using average midranks for ties by default
            let mut ranks: Vec<f64> = (1..=n).map(|i| i as f64).collect();
            if !noties {
                let mut i = 0usize;
                while i < n {
                    let mut j = i + 1;
                    while j < n && (vals[j] - vals[i]).abs() == 0.0 {
                        j += 1;
                    }
                    if j > i + 1 {
                        let avg_r = 0.5 * ((i + 1) as f64 + (j as f64));
                        for rk in ranks.iter_mut().take(j).skip(i) {
                            *rk = avg_r;
                        }
                    }
                    i = j;
                }
            }
            let m: Vec<f64> = ranks
                .iter()
                .map(|&r| normal_inv_cdf((r - 0.375) / (nf + 0.25)))
                .collect();
            let sum_m2: f64 = m.iter().map(|&v| v * v).sum();

            let sq_corr = |w_vec: &[f64], x_vec: &[f64]| -> f64 {
                let mw = w_vec.iter().sum::<f64>() / (w_vec.len() as f64);
                let mx = x_vec.iter().sum::<f64>() / (x_vec.len() as f64);
                let mut sww = 0.0;
                let mut sxx = 0.0;
                let mut swx = 0.0;
                for (&wi, &xi) in w_vec.iter().zip(x_vec) {
                    let dw = wi - mw;
                    let dx = xi - mx;
                    sww += dw * dw;
                    sxx += dx * dx;
                    swx += dw * dx;
                }
                if sww > 0.0 && sxx > 0.0 {
                    ((swx * swx) / (sww * sxx)).min(1.0)
                } else {
                    1.0
                }
            };

            let (w_stat, v_stat, z_stat, p_val) = if is_francia {
                let wp = sq_corr(&m, &vals);
                // Note: references/text/rswilk.txt cites Royston (1983) for `boxcox` and
                // Royston (1993a) for the default log transform, without printing the
                // Box-Cox polynomial coefficients; default log-transform formulas are used.
                let _ = boxcox;
                let u = nf.ln();
                let v_t = u.ln() - u;
                let mu = -1.2725 + 1.0521 * v_t;
                let w_t = u.ln() + 2.0 / u;
                let sig = 1.0308 - 0.26758 * w_t;
                let y = (1.0 - wp).max(1e-300).ln();
                let z = (y - mu) / sig;
                let p = (1.0 - normal_cdf(z)).clamp(0.0, 1.0);
                let v = (1.0 - wp) / mu.exp();
                (wp, v, z, p)
            } else {
                // Royston (1992) AS R94 weights a_i
                let u = 1.0 / nf.sqrt();
                let c_n = m[n - 1] / sum_m2.sqrt();
                let a_n = c_n
                    + (-2.706056 * u.powi(5)
                        + 4.434685 * u.powi(4)
                        - 2.071190 * u.powi(3)
                        - 0.147981 * u.powi(2)
                        + 0.221157 * u);
                let mut a = vec![0.0; n];
                a[n - 1] = a_n;
                a[0] = -a_n;
                if n >= 6 {
                    let c_nm1 = m[n - 2] / sum_m2.sqrt();
                    let a_nm1 = c_nm1
                        + (-3.582633 * u.powi(5)
                            + 5.682633 * u.powi(4)
                            - 1.752461 * u.powi(3)
                            - 0.293762 * u.powi(2)
                            + 0.042981 * u);
                    a[n - 2] = a_nm1;
                    a[1] = -a_nm1;
                    let phi = (sum_m2 - 2.0 * m[n - 1].powi(2) - 2.0 * m[n - 2].powi(2))
                        / (1.0 - 2.0 * a_n * a_n - 2.0 * a_nm1 * a_nm1);
                    let sqrt_phi = phi.max(1e-30).sqrt();
                    for i in 2..(n - 2) {
                        a[i] = m[i] / sqrt_phi;
                    }
                } else {
                    let phi = (sum_m2 - 2.0 * m[n - 1].powi(2)) / (1.0 - 2.0 * a_n * a_n);
                    let sqrt_phi = phi.max(1e-30).sqrt();
                    for i in 1..(n - 1) {
                        a[i] = m[i] / sqrt_phi;
                    }
                }
                if gen_var.is_some() {
                    let mut coef_col = vec![Cell::Missing; total_rows];
                    for (rank_idx, &(orig_row, _)) in pairs.iter().enumerate() {
                        coef_col[orig_row] = Cell::Number(a[rank_idx]);
                    }
                    gen_coef_col = Some(coef_col);
                }
                let w = sq_corr(&a, &vals);
                let _ = ss_x;
                let (mu, sig, y) = if n >= 12 {
                    let x = nf.ln();
                    let mu = 0.0038915 * x.powi(3) - 0.083751 * x.powi(2) - 0.31082 * x - 1.5861;
                    let sig = (0.0030302 * x.powi(2) - 0.082676 * x - 0.4803).exp();
                    (mu, sig, (1.0 - w).max(1e-300).ln())
                } else {
                    let gamma = 0.459 * nf - 2.273;
                    let y = -(gamma - (1.0 - w).max(1e-300).ln()).max(1e-300).ln();
                    let mu = -0.0006714 * nf.powi(3) + 0.025054 * nf.powi(2) - 0.39978 * nf + 0.5440;
                    let sig = (-0.0020322 * nf.powi(3) + 0.062767 * nf.powi(2) - 0.77857 * nf + 1.3822).exp();
                    (mu, sig, y)
                };
                // Note: references/text/rswilk.txt cites Royston (1992, 1993b) for `lnnormal`
                // without printing the 3-parameter lognormal z/p adjustment coefficients;
                // standard Royston (1992) AS R94 z and p are returned alongside the exact W and V.
                let z = (y - mu) / sig;
                let p = (1.0 - normal_cdf(z)).clamp(0.0, 1.0);
                let v = if n >= 12 {
                    (1.0 - w) / mu.exp()
                } else {
                    1.0
                };
                (w, v, z, p)
            };

            if !quiet {
                println!(
                    "{name:>12} | {:>5}  {w_stat:>8.5}  {v_stat:>7.3}  {z_stat:>7.3}  {p_val:>8.5}",
                    n
                );
            }
            last_n = n;
            last_w = w_stat;
            last_v = v_stat;
            last_z = z_stat;
            last_p = p_val;
        }

        if let (Some(gname), Some(coef_col)) = (gen_var, gen_coef_col) {
            let ds = self
                .dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?;
            ds.add_variable(gname, VariableType::Double, coef_col)?;
        }

        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(last_n as f64));
        self.r_results
            .insert("W".to_string(), Cell::Number(last_w));
        self.r_results
            .insert("V".to_string(), Cell::Number(last_v));
        self.r_results
            .insert("z".to_string(), Cell::Number(last_z));
        self.r_results
            .insert("p".to_string(), Cell::Number(last_p));
        Ok(())
    }

    pub(super) fn exec_robvar(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("robvar option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "robvar requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();

        let (var_title, grp_title, groups_labeled): (String, String, Vec<(String, Vec<f64>)>) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vc = ds.column_index(vname)?;
            let gc = ds.column_index(&gvar)?;
            let gname = ds.variables[gc].name.clone();
            let v_title = if ds.variables[vc].label.trim().is_empty() {
                ds.variables[vc].name.clone()
            } else {
                ds.variables[vc].label.trim().to_string()
            };
            let g_title = if ds.variables[gc].label.trim().is_empty() {
                gname.clone()
            } else {
                ds.variables[gc].label.trim().to_string()
            };
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: HashMap<String, (String, Vec<f64>)> = HashMap::new();
            let mut gkeys: Vec<String> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vc].as_number() {
                    if !row[gc].is_missing() {
                        let (k, lbl) = match &row[gc] {
                            Cell::Number(v) => {
                                let disp = coef_table::fmt_g(*v, 9);
                                let l = coef_table::lookup_value_label(Some(ds), &gname, &disp)
                                    .unwrap_or(disp);
                                (format!("{v:020.6}"), l)
                            }
                            Cell::String(s) => (s.clone(), s.clone()),
                            _ => continue,
                        };
                        if !gmap.contains_key(&k) {
                            gkeys.push(k.clone());
                        }
                        gmap.entry(k).or_insert_with(|| (lbl, Vec::new())).1.push(xv);
                    }
                }
            }
            gkeys.sort();
            let out = gkeys
                .into_iter()
                .filter_map(|k| gmap.remove(&k))
                .filter(|(_, g)| !g.is_empty())
                .collect();
            (v_title, g_title, out)
        };

        let groups: Vec<Vec<f64>> = groups_labeled.iter().map(|(_, g)| g.clone()).collect();
        let k = groups.len();
        let n: usize = groups.iter().map(Vec::len).sum();
        if k < 2 || n <= k {
            return Err("robvar requires at least 2 groups and N > k observations".to_string());
        }

        let anova_f = |z_groups: &[Vec<f64>]| -> f64 {
            let mut all_sum = 0.0;
            let mut all_n = 0usize;
            for g in z_groups {
                all_sum += g.iter().sum::<f64>();
                all_n += g.len();
            }
            let grand_mean = all_sum / (all_n as f64);
            let mut ss_between = 0.0;
            let mut ss_within = 0.0;
            for g in z_groups {
                let gm = g.iter().sum::<f64>() / (g.len() as f64);
                ss_between += (g.len() as f64) * (gm - grand_mean).powi(2);
                ss_within += g.iter().map(|&z| (z - gm).powi(2)).sum::<f64>();
            }
            let df1 = (z_groups.len() - 1) as f64;
            let df2 = (all_n - z_groups.len()) as f64;
            if ss_within > 0.0 {
                (ss_between / df1) / (ss_within / df2)
            } else {
                0.0
            }
        };

        let mut z0_groups: Vec<Vec<f64>> = Vec::with_capacity(k);
        let mut z50_groups: Vec<Vec<f64>> = Vec::with_capacity(k);
        let mut z10_groups: Vec<Vec<f64>> = Vec::with_capacity(k);

        for g in &groups {
            let mut sorted = g.clone();
            sorted.sort_by(|a, b| a.total_cmp(b));
            let gn = sorted.len();
            let mean = sorted.iter().sum::<f64>() / (gn as f64);
            let median = if gn % 2 == 1 {
                sorted[gn / 2]
            } else {
                0.5 * (sorted[gn / 2 - 1] + sorted[gn / 2])
            };
            let stata_pctile = |s: &[f64], p: f64| -> f64 {
                let n_f = s.len() as f64;
                let h = p * n_f;
                let k = h.floor() as usize;
                if (h - (k as f64)).abs() < 1e-12 && k >= 1 && k < s.len() {
                    0.5 * (s[k - 1] + s[k])
                } else {
                    s[k.min(s.len() - 1)]
                }
            };
            let q10 = stata_pctile(&sorted, 0.10);
            let q90 = stata_pctile(&sorted, 0.90);
            let kept: Vec<f64> = sorted
                .iter()
                .copied()
                .filter(|&v| v >= q10 && v <= q90)
                .collect();
            let mean10 = if kept.is_empty() {
                mean
            } else {
                kept.iter().sum::<f64>() / (kept.len() as f64)
            };

            z0_groups.push(g.iter().map(|&x| (x - mean).abs()).collect());
            z50_groups.push(g.iter().map(|&x| (x - median).abs()).collect());
            z10_groups.push(g.iter().map(|&x| (x - mean10).abs()).collect());
        }

        let df1 = (k - 1) as f64;
        let df2 = (n - k) as f64;
        let w0 = anova_f(&z0_groups);
        let p_w0 = f_sf(w0, df1, df2);
        let w50 = anova_f(&z50_groups);
        let p_w50 = f_sf(w50, df1, df2);
        let w10 = anova_f(&z10_groups);
        let p_w10 = f_sf(w10, df1, df2);

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        self.r_results.insert("w0".to_string(), Cell::Number(w0));
        self.r_results.insert("p_w0".to_string(), Cell::Number(p_w0));
        self.r_results.insert("w50".to_string(), Cell::Number(w50));
        self.r_results.insert("p_w50".to_string(), Cell::Number(p_w50));
        self.r_results.insert("w10".to_string(), Cell::Number(w10));
        self.r_results.insert("p_w10".to_string(), Cell::Number(p_w10));

        if !quiet {
            let lbl_w = groups_labeled
                .iter()
                .map(|(l, _)| l.len())
                .chain(std::iter::once(grp_title.len()))
                .chain(std::iter::once(5))
                .max()
                .unwrap_or(10)
                .max(12);
            let mean_sd = |vals: &[f64]| -> (f64, String) {
                let gn = vals.len();
                let m = vals.iter().sum::<f64>() / (gn as f64);
                let sd_txt = if gn >= 2 {
                    let v = vals.iter().map(|&x| (x - m).powi(2)).sum::<f64>() / ((gn - 1) as f64);
                    coef_table::fmt_g(v.sqrt(), 10)
                } else {
                    ".".to_string()
                };
                (m, sd_txt)
            };
            let title_indent = lbl_w + 1;
            println!("{:indent$}Summary of {var_title}", "", indent = title_indent);
            println!("{grp_title:>lbl_w$}         Mean   Std. dev.       Freq.");
            let sep = "-".repeat(lbl_w + 38);
            println!("{sep}");
            let mut all_vals = Vec::with_capacity(n);
            for (lbl, g) in &groups_labeled {
                let (gm, gsd) = mean_sd(g);
                println!(
                    "{lbl:>lbl_w$}   {:>10}  {:>10}  {:>10}",
                    coef_table::fmt_g(gm, 10),
                    gsd,
                    coef_table::fmt_int_commas(g.len()),
                );
                all_vals.extend_from_slice(g);
            }
            println!("{sep}");
            let (tm, tsd) = mean_sd(&all_vals);
            println!(
                "{:>lbl_w$}   {:>10}  {:>10}  {:>10}",
                "Total",
                coef_table::fmt_g(tm, 10),
                tsd,
                coef_table::fmt_int_commas(all_vals.len()),
            );
            println!();
            println!("W0  = {w0:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w0:.8}");
            println!("W50 = {w50:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w50:.8}");
            println!("W10 = {w10:.8}   df({df1:.0}, {df2:.0})   Pr > F = {p_w10:.8}");
        }
        Ok(())
    }

    pub(super) fn exec_misstable(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_all, options) = split_comma(rest.trim());
        let (sub, after) = split_word(main_all.trim());
        let sub_lc = sub.to_ascii_lowercase();
        let is_sum = sub_lc.len() >= 2 && "summarize".starts_with(&sub_lc);
        let is_pat = sub_lc.len() >= 3 && "patterns".starts_with(&sub_lc);
        let is_tree = sub_lc.len() >= 2 && "tree".starts_with(&sub_lc);
        let is_nest = sub_lc.len() >= 3 && "nested".starts_with(&sub_lc);
        if sub_lc.is_empty() {
            return Err(subcommand_err("misstable", ""));
        }
        if !is_sum && !is_pat && !is_tree && !is_nest {
            return Err(subcommand_err("misstable", sub));
        }

        let (varlist_str, qualifiers) = split_qualifiers(after.trim())?;

        fn is_miss_cell(cell: &Cell, exok: bool) -> bool {
            match cell {
                Cell::Missing => true,
                Cell::ExtendedMissing(_) => !exok,
                Cell::Number(_) => false,
                Cell::String(s) => s.is_empty(),
            }
        }

        fn build_tree_rows(
            rows: &[usize],
            depth: usize,
            miss_flags: &[Vec<bool>],
            skip_empty: bool,
            cur_line: &mut Vec<Option<usize>>,
            out: &mut Vec<Vec<Option<usize>>>,
        ) {
            let k = miss_flags.len();
            if depth == k {
                out.push(cur_line.clone());
                cur_line.fill(None);
                return;
            }
            if skip_empty && rows.is_empty() {
                cur_line[depth] = Some(0);
                out.push(cur_line.clone());
                cur_line.fill(None);
                return;
            }
            let mut miss_rows = Vec::new();
            let mut obs_rows = Vec::new();
            for &ri in rows {
                if miss_flags[depth][ri] {
                    miss_rows.push(ri);
                } else {
                    obs_rows.push(ri);
                }
            }
            cur_line[depth] = Some(miss_rows.len());
            build_tree_rows(&miss_rows, depth + 1, miss_flags, skip_empty, cur_line, out);
            cur_line[depth] = Some(obs_rows.len());
            build_tree_rows(&obs_rows, depth + 1, miss_flags, skip_empty, cur_line, out);
        }

        if is_sum {
            let mut gen_spec: Option<(String, bool)> = None;
            let mut show_all = false;
            let mut show_zeros = false;
            for opt in split_option_tokens(options) {
                let low = opt.to_ascii_lowercase();
                if let Some(inner) = parse_paren_option(
                    &opt,
                    &["generate", "gen", "gene", "gener", "genera", "generat"],
                ) {
                    let (stub_part, gopts) = split_comma(&inner);
                    let stub = stub_part.trim().to_string();
                    if stub.is_empty() {
                        return Err(crate::errors::rc_err(198, "generate() requires a stub"));
                    }
                    let mut g_exok = false;
                    if !gopts.trim().is_empty() {
                        for gopt in split_option_tokens(gopts) {
                            if gopt.eq_ignore_ascii_case("exok") {
                                g_exok = true;
                            } else {
                                return Err(crate::errors::rc_err(
                                    198,
                                    format!("option {gopt} not allowed in generate()"),
                                ));
                            }
                        }
                    }
                    gen_spec = Some((stub, g_exok));
                } else if low == "all" {
                    show_all = true;
                } else if low == "showzeros" || low == "showzero" {
                    show_zeros = true;
                } else if low == "nopreserve" {
                    // accepted programmer option
                } else {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("option {opt} not allowed"),
                    ));
                }
            }

            struct LastSumStats {
                n_dot: usize,
                n_ext: usize,
                n_obs: usize,
                k_uniq: Option<usize>,
                min_v: Option<f64>,
                max_v: Option<f64>,
                vartype: &'static str,
            }

            let mut to_add: Vec<(String, String, Vec<Cell>)> = Vec::new();
            let mut last_stats: Option<LastSumStats> = None;
            {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
                let cols: Vec<usize> = if varlist_str.trim().is_empty() {
                    (0..dataset.variables.len()).collect()
                } else {
                    expand_varlist_columns(dataset, varlist_str.trim())?
                };
                let mask = self.selected_mask(dataset, &qualifiers)?;
                let mut printed_hdr = false;
                for col in cols {
                    let vmeta = &dataset.variables[col];
                    let is_str = is_string_type(vmeta.storage_type);
                    if is_str && !show_all {
                        continue;
                    }
                    let mut n_dot = 0usize;
                    let mut n_ext = 0usize;
                    let mut n_obs = 0usize;
                    let mut uniq_num: std::collections::HashSet<u64> =
                        std::collections::HashSet::new();
                    let mut uniq_str: std::collections::HashSet<&str> =
                        std::collections::HashSet::new();
                    let mut min_v = f64::INFINITY;
                    let mut max_v = f64::NEG_INFINITY;
                    let gen_exok = gen_spec.as_ref().map(|&(_, ex)| ex).unwrap_or(false);
                    let mut ind_vals: Vec<Cell> = if gen_spec.is_some() && !is_str {
                        Vec::with_capacity(dataset.row_count())
                    } else {
                        Vec::new()
                    };
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            if gen_spec.is_some() && !is_str {
                                ind_vals.push(Cell::Missing);
                            }
                            continue;
                        }
                        match &dataset.rows[r][col] {
                            Cell::Missing => {
                                n_dot += 1;
                                if gen_spec.is_some() && !is_str {
                                    ind_vals.push(Cell::Number(1.0));
                                }
                            }
                            Cell::ExtendedMissing(_) => {
                                n_ext += 1;
                                if gen_spec.is_some() && !is_str {
                                    ind_vals.push(Cell::Number(if gen_exok { 0.0 } else { 1.0 }));
                                }
                            }
                            Cell::Number(v) => {
                                n_obs += 1;
                                if uniq_num.len() <= 500 {
                                    let bits = if *v == 0.0 {
                                        0.0_f64.to_bits()
                                    } else {
                                        v.to_bits()
                                    };
                                    uniq_num.insert(bits);
                                }
                                if *v < min_v {
                                    min_v = *v;
                                }
                                if *v > max_v {
                                    max_v = *v;
                                }
                                if gen_spec.is_some() && !is_str {
                                    ind_vals.push(Cell::Number(0.0));
                                }
                            }
                            Cell::String(s) => {
                                if s.is_empty() {
                                    n_dot += 1;
                                } else {
                                    n_obs += 1;
                                    if uniq_str.len() <= 500 {
                                        uniq_str.insert(s.as_str());
                                    }
                                }
                            }
                        }
                    }
                    let include = if show_all { true } else { n_dot + n_ext > 0 };
                    if !include {
                        continue;
                    }
                    let uniq_len = if is_str { uniq_str.len() } else { uniq_num.len() };
                    let k_uniq = if uniq_len > 500 { None } else { Some(uniq_len) };
                    last_stats = Some(LastSumStats {
                        n_dot,
                        n_ext,
                        n_obs,
                        k_uniq,
                        min_v: if !is_str && min_v.is_finite() {
                            Some(min_v)
                        } else {
                            None
                        },
                        max_v: if !is_str && max_v.is_finite() {
                            Some(max_v)
                        } else {
                            None
                        },
                        vartype: if is_str { "string" } else { "numeric" },
                    });
                    if !quiet {
                        if !printed_hdr {
                            println!(
                                "                                                               Obs<."
                            );
                            println!(
                                "                                                +------------------------------"
                            );
                            println!(
                                "               |                                | Unique"
                            );
                            println!(
                                "      Variable |     Obs=.     Obs>.     Obs<.  | values        Min         Max"
                            );
                            println!(
                                "  -------------+--------------------------------+------------------------------"
                            );
                            printed_hdr = true;
                        }
                        let vname = &vmeta.name;
                        let dot_str = if n_dot > 0 || show_zeros {
                            n_dot.to_string()
                        } else {
                            String::new()
                        };
                        let ext_str = if !is_str && (n_ext > 0 || show_zeros) {
                            n_ext.to_string()
                        } else {
                            String::new()
                        };
                        let obs_str = if n_obs > 0 || show_zeros {
                            n_obs.to_string()
                        } else {
                            String::new()
                        };
                        let u_str = match k_uniq {
                            Some(u) => u.to_string(),
                            None => ">500".to_string(),
                        };
                        let min_str = if is_str {
                            String::new()
                        } else if min_v.is_finite() {
                            coef_table::fmt_g(min_v, 9)
                        } else {
                            ".".to_string()
                        };
                        let max_str = if is_str {
                            String::new()
                        } else if max_v.is_finite() {
                            coef_table::fmt_g(max_v, 9)
                        } else {
                            ".".to_string()
                        };
                        println!(
                            "  {:>12}   {:>9} {:>9} {:>9}    {:>6} {:>10} {:>11}",
                            vname, dot_str, ext_str, obs_str, u_str, min_str, max_str,
                        );
                    }
                    if let Some((ref pfx, g_exok)) = gen_spec {
                        if !is_str {
                            let vname = &vmeta.name;
                            let mut new_name = format!("{pfx}{vname}");
                            if new_name.len() > 32 {
                                new_name.truncate(32);
                            }
                            let lbl = if g_exok {
                                format!("({vname}==.)")
                            } else {
                                format!("({vname}>=.)")
                            };
                            to_add.push((new_name, lbl, ind_vals));
                        }
                    }
                }
                if !quiet && !printed_hdr {
                    println!("(all observations complete)");
                }
            }
            self.r_results.clear();
            if let Some(st) = last_stats {
                self.r_results
                    .insert("N_eq_dot".to_string(), Cell::Number(st.n_dot as f64));
                self.r_results
                    .insert("N_gt_dot".to_string(), Cell::Number(st.n_ext as f64));
                self.r_results
                    .insert("N_lt_dot".to_string(), Cell::Number(st.n_obs as f64));
                self.r_results.insert(
                    "K_uniq".to_string(),
                    match st.k_uniq {
                        Some(u) => Cell::Number(u as f64),
                        None => Cell::Missing,
                    },
                );
                self.r_results.insert(
                    "min".to_string(),
                    match st.min_v {
                        Some(v) => Cell::Number(v),
                        None => Cell::Missing,
                    },
                );
                self.r_results.insert(
                    "max".to_string(),
                    match st.max_v {
                        Some(v) => Cell::Number(v),
                        None => Cell::Missing,
                    },
                );
                self.r_results
                    .insert("vartype".to_string(), Cell::String(st.vartype.to_string()));
            } else {
                self.r_results.insert("N_eq_dot".to_string(), Cell::Missing);
                self.r_results.insert("N_gt_dot".to_string(), Cell::Missing);
                self.r_results.insert("N_lt_dot".to_string(), Cell::Missing);
                self.r_results.insert("K_uniq".to_string(), Cell::Missing);
                self.r_results.insert("min".to_string(), Cell::Missing);
                self.r_results.insert("max".to_string(), Cell::Missing);
                self.r_results
                    .insert("vartype".to_string(), Cell::String("none".to_string()));
            }
            if !to_add.is_empty() {
                let ds = self
                    .dataset
                    .as_mut()
                    .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
                for (nm, lbl, vals) in to_add {
                    ds.add_variable(nm.clone(), VariableType::Byte, vals)?;
                    if let Ok(c) = ds.column_index(&nm) {
                        ds.variables[c].label = lbl;
                        ds.variables[c].format = "%8.0g".to_string();
                    }
                }
            }
            return Ok(());
        }

        if is_pat {
            let mut asis = false;
            let mut frequency = false;
            let mut exok = false;
            let mut replace = false;
            let mut clear = false;
            let mut bypatterns = false;
            for opt in split_option_tokens(options) {
                let low = opt.to_ascii_lowercase();
                if low == "asis" {
                    asis = true;
                } else if low.len() >= 4 && "frequency".starts_with(&low) {
                    frequency = true;
                } else if low == "exok" {
                    exok = true;
                } else if low.len() >= 3 && "replace".starts_with(&low) {
                    replace = true;
                } else if low == "clear" {
                    clear = true;
                } else if low.len() >= 5 && "bypatterns".starts_with(&low) {
                    bypatterns = true;
                } else if low == "nopreserve" {
                    // accepted programmer option
                } else {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("option {opt} not allowed"),
                    ));
                }
            }
            if replace && !clear {
                return Err(crate::errors::rc_err(4, "no; data in memory would be lost"));
            }

            let (n_total, n_complete, var_names, patterns, replace_ds) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
                let cols: Vec<usize> = if varlist_str.trim().is_empty() {
                    (0..dataset.variables.len()).collect()
                } else {
                    expand_varlist_columns(dataset, varlist_str.trim())?
                };
                let numeric_cols: Vec<usize> = cols
                    .into_iter()
                    .filter(|&c| !is_string_type(dataset.variables[c].storage_type))
                    .collect();
                let mask = self.selected_mask(dataset, &qualifiers)?;
                let sel_rows: Vec<usize> = mask
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &s)| if s { Some(r) } else { None })
                    .collect();
                let n_total = sel_rows.len();
                let mut n_complete = 0usize;
                for &r in &sel_rows {
                    if numeric_cols
                        .iter()
                        .all(|&c| !is_miss_cell(&dataset.rows[r][c], exok))
                    {
                        n_complete += 1;
                    }
                }
                let mut miss_info: Vec<(usize, usize, usize)> = Vec::new(); // (col, n_miss, orig_idx)
                for (idx, &c) in numeric_cols.iter().enumerate() {
                    let n_miss = sel_rows
                        .iter()
                        .filter(|&&r| is_miss_cell(&dataset.rows[r][c], exok))
                        .count();
                    if n_miss > 0 {
                        miss_info.push((c, n_miss, idx));
                    }
                }
                if !asis {
                    // Ascending by missing count, then original order
                    miss_info.sort_by(|a, b| a.1.cmp(&b.1).then(a.2.cmp(&b.2)));
                }
                let ordered_cols: Vec<usize> = miss_info.iter().map(|&(c, _, _)| c).collect();
                let var_names: Vec<String> = ordered_cols
                    .iter()
                    .map(|&c| dataset.variables[c].name.clone())
                    .collect();

                let mut pat_counts: std::collections::HashMap<Vec<u8>, usize> =
                    std::collections::HashMap::new();
                if !ordered_cols.is_empty() {
                    for &r in &sel_rows {
                        let pat: Vec<u8> = ordered_cols
                            .iter()
                            .map(|&c| {
                                if is_miss_cell(&dataset.rows[r][c], exok) {
                                    0
                                } else {
                                    1
                                }
                            })
                            .collect();
                        *pat_counts.entry(pat).or_insert(0) += 1;
                    }
                }
                let mut patterns: Vec<(Vec<u8>, usize)> = pat_counts.into_iter().collect();
                if bypatterns {
                    patterns.sort_by(|a, b| {
                        let miss_a = a.0.iter().filter(|&&x| x == 0).count();
                        let miss_b = b.0.iter().filter(|&&x| x == 0).count();
                        miss_a.cmp(&miss_b).then_with(|| b.0.cmp(&a.0))
                    });
                } else {
                    patterns.sort_by(|a, b| b.1.cmp(&a.1).then_with(|| b.0.cmp(&a.0)));
                }

                let replace_ds = if replace {
                    let max_freq = patterns.iter().map(|&(_, f)| f).max().unwrap_or(n_total);
                    let freq_type = if max_freq <= i32::MAX as usize {
                        VariableType::Long
                    } else {
                        VariableType::Double
                    };
                    let mut new_vars = Vec::with_capacity(1 + ordered_cols.len());
                    new_vars.push(VariableMeta {
                        name: "_freq".to_string(),
                        storage_type: freq_type,
                        format: crate::dataset::default_format(freq_type).to_string(),
                        label: String::new(),
                        value_label: String::new(),
                    });
                    for &c in &ordered_cols {
                        let orig = &dataset.variables[c];
                        new_vars.push(VariableMeta {
                            name: orig.name.clone(),
                            storage_type: VariableType::Byte,
                            format: if orig.format.is_empty() {
                                "%8.0g".to_string()
                            } else {
                                orig.format.clone()
                            },
                            label: orig.label.clone(),
                            value_label: orig.value_label.clone(),
                        });
                    }
                    let used_vl: std::collections::HashSet<&str> = new_vars
                        .iter()
                        .filter(|v| !v.value_label.is_empty())
                        .map(|v| v.value_label.as_str())
                        .collect();
                    let new_vls: Vec<_> = dataset
                        .value_labels
                        .iter()
                        .filter(|vl| used_vl.contains(vl.name()))
                        .cloned()
                        .collect();
                    let mut new_rows = Vec::with_capacity(patterns.len());
                    if patterns.is_empty() && n_total > 0 {
                        new_rows.push(vec![Cell::Number(n_total as f64)]);
                    } else {
                        for (pat, freq) in patterns.iter().rev() {
                            let mut row = Vec::with_capacity(1 + pat.len());
                            row.push(Cell::Number(*freq as f64));
                            for &bit in pat {
                                row.push(Cell::Number(bit as f64));
                            }
                            new_rows.push(row);
                        }
                    }
                    let n_obs = new_rows.len();
                    Some(Dataset {
                        release: Release::V118,
                        byte_order: ByteOrder::LittleEndian,
                        dataset_label: String::new(),
                        timestamp: None,
                        variables: new_vars,
                        rows: new_rows,
                        value_labels: new_vls,
                        characteristics: Vec::new(),
                        sort_order: (0..n_obs as u32).collect(),
                        sort_preserve_tags: Vec::new(),
                    })
                } else {
                    None
                };

                (n_total, n_complete, var_names, patterns, replace_ds)
            };

            let n_incomplete = n_total - n_complete;
            if !quiet {
                if var_names.is_empty() {
                    println!("  (all observations complete)");
                } else {
                    let k = var_names.len();
                    let col_w = if k < 10 { 3usize } else { 4usize };
                    let count_w = if frequency {
                        n_total.to_string().len().max(9)
                    } else {
                        9usize
                    };
                    println!("  Missing-value patterns");
                    println!("    (1 means complete)");
                    println!();
                    let pat_hdr_w = k * col_w;
                    println!(
                        "  {:>count_w$}   {:^pat_hdr_w$}",
                        "",
                        "Pattern"
                    );
                    let mut idx_hdr = format!(
                        "  {:>count_w$}  ",
                        if frequency { "Frequency" } else { "Percent" }
                    );
                    for i in 1..=k {
                        idx_hdr.push_str(&format!("{i:>col_w$}"));
                    }
                    println!("{idx_hdr}");
                    println!(
                        "  {}+{}",
                        "-".repeat(count_w + 1),
                        "-".repeat(pat_hdr_w + 1)
                    );
                    for (ri, (pat, freq)) in patterns.iter().enumerate() {
                        let label_cell = if frequency {
                            format!("{freq:>count_w$}")
                        } else if n_total == 0 {
                            format!("{:>count_w$}", "0")
                        } else {
                            let pct = ((*freq as f64) * 100.0 / (n_total as f64)).round() as usize;
                            let pct_str = if *freq > 0 && pct == 0 {
                                "<1".to_string()
                            } else {
                                pct.to_string()
                            };
                            if ri == 0 && !pct_str.starts_with('<') {
                                format!("{:>count_w$}", format!("{pct_str}%"))
                            } else {
                                format!("{:>width$} ", pct_str, width = count_w - 1)
                            }
                        };
                        let mut line = format!("  {label_cell}  ");
                        for &bit in pat {
                            line.push_str(&format!("{bit:>col_w$}"));
                        }
                        println!("{line}");
                        if ri == 0 && pat.iter().all(|&b| b == 1) && patterns.len() > 1 {
                            println!();
                        }
                    }
                    println!(
                        "  {}+{}",
                        "-".repeat(count_w + 1),
                        "-".repeat(pat_hdr_w + 1)
                    );
                    if frequency {
                        println!("  {:>count_w$}", n_total);
                    } else if n_total > 0 {
                        println!("  {:>count_w$}", "100%");
                    }
                    let mut legend = "  Variables are".to_string();
                    for (i, nm) in var_names.iter().enumerate() {
                        legend.push_str(&format!("  ({}) {nm}", i + 1));
                    }
                    println!("{legend}");
                }
            }

            if let Some(new_ds) = replace_ds {
                self.dataset = Some(new_ds);
                self.active_groups = None;
                if !quiet {
                    println!("(summary data now in memory)");
                }
            }

            self.r_results.clear();
            self.r_results
                .insert("N_complete".to_string(), Cell::Number(n_complete as f64));
            self.r_results.insert(
                "N_incomplete".to_string(),
                Cell::Number(n_incomplete as f64),
            );
            self.r_results
                .insert("K".to_string(), Cell::Number(patterns.len() as f64));
            self.r_results
                .insert("vars".to_string(), Cell::String(var_names.join(" ")));
            return Ok(());
        }

        if is_tree {
            let mut asis = false;
            let mut frequency = false;
            let mut exok = false;
            for opt in split_option_tokens(options) {
                let low = opt.to_ascii_lowercase();
                if low == "asis" {
                    asis = true;
                } else if low.len() >= 4 && "frequency".starts_with(&low) {
                    frequency = true;
                } else if low == "exok" {
                    exok = true;
                } else if low == "nopreserve" {
                    // accepted programmer option
                } else {
                    return Err(crate::errors::rc_err(
                        198,
                        format!("option {opt} not allowed"),
                    ));
                }
            }

            let (n_total, var_names, tree_rows) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
                let cols: Vec<usize> = if varlist_str.trim().is_empty() {
                    (0..dataset.variables.len()).collect()
                } else {
                    expand_varlist_columns(dataset, varlist_str.trim())?
                };
                let numeric_cols: Vec<usize> = cols
                    .into_iter()
                    .filter(|&c| !is_string_type(dataset.variables[c].storage_type))
                    .collect();
                let mask = self.selected_mask(dataset, &qualifiers)?;
                let sel_rows: Vec<usize> = mask
                    .iter()
                    .enumerate()
                    .filter_map(|(r, &s)| if s { Some(r) } else { None })
                    .collect();
                let n_total = sel_rows.len();
                let mut miss_info: Vec<(usize, usize, usize)> = Vec::new();
                for (idx, &c) in numeric_cols.iter().enumerate() {
                    let n_miss = sel_rows
                        .iter()
                        .filter(|&&r| is_miss_cell(&dataset.rows[r][c], exok))
                        .count();
                    if n_miss > 0 {
                        miss_info.push((c, n_miss, idx));
                    }
                }
                if !asis {
                    // Descending by missing count, then original order
                    miss_info.sort_by(|a, b| b.1.cmp(&a.1).then(a.2.cmp(&b.2)));
                }
                let ordered_cols: Vec<usize> = miss_info.iter().map(|&(c, _, _)| c).collect();
                let var_names: Vec<String> = ordered_cols
                    .iter()
                    .map(|&c| dataset.variables[c].name.clone())
                    .collect();
                let k = ordered_cols.len();
                let miss_flags: Vec<Vec<bool>> = ordered_cols
                    .iter()
                    .map(|&c| {
                        sel_rows
                            .iter()
                            .map(|&r| is_miss_cell(&dataset.rows[r][c], exok))
                            .collect()
                    })
                    .collect();
                let mut tree_rows: Vec<Vec<Option<usize>>> = Vec::new();
                if k > 0 {
                    let all_idx: Vec<usize> = (0..n_total).collect();
                    let mut cur_line = vec![None; k];
                    let skip_empty = k > 8;
                    build_tree_rows(&all_idx, 0, &miss_flags, skip_empty, &mut cur_line, &mut tree_rows);
                }
                (n_total, var_names, tree_rows)
            };

            if !quiet {
                if var_names.is_empty() {
                    println!("  (all observations complete)");
                } else {
                    let min_val_w = if frequency {
                        n_total.to_string().len().max(6)
                    } else {
                        6usize
                    };
                    let widths: Vec<usize> = var_names
                        .iter()
                        .map(|nm| nm.len().max(min_val_w) + 2)
                        .collect();
                    println!("  Nested pattern of missing values");
                    let mut hdr = "  ".to_string();
                    for (nm, &w) in var_names.iter().zip(&widths) {
                        hdr.push_str(&format!("{nm:>w$}"));
                    }
                    println!("{}", hdr.trim_end());
                    let total_w: usize = widths.iter().sum();
                    println!("  {}", "-".repeat(total_w));
                    for row in &tree_rows {
                        let mut line = "  ".to_string();
                        for (&cell, &w) in row.iter().zip(&widths) {
                            match cell {
                                None => line.push_str(&" ".repeat(w)),
                                Some(cnt) => {
                                    let s = if frequency {
                                        cnt.to_string()
                                    } else if n_total == 0 || cnt == 0 {
                                        "0".to_string()
                                    } else {
                                        let pct = ((cnt as f64) * 100.0 / (n_total as f64)).round()
                                            as usize;
                                        if pct == 0 {
                                            "<1".to_string()
                                        } else {
                                            pct.to_string()
                                        }
                                    };
                                    line.push_str(&format!("{s:>w$}"));
                                }
                            }
                        }
                        println!("{}", line.trim_end());
                    }
                    println!();
                    println!("  (number missing listed first)");
                }
            }

            self.r_results.clear();
            self.r_results
                .insert("vars".to_string(), Cell::String(var_names.join(" ")));
            return Ok(());
        }

        // is_nest: misstable nested
        let mut exok = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "exok" {
                exok = true;
            } else if low == "nopreserve" {
                // accepted programmer option
            } else {
                return Err(crate::errors::rc_err(
                    198,
                    format!("option {opt} not allowed"),
                ));
            }
        }

        let (var_names, stmts, stmts_wc) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| crate::errors::rc_err(3, "no data in memory"))?;
            let cols: Vec<usize> = if varlist_str.trim().is_empty() {
                (0..dataset.variables.len()).collect()
            } else {
                expand_varlist_columns(dataset, varlist_str.trim())?
            };
            let numeric_cols: Vec<usize> = cols
                .into_iter()
                .filter(|&c| !is_string_type(dataset.variables[c].storage_type))
                .collect();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let sel_rows: Vec<usize> = mask
                .iter()
                .enumerate()
                .filter_map(|(r, &s)| if s { Some(r) } else { None })
                .collect();
            let n_words = sel_rows.len().div_ceil(64);

            struct MissVarInfo {
                name: String,
                orig_idx: usize,
                cnt: usize,
                bits: Vec<u64>,
            }
            let mut mvars: Vec<MissVarInfo> = Vec::new();
            for (idx, &c) in numeric_cols.iter().enumerate() {
                let mut bits = vec![0u64; n_words];
                let mut cnt = 0usize;
                for (ri, &r) in sel_rows.iter().enumerate() {
                    if is_miss_cell(&dataset.rows[r][c], exok) {
                        bits[ri / 64] |= 1u64 << (ri % 64);
                        cnt += 1;
                    }
                }
                if cnt > 0 {
                    mvars.push(MissVarInfo {
                        name: dataset.variables[c].name.clone(),
                        orig_idx: idx,
                        cnt,
                        bits,
                    });
                }
            }
            let var_names: Vec<String> = mvars.iter().map(|v| v.name.clone()).collect();

            // Partition into equivalence classes with identical missingness bitsets
            struct EqClass {
                members: Vec<usize>, // indices into mvars, ordered by orig_idx descending
                cnt: usize,
                bits: Vec<u64>,
                first_orig: usize,
            }
            let mut classes: Vec<EqClass> = Vec::new();
            for (vi, mv) in mvars.iter().enumerate() {
                if let Some(cls) = classes
                    .iter_mut()
                    .find(|c| c.cnt == mv.cnt && c.bits == mv.bits)
                {
                    cls.members.push(vi);
                } else {
                    classes.push(EqClass {
                        members: vec![vi],
                        cnt: mv.cnt,
                        bits: mv.bits.clone(),
                        first_orig: mv.orig_idx,
                    });
                }
            }
            for cls in &mut classes {
                cls.members
                    .sort_by(|&a, &b| mvars[b].orig_idx.cmp(&mvars[a].orig_idx));
                cls.first_orig = mvars[cls.members[0]].orig_idx;
            }
            let m = classes.len();
            // Full strict-subset adjacency matrix
            let mut subset = vec![vec![false; m]; m];
            for i in 0..m {
                for j in 0..m {
                    if classes[i].cnt < classes[j].cnt
                        && classes[i]
                            .bits
                            .iter()
                            .zip(&classes[j].bits)
                            .all(|(&a, &b)| (a & b) == a)
                    {
                        subset[i][j] = true;
                    }
                }
            }
            // Transitive reduction (Hasse diagram)
            let mut out: Vec<Vec<usize>> = vec![Vec::new(); m];
            let mut indeg: Vec<usize> = vec![0; m];
            for i in 0..m {
                for j in 0..m {
                    if !subset[i][j] {
                        continue;
                    }
                    let has_mid = (0..m).any(|w| subset[i][w] && subset[w][j]);
                    if !has_mid {
                        out[i].push(j);
                        indeg[j] += 1;
                    }
                }
                out[i].sort_by(|&a, &b| {
                    classes[a]
                        .cnt
                        .cmp(&classes[b].cnt)
                        .then(classes[a].first_orig.cmp(&classes[b].first_orig))
                });
            }

            let mut sources: Vec<usize> = (0..m).filter(|&i| indeg[i] == 0).collect();
            sources.sort_by(|&a, &b| {
                (!out[a].is_empty())
                    .cmp(&(!out[b].is_empty()))
                    .reverse()
                    .then(classes[b].cnt.cmp(&classes[a].cnt))
                    .then(classes[a].first_orig.cmp(&classes[b].first_orig))
            });

            let fmt_class = |ci: usize, full: bool, with_counts: bool| -> String {
                let cls = &classes[ci];
                let slice = if full { &cls.members[..] } else { &cls.members[..1] };
                slice
                    .iter()
                    .map(|&vi| {
                        let mv = &mvars[vi];
                        if with_counts {
                            format!("{}({})", mv.name, mv.cnt)
                        } else {
                            mv.name.clone()
                        }
                    })
                    .collect::<Vec<_>>()
                    .join(" <-> ")
            };

            let mut visited_edge: std::collections::HashSet<(usize, usize)> =
                std::collections::HashSet::new();
            let mut expanded = vec![false; m];
            let mut stmts: Vec<String> = Vec::new();
            let mut stmts_wc: Vec<String> = Vec::new();

            let emit_chain = |start: usize,
                              out: &[Vec<usize>],
                              visited_edge: &mut std::collections::HashSet<(usize, usize)>,
                              expanded: &mut [bool],
                              stmts: &mut Vec<String>,
                              stmts_wc: &mut Vec<String>| {
                let mut parts: Vec<String> = Vec::new();
                let mut parts_wc: Vec<String> = Vec::new();
                let mut cur = start;
                let full_start = !expanded[cur];
                expanded[cur] = true;
                parts.push(fmt_class(cur, full_start, false));
                parts_wc.push(fmt_class(cur, full_start, true));
                loop {
                    let next_opt = out[cur]
                        .iter()
                        .copied()
                        .find(|&nxt| !visited_edge.contains(&(cur, nxt)));
                    let Some(nxt) = next_opt else {
                        break;
                    };
                    visited_edge.insert((cur, nxt));
                    let full_nxt = !expanded[nxt];
                    expanded[nxt] = true;
                    parts.push(fmt_class(nxt, full_nxt, false));
                    parts_wc.push(fmt_class(nxt, full_nxt, true));
                    cur = nxt;
                }
                stmts.push(parts.join(" -> "));
                stmts_wc.push(parts_wc.join(" -> "));
            };

            for s in sources {
                if out[s].is_empty() {
                    if !expanded[s] {
                        emit_chain(
                            s,
                            &out,
                            &mut visited_edge,
                            &mut expanded,
                            &mut stmts,
                            &mut stmts_wc,
                        );
                    }
                } else {
                    while out[s].iter().any(|&nxt| !visited_edge.contains(&(s, nxt))) {
                        emit_chain(
                            s,
                            &out,
                            &mut visited_edge,
                            &mut expanded,
                            &mut stmts,
                            &mut stmts_wc,
                        );
                    }
                }
            }
            // Cover any remaining unvisited edges originating from internal nodes
            for u in 0..m {
                while out[u].iter().any(|&nxt| !visited_edge.contains(&(u, nxt))) {
                    emit_chain(
                        u,
                        &out,
                        &mut visited_edge,
                        &mut expanded,
                        &mut stmts,
                        &mut stmts_wc,
                    );
                }
            }

            (var_names, stmts, stmts_wc)
        };

        if !quiet {
            if stmts_wc.is_empty() {
                println!("  (no missing values)");
            } else {
                for (i, s) in stmts_wc.iter().enumerate() {
                    println!("{:>6}.  {s}", i + 1);
                }
            }
        }

        self.r_results.clear();
        self.r_results
            .insert("K".to_string(), Cell::Number(stmts.len() as f64));
        for (i, s) in stmts.iter().enumerate() {
            self.r_results
                .insert(format!("stmt{}", i + 1), Cell::String(s.clone()));
        }
        if let Some(s1wc) = stmts_wc.first() {
            self.r_results
                .insert("stmt1wc".to_string(), Cell::String(s1wc.clone()));
        }
        self.r_results
            .insert("vars".to_string(), Cell::String(var_names.join(" ")));
        Ok(())
    }

    pub(super) fn exec_ranksum(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("porder") {
                // accepted
            } else {
                return Err(format!("ranksum option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "ranksum requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();
        let (obs_pairs, g1_val, g1_label, g2_label) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcol = ds.column_index(vname)?;
            let gcol = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs: Vec<(f64, f64)> = Vec::new();
            let mut gvals: Vec<f64> = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let (Some(xv), Some(gv)) = (row[vcol].as_number(), row[gcol].as_number()) {
                    pairs.push((xv, gv));
                    if !gvals.iter().any(|&v| (v - gv).abs() < 1e-9) {
                        gvals.push(gv);
                    }
                }
            }
            gvals.sort_by(|a, b| a.total_cmp(b));
            if gvals.len() != 2 {
                return Err(format!("ranksum requires exactly 2 groups in {gvar}, found {}", gvals.len()));
            }
            let r1 = format_stata_number(gvals[0]);
            let r2 = format_stata_number(gvals[1]);
            let l1 = super::coef_table::lookup_value_label(Some(ds), &gvar, &r1).unwrap_or(r1);
            let l2 = super::coef_table::lookup_value_label(Some(ds), &gvar, &r2).unwrap_or(r2);
            (pairs, gvals[0], l1, l2)
        };
        let n = obs_pairs.len();
        let mut sorted: Vec<(f64, bool)> = obs_pairs
            .iter()
            .map(|&(x, g)| (x, (g - g1_val).abs() < 1e-9))
            .collect();
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

        // Assign average midranks 1..=N
        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (sorted[j].0 - sorted[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_rank;
            }
            i = j;
        }
        let n1 = sorted.iter().filter(|&&(_, is_g1)| is_g1).count();
        let n2 = n - n1;
        let sum_obs: f64 = sorted
            .iter()
            .zip(&ranks)
            .filter(|&(&(_, is_g1), _)| is_g1)
            .map(|(_, &r)| r)
            .sum();
        let sum_obs2 = (n as f64) * ((n + 1) as f64) / 2.0 - sum_obs;
        let sum_exp = (n1 as f64) * ((n + 1) as f64) / 2.0;
        let sum_exp2 = (n2 as f64) * ((n + 1) as f64) / 2.0;
        let sum_comb = (n as f64) * ((n + 1) as f64) / 2.0;
        let unadj_var = ((n1 * n2) as f64) * ((n + 1) as f64) / 12.0;
        let mean_r = ((n + 1) as f64) / 2.0;
        let s2_r: f64 = ranks.iter().map(|&r| (r - mean_r).powi(2)).sum();
        let var_a = ((n1 * n2) as f64) * s2_r / ((n * (n - 1)) as f64);
        let tie_adj = var_a - unadj_var;
        let z = if var_a > 0.0 {
            (sum_obs - sum_exp) / var_a.sqrt()
        } else {
            0.0
        };
        let p_two = 2.0 * normal_cdf(-z.abs());
        let p_l = normal_cdf(z);
        let p_u = normal_cdf(-z);

        // Exact permutation p-value via DP on doubled midranks when sample size is modest
        // Stata computes two-sided exact p as min(1, 2 * min(p_l_exact, p_u_exact))
        let (p_exact, p_l_exact, p_u_exact) = if n <= 32 {
            let max_sum2: usize = n * (n + 1);
            let mut dp = vec![vec![0.0_f64; max_sum2 + 1]; n1 + 1];
            dp[0][0] = 1.0;
            for &r in &ranks {
                let r2 = (2.0 * r).round() as usize;
                for k in (1..=n1).rev() {
                    for s in r2..=max_sum2 {
                        dp[k][s] += dp[k - 1][s - r2];
                    }
                }
            }
            let total: f64 = dp[n1].iter().sum();
            let obs2 = (2.0 * sum_obs).round() as usize;
            let mut tail_l = 0.0;
            let mut tail_u = 0.0;
            for (s, &cnt) in dp[n1].iter().enumerate() {
                if cnt > 0.0 {
                    if s <= obs2 {
                        tail_l += cnt;
                    }
                    if s >= obs2 {
                        tail_u += cnt;
                    }
                }
            }
            if total > 0.0 {
                let pl = (tail_l / total).clamp(0.0, 1.0);
                let pu = (tail_u / total).clamp(0.0, 1.0);
                let pt = (2.0 * pl.min(pu)).clamp(0.0, 1.0);
                (Some(pt), Some(pl), Some(pu))
            } else {
                (None, None, None)
            }
        } else {
            (None, None, None)
        };

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n as f64));
        self.r_results.insert("N_1".to_string(), Cell::Number(n1 as f64));
        self.r_results.insert("N_2".to_string(), Cell::Number(n2 as f64));
        self.r_results.insert("group1".to_string(), Cell::Number(g1_val));
        self.r_results.insert("sum_obs".to_string(), Cell::Number(sum_obs));
        self.r_results.insert("sum_exp".to_string(), Cell::Number(sum_exp));
        self.r_results.insert("Var_a".to_string(), Cell::Number(var_a));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p_two));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        if let Some(pe) = p_exact {
            self.r_results.insert("p_exact".to_string(), Cell::Number(pe));
        }
        if let Some(ple) = p_l_exact {
            self.r_results.insert("p_l_exact".to_string(), Cell::Number(ple));
        }
        if let Some(pue) = p_u_exact {
            self.r_results.insert("p_u_exact".to_string(), Cell::Number(pue));
        }
        if !quiet {
            println!("Two-sample Wilcoxon rank-sum (Mann-Whitney) test");
            println!();
            println!("{gvar:>12}        Obs    Rank sum    Expected");
            println!("{}", "-".repeat(48));
            println!("{g1_label:>12}   {:>8}   {:>9}   {:>9}", n1, super::coef_table::fmt_g(sum_obs, 9), super::coef_table::fmt_g(sum_exp, 9));
            println!("{g2_label:>12}   {:>8}   {:>9}   {:>9}", n2, super::coef_table::fmt_g(sum_obs2, 9), super::coef_table::fmt_g(sum_exp2, 9));
            println!("{}", "-".repeat(48));
            println!("{:>12}   {:>8}   {:>9}   {:>9}", "Combined", n, super::coef_table::fmt_g(sum_comb, 9), super::coef_table::fmt_g(sum_comb, 9));
            println!();
            println!("Unadjusted variance   {unadj_var:>9.2}");
            println!("Adjustment for ties   {tie_adj:>9.2}");
            println!("                      ---------");
            println!("Adjusted variance     {var_a:>9.2}");
            println!();
            println!("H0: {vname}({gvar}=={g1_label}) = {vname}({gvar}=={g2_label})");
            println!("             z = {z:>6.3}");
            println!("    Prob > |z| = {p_two:>6.4}");
            if let Some(pe) = p_exact {
                println!("    Exact prob = {pe:>6.4}");
            }
        }
        Ok(())
    }

    pub(super) fn exec_kwallis(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("kwallis option is not implemented: {opt}"));
            }
        }
        let gvar = by_var.ok_or_else(|| "kwallis requires by(groupvar)".to_string())?;
        let (var_str, qualifiers) = split_qualifiers(main)?;
        let vname = var_str.trim();
        let obs_pairs: Vec<(f64, String)> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let vcol = ds.column_index(vname)?;
            let gcol = ds.column_index(&gvar)?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pairs = Vec::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                if let Some(xv) = row[vcol].as_number() {
                    if !row[gcol].is_missing() {
                        let gkey = match &row[gcol] {
                            Cell::Number(v) => format!("N:{v:.12}"),
                            Cell::String(s) => format!("S:{s}"),
                            _ => continue,
                        };
                        pairs.push((xv, gkey));
                    }
                }
            }
            pairs
        };
        let n = obs_pairs.len();
        if n < 2 {
            return Err("kwallis requires at least 2 observations".to_string());
        }
        let mut sorted = obs_pairs;
        sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

        // Assign average midranks 1..=N
        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (sorted[j].0 - sorted[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_rank = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_rank;
            }
            i = j;
        }

        let mut group_stats: std::collections::BTreeMap<String, (usize, f64)> =
            std::collections::BTreeMap::new();
        for ((_, gkey), &rk) in sorted.iter().zip(&ranks) {
            let entry = group_stats.entry(gkey.clone()).or_insert((0, 0.0));
            entry.0 += 1;
            entry.1 += rk;
        }
        let m = group_stats.len();
        if m < 2 {
            return Err("kwallis requires at least 2 groups".to_string());
        }
        let nf = n as f64;
        let sum_rj2_nj: f64 = group_stats
            .values()
            .map(|&(nj, rj)| (rj * rj) / (nj as f64))
            .sum();
        let chi2 = (12.0 / (nf * (nf + 1.0))) * sum_rj2_nj - 3.0 * (nf + 1.0);
        let c_term = nf * (nf + 1.0) * (nf + 1.0) / 4.0;
        let sum_r2: f64 = ranks.iter().map(|&r| r * r).sum();
        let s2 = (sum_r2 - c_term) / (nf - 1.0);
        let chi2_adj = if s2 > 0.0 {
            (sum_rj2_nj - c_term) / s2
        } else {
            chi2
        };
        let df = (m - 1) as f64;
        let p = chi2_sf(chi2.max(0.0), df);
        let p_adj = chi2_sf(chi2_adj.max(0.0), df);

        self.r_results.clear();
        self.r_results.insert("df".to_string(), Cell::Number(df));
        self.r_results.insert("chi2".to_string(), Cell::Number(chi2));
        self.r_results
            .insert("chi2_adj".to_string(), Cell::Number(chi2_adj));
        self.r_results.insert("p".to_string(), Cell::Number(p));
        self.r_results
            .insert("p_adj".to_string(), Cell::Number(p_adj));

        if !quiet {
            println!("Kruskal-Wallis equality-of-populations rank test");
            println!();
            println!("{:>12}     Obs   Rank sum", gvar);
            println!("--------------------------------");
            for (gkey, &(nj, rj)) in &group_stats {
                let disp = if let Some(s) = gkey.strip_prefix("N:") {
                    s.parse::<f64>()
                        .map(|v| coef_table::fmt_g(v, 9))
                        .unwrap_or_else(|_| s.to_string())
                } else {
                    gkey.clone()
                };
                println!("{disp:>12}   {:>5}   {:>8.2}", nj, rj);
            }
            println!();
            println!("chi2({}) = {:.3}", m - 1, chi2);
            println!("    Prob = {:.4}", p);
            println!();
            println!("chi2({}) with ties = {:.3}", m - 1, chi2_adj);
            println!("    Prob = {:.4}", p_adj);
        }
        Ok(())
    }

    pub(super) fn exec_signrank(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _) = split_comma(rest);
        let (expr_part, qualifiers) = split_qualifiers(main)?;
        let Some(eq_pos) = find_top_level_char(&expr_part, '=') else {
            return Err("signrank requires 'varname = exp'".to_string());
        };
        let lhs = expr_part[..eq_pos].trim();
        let rhs = expr_part[eq_pos + 1..].trim();
        let diffs: Vec<f64> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut ds_vec = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(ds, r);
                if let (Ok(lv), Ok(rv)) = (evaluate(lhs, &env), evaluate(rhs, &env)) {
                    if let (Some(a), Some(b)) = (lv.as_number(), rv.as_number()) {
                        ds_vec.push(a - b);
                    }
                }
            }
            ds_vec
        };
        let n = diffs.len();
        if n == 0 {
            return Err("no observations".to_string());
        }
        let mut abs_signed: Vec<(f64, i8)> = diffs
            .iter()
            .map(|&d| {
                if d > 0.0 {
                    (d, 1)
                } else if d < 0.0 {
                    (-d, -1)
                } else {
                    (0.0, 0)
                }
            })
            .collect();
        abs_signed.sort_by(|a, b| a.0.total_cmp(&b.0));

        let mut ranks = vec![0.0; n];
        let mut i = 0usize;
        while i < n {
            let mut j = i + 1;
            while j < n && (abs_signed[j].0 - abs_signed[i].0).abs() == 0.0 {
                j += 1;
            }
            let avg_r = 0.5 * ((i + 1) as f64 + (j as f64));
            for rank in ranks.iter_mut().take(j).skip(i) {
                *rank = avg_r;
            }
            i = j;
        }
        let mut n_pos = 0usize;
        let mut n_neg = 0usize;
        let mut n_tie = 0usize;
        let mut sum_pos = 0.0;
        let mut sum_neg = 0.0;
        let mut sum_zero = 0.0;
        let mut var_a = 0.0;
        for (&(_, sgn), &r) in abs_signed.iter().zip(&ranks) {
            match sgn {
                1 => {
                    n_pos += 1;
                    sum_pos += r;
                    var_a += 0.25 * r * r;
                }
                -1 => {
                    n_neg += 1;
                    sum_neg += r;
                    var_a += 0.25 * r * r;
                }
                _ => {
                    n_tie += 1;
                    sum_zero += r;
                }
            }
        }
        let n_all = n_pos + n_neg + n_tie;
        let nf = n_all as f64;
        let sum_all = sum_pos + sum_neg + sum_zero;
        let exp_pos_neg = 0.5 * (sum_all - sum_zero);
        let unadj_var = nf * (nf + 1.0) * (2.0 * nf + 1.0) / 24.0;
        let zero_adj = -(n_tie as f64) * ((n_tie as f64) + 1.0) * (2.0 * (n_tie as f64) + 1.0) / 24.0;
        let tie_adj = var_a - unadj_var - zero_adj;
        let z = if var_a > 0.0 {
            (sum_pos - sum_neg) / (2.0 * var_a.sqrt())
        } else {
            0.0
        };
        let p_val = 2.0 * (1.0 - normal_cdf(z.abs()));
        let p_exact = if n_all <= 20 {
            let nz_ranks: Vec<f64> = abs_signed
                .iter()
                .zip(&ranks)
                .filter(|((_, sgn), _)| *sgn != 0)
                .map(|(_, &r)| r)
                .collect();
            let k_nz = nz_ranks.len();
            let total_r: f64 = nz_ranks.iter().sum();
            let obs_diff = (sum_pos - sum_neg).abs();
            let total_subsets = 1usize << k_nz;
            let mut count = 0usize;
            for mask in 0..total_subsets {
                let mut sp = 0.0;
                for (bit, &rk) in nz_ranks.iter().enumerate() {
                    if (mask & (1usize << bit)) != 0 {
                        sp += rk;
                    }
                }
                let diff = (2.0 * sp - total_r).abs();
                if diff + 1e-9 >= obs_diff {
                    count += 1;
                }
            }
            Some((count as f64) / (total_subsets as f64))
        } else {
            None
        };
        let p_l = normal_cdf(z);
        let p_u = 1.0 - p_l;
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(nf));
        self.r_results.insert("N_pos".to_string(), Cell::Number(n_pos as f64));
        self.r_results.insert("N_neg".to_string(), Cell::Number(n_neg as f64));
        self.r_results.insert("N_tie".to_string(), Cell::Number(n_tie as f64));
        self.r_results.insert("sum_pos".to_string(), Cell::Number(sum_pos));
        self.r_results.insert("sum_neg".to_string(), Cell::Number(sum_neg));
        self.r_results.insert("Var_a".to_string(), Cell::Number(var_a));
        self.r_results.insert("z".to_string(), Cell::Number(z));
        self.r_results.insert("p".to_string(), Cell::Number(p_val));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
        if let Some(pe) = p_exact {
            self.r_results.insert("p_exact".to_string(), Cell::Number(pe));
        }
        if !quiet {
            println!("Wilcoxon signed-rank test");
            println!();
            println!("        Sign        Obs   Sum ranks    Expected");
            println!("-----------------------------------------------");
            println!("    Positive   {:>8}  {:>10}  {:>10}", n_pos, coef_table::fmt_g(sum_pos, 9), coef_table::fmt_g(exp_pos_neg, 9));
            println!("    Negative   {:>8}  {:>10}  {:>10}", n_neg, coef_table::fmt_g(sum_neg, 9), coef_table::fmt_g(exp_pos_neg, 9));
            println!("        Zero   {:>8}  {:>10}  {:>10}", n_tie, coef_table::fmt_g(sum_zero, 9), coef_table::fmt_g(sum_zero, 9));
            println!("-----------------------------------------------");
            println!("         All   {:>8}  {:>10}  {:>10}", n_all, coef_table::fmt_g(sum_all, 9), coef_table::fmt_g(sum_all, 9));
            println!();
            println!("Unadjusted variance   {:>10.2}", unadj_var);
            println!("Adjustment for ties   {:>10.2}", tie_adj);
            println!("Adjustment for zeros  {:>10.2}", zero_adj);
            println!("                      ----------");
            println!("Adjusted variance     {:>10.2}", var_a);
            println!();
            println!("H0: {lhs} = {rhs}");
            println!("    z = {z:>7.3}");
            println!("Prob > |z| = {p_val:.4}");
            if let Some(pe) = p_exact {
                println!("Exact prob = {pe:.4}");
            }
        }
        Ok(())
    }

    /// `[R] signrank` sign test of matched pairs (`signtest varname = exp`).
    pub(super) fn exec_signtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        if !options.trim().is_empty() {
            return Err(crate::errors::rc_err(198, format!("signtest option is not allowed: {}", options.trim())));
        }
        let (expr_part, qualifiers) = split_qualifiers(main)?;
        let Some(eq_pos) = find_top_level_char(&expr_part, '=') else {
            return Err(crate::errors::rc_err(198, "signtest requires 'varname = exp'"));
        };
        let lhs = expr_part[..eq_pos].trim();
        let rhs = expr_part[eq_pos + 1..].trim();
        let (n_pos, n_neg, n_tie) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut pos = 0usize;
            let mut neg = 0usize;
            let mut tie = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let env = self.row_env(ds, r);
                if let (Ok(lv), Ok(rv)) = (evaluate(lhs, &env), evaluate(rhs, &env)) {
                    if let (Some(a), Some(b)) = (lv.as_number(), rv.as_number()) {
                        let d = a - b;
                        if d > 0.0 {
                            pos += 1;
                        } else if d < 0.0 {
                            neg += 1;
                        } else {
                            tie += 1;
                        }
                    }
                }
            }
            (pos, neg, tie)
        };
        let n_all = n_pos + n_neg + n_tie;
        if n_all == 0 {
            return Err(crate::errors::rc_err(2000, "no observations"));
        }
        let n_nz = n_pos + n_neg;
        let binom_sf_half = |k: usize, n: usize| -> f64 {
            if k == 0 {
                1.0
            } else if k > n {
                0.0
            } else {
                crate::regression::reg_incomplete_beta(0.5, k as f64, (n - k + 1) as f64)
            }
        };
        let p_u = binom_sf_half(n_pos, n_nz);
        let p_l = binom_sf_half(n_neg, n_nz);
        let max_k = n_pos.max(n_neg);
        let p_two = (2.0 * binom_sf_half(max_k, n_nz)).min(1.0);
        let exp_pn = 0.5 * (n_nz as f64);

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(n_all as f64));
        self.r_results.insert("N_pos".to_string(), Cell::Number(n_pos as f64));
        self.r_results.insert("N_neg".to_string(), Cell::Number(n_neg as f64));
        self.r_results.insert("N_tie".to_string(), Cell::Number(n_tie as f64));
        self.r_results.insert("p".to_string(), Cell::Number(p_two));
        self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
        self.r_results.insert("p_u".to_string(), Cell::Number(p_u));

        if !quiet {
            println!("Sign test");
            println!();
            println!("        Sign     Observed     Expected");
            println!("--------------------------------------");
            println!("    Positive   {:>10}   {:>10}", n_pos, coef_table::fmt_g(exp_pn, 9));
            println!("    Negative   {:>10}   {:>10}", n_neg, coef_table::fmt_g(exp_pn, 9));
            println!("        Zero   {:>10}   {:>10}", n_tie, n_tie);
            println!("--------------------------------------");
            println!("         All   {:>10}   {:>10}", n_all, n_all);
            println!();
            println!("One-sided tests:");
            println!("  H0: median of {lhs} - {rhs} = 0 vs.");
            println!("  Ha: median of {lhs} - {rhs} > 0");
            println!("      Pr(#positive >= {n_pos}) =");
            println!("         Binomial(n = {n_nz}, x >= {n_pos}, p = 0.5) = {p_u:.4}");
            println!("  H0: median of {lhs} - {rhs} = 0 vs.");
            println!("  Ha: median of {lhs} - {rhs} < 0");
            println!("      Pr(#negative >= {n_neg}) =");
            println!("         Binomial(n = {n_nz}, x >= {n_neg}, p = 0.5) = {p_l:.4}");
            println!("Two-sided test:");
            println!("  H0: median of {lhs} - {rhs} = 0 vs.");
            println!("  Ha: median of {lhs} - {rhs} != 0");
            println!("      Pr(#positive >= {max_k} or #negative >= {max_k}) =");
            println!("         min(1, 2*Binomial(n = {n_nz}, x >= {max_k}, p = 0.5)) = {p_two:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_oneway(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (main_nw, weight_clause) = split_weight_clause(main)?;
        let weight_kind = weight_clause.as_ref().map(|(k, _)| *k);
        if let Some(k) = weight_kind {
            if k != WeightKind::AWeight && k != WeightKind::FWeight {
                return Err("oneway allows aweights and fweights only".to_string());
            }
        }
        let mut bonferroni = false;
        let mut scheffe = false;
        let mut sidak = false;
        let mut tabulate = false;
        let mut noanova = false;
        let mut show_means = true;
        let mut show_std = true;
        let mut show_freq = true;
        let mut show_obs = weight_kind.is_some();
        let mut nolabel = false;
        let mut wrap = false;
        let mut treat_missing = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            let is_abbr = |full: &str, min_len: usize| {
                low.len() >= min_len && full.starts_with(&low)
            };
            if is_abbr("bonferroni", 3) {
                bonferroni = true;
            } else if is_abbr("scheffe", 3) {
                scheffe = true;
            } else if is_abbr("sidak", 3) {
                sidak = true;
            } else if is_abbr("tabulate", 3) {
                tabulate = true;
            } else if is_abbr("noanova", 4) {
                noanova = true;
            } else if is_abbr("means", 3) {
                show_means = true;
            } else if is_abbr("nomeans", 5) {
                show_means = false;
            } else if is_abbr("standard", 3) {
                show_std = true;
            } else if is_abbr("nostandard", 5) {
                show_std = false;
            } else if is_abbr("freq", 3) {
                show_freq = true;
            } else if is_abbr("nofreq", 5) {
                show_freq = false;
            } else if low == "obs" {
                show_obs = true;
            } else if low == "noobs" {
                show_obs = false;
            } else if is_abbr("nolabel", 5) {
                nolabel = true;
            } else if is_abbr("wrap", 3) {
                wrap = true;
            } else if is_abbr("missing", 3) {
                treat_missing = true;
            } else {
                return Err(format!("option {opt} not allowed"));
            }
        }
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let vars = split_names(&varlist_str);
        if vars.len() != 2 {
            return Err("oneway requires exactly 2 variables: response groupvar".to_string());
        }
        #[derive(Clone, PartialEq, Eq, PartialOrd, Ord)]
        enum GroupKey {
            Num(i64),
            NumOther(String),
            Missing,
            Str(String),
        }
        let (y_title, g_title, y_fmt, groups_data): (
            String,
            String,
            String,
            Vec<(String, Vec<(f64, f64)>)>,
        ) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let ycol = ds.column_index(&vars[0])?;
            let gcol = ds.column_index(&vars[1])?;
            let wcol = match &weight_clause {
                Some((_, wv)) => Some(ds.column_index(wv)?),
                None => None,
            };
            let gname = ds.variables[gcol].name.clone();
            let y_title = if ds.variables[ycol].label.trim().is_empty() {
                ds.variables[ycol].name.clone()
            } else {
                ds.variables[ycol].label.trim().to_string()
            };
            let g_title = if ds.variables[gcol].label.trim().is_empty() {
                gname.clone()
            } else {
                ds.variables[gcol].label.trim().to_string()
            };
            let y_fmt = ds.variables[ycol].format.clone();
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut gmap: std::collections::BTreeMap<GroupKey, (String, Vec<(f64, f64)>)> =
                std::collections::BTreeMap::new();
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                let Some(yv) = row[ycol].as_number() else {
                    continue;
                };
                let wv = match wcol {
                    Some(wc) => match row[wc].as_number() {
                        Some(w) if w > 0.0 => {
                            if weight_kind == Some(WeightKind::FWeight) && (w - w.round()).abs() > 1e-9 {
                                return Err("may not use noninteger frequency weights".to_string());
                            }
                            w
                        }
                        _ => continue,
                    },
                    None => 1.0,
                };
                let (key, lbl) = match &row[gcol] {
                    Cell::Number(v) => {
                        let disp = coef_table::fmt_g(*v, 9);
                        let l = if nolabel {
                            disp.clone()
                        } else {
                            coef_table::lookup_value_label(Some(ds), &gname, &disp)
                                .unwrap_or_else(|| disp.clone())
                        };
                        let k = if v.is_finite() {
                            GroupKey::Num((*v * 1e6).round() as i64)
                        } else {
                            GroupKey::NumOther(disp)
                        };
                        (k, l)
                    }
                    Cell::String(s) => {
                        if s.is_empty() && !treat_missing {
                            continue;
                        }
                        (GroupKey::Str(s.clone()), s.clone())
                    }
                    _ => {
                        if !treat_missing {
                            continue;
                        }
                        (GroupKey::Missing, ".".to_string())
                    }
                };
                gmap.entry(key).or_insert_with(|| (lbl, Vec::new())).1.push((yv, wv));
            }
            (
                y_title,
                g_title,
                y_fmt,
                gmap.into_values().collect(),
            )
        };

        let k = groups_data.len();
        let total_obs: usize = groups_data.iter().map(|(_, g)| g.len()).sum();
        if k < 2 || total_obs <= k {
            return Err("oneway: insufficient groups or observations".to_string());
        }
        let sum_raw_w: f64 = groups_data
            .iter()
            .flat_map(|(_, g)| g.iter().map(|&(_, w)| w))
            .sum();
        let is_aweight = weight_kind == Some(WeightKind::AWeight);
        let is_fweight = weight_kind == Some(WeightKind::FWeight);
        let w_scale = if is_aweight {
            (total_obs as f64) / sum_raw_w
        } else {
            1.0
        };
        let w_total = sum_raw_w * w_scale;
        if w_total <= k as f64 {
            return Err("oneway: insufficient weighted observations".to_string());
        }
        let grand_mean: f64 = groups_data
            .iter()
            .flat_map(|(_, g)| g.iter().map(|&(y, w)| w * y))
            .sum::<f64>()
            / sum_raw_w;

        let mut ss_b = 0.0;
        let mut ss_w = 0.0;
        let mut sum_df_ln_s2 = 0.0;
        let mut sum_inv_df = 0.0;
        let mut bart_valid = true;
        let mut grp_stats: Vec<(String, f64, f64, f64, f64, usize)> = Vec::with_capacity(k);
        // (label, mean, sd, raw_w_sum, norm_w_sum, obs)
        for (lbl, grp) in &groups_data {
            let ng = grp.len();
            let raw_wg: f64 = grp.iter().map(|&(_, w)| w).sum();
            let norm_wg = raw_wg * w_scale;
            let gm = grp.iter().map(|&(y, w)| w * y).sum::<f64>() / raw_wg;
            let ssw_raw: f64 = grp.iter().map(|&(y, w)| w * (y - gm).powi(2)).sum();
            let ssw_g = ssw_raw * w_scale;
            ss_b += norm_wg * (gm - grand_mean).powi(2);
            ss_w += ssw_g;
            let sd_g = if is_aweight {
                if ng >= 2 {
                    (ssw_raw / (raw_wg * ((ng - 1) as f64 / ng as f64))).sqrt()
                } else {
                    0.0
                }
            } else if norm_wg > 1.0 {
                (ssw_g / (norm_wg - 1.0)).sqrt()
            } else {
                0.0
            };
            grp_stats.push((lbl.clone(), gm, sd_g, raw_wg, norm_wg, ng));
            let df_g = if is_fweight {
                norm_wg - 1.0
            } else {
                (ng as f64) - 1.0
            };
            if df_g >= 1.0 && ssw_g > 0.0 {
                sum_df_ln_s2 += df_g * (ssw_g / df_g).ln();
                sum_inv_df += 1.0 / df_g;
            } else {
                bart_valid = false;
            }
        }
        let ss_t = ss_b + ss_w;
        let df_m = (k - 1) as f64;
        let df_r = w_total - k as f64;
        let df_t = df_m + df_r;
        let ms_b = ss_b / df_m;
        let ms_w = ss_w / df_r;
        let ms_t = ss_t / df_t;
        let f_stat = if ms_w > 0.0 { ms_b / ms_w } else { f64::NAN };
        let p_val = if f_stat.is_finite() {
            f_sf(f_stat, df_m, df_r)
        } else {
            f64::NAN
        };
        let r_n = if is_fweight { w_total } else { total_obs as f64 };

        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(r_n));
        self.r_results.insert("df_m".to_string(), Cell::Number(df_m));
        self.r_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.r_results.insert("mss".to_string(), Cell::Number(ss_b));
        self.r_results.insert("rss".to_string(), Cell::Number(ss_w));
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        let mut chi2_bart_opt: Option<f64> = None;
        if bart_valid && ms_w > 0.0 {
            let num = df_r * ms_w.ln() - sum_df_ln_s2;
            let den = 1.0 + (sum_inv_df - 1.0 / df_r) / (3.0 * df_m);
            let chi2_bart = (num / den).max(0.0);
            self.r_results.insert("chi2bart".to_string(), Cell::Number(chi2_bart));
            self.r_results.insert("df_bart".to_string(), Cell::Number(df_m));
            chi2_bart_opt = Some(chi2_bart);
        }
        self.r_matrices.clear();
        self.r_matrices.insert(
            "ANOVA".to_string(),
            StataMatrix {
                rows: 3,
                cols: 5,
                data: vec![
                    ss_b, df_m, ms_b, f_stat, p_val,
                    ss_w, df_r, ms_w, f64::NAN, f64::NAN,
                    ss_t, df_t, ms_t, f64::NAN, f64::NAN,
                ],
                row_names: vec![
                    "Between".to_string(),
                    "Within".to_string(),
                    "Total".to_string(),
                ],
                col_names: vec![
                    "SS".to_string(),
                    "df".to_string(),
                    "MS".to_string(),
                    "F".to_string(),
                    "Prob>F".to_string(),
                ],
                row_eqs: Vec::new(),
                col_eqs: Vec::new(),
            },
        );

        if !quiet {
            if is_aweight {
                println!("(analytic weights assumed)");
            }
            if tabulate {
                let y_fmt_low = y_fmt.trim().to_ascii_lowercase();
                let use_y_fmt = y_fmt_low.ends_with('f') || y_fmt_low.ends_with("fc");
                let fmt_stat = |v: f64| -> String {
                    if use_y_fmt {
                        format_cell_with_stata_fmt(&Cell::Number(v), &y_fmt)
                            .trim()
                            .to_string()
                    } else {
                        coef_table::fmt_g(v, 10)
                    }
                };
                let tot_sd = if is_aweight {
                    let sst_raw: f64 = groups_data
                        .iter()
                        .flat_map(|(_, g)| g.iter().map(|&(y, w)| w * (y - grand_mean).powi(2)))
                        .sum();
                    if total_obs >= 2 {
                        (sst_raw / (sum_raw_w * ((total_obs - 1) as f64 / total_obs as f64))).sqrt()
                    } else {
                        0.0
                    }
                } else if w_total > 1.0 {
                    (ss_t / (w_total - 1.0)).sqrt()
                } else {
                    0.0
                };
                let lbl_w = grp_stats
                    .iter()
                    .map(|(l, ..)| l.len())
                    .max()
                    .unwrap_or(5)
                    .max(g_title.len())
                    .max(5);
                println!("{}Summary of {y_title}", " ".repeat(lbl_w.saturating_sub(2)));
                let mut hdr = format!("{g_title:>lbl_w$}");
                if show_means {
                    hdr.push_str(&format!("  {:>10}", "Mean"));
                }
                if show_std {
                    hdr.push_str(&format!("  {:>10}", "Std. dev."));
                }
                if show_freq {
                    hdr.push_str(&format!("  {:>11}", "Freq."));
                }
                if show_obs {
                    hdr.push_str(&format!("  {:>6}", "Obs"));
                }
                let sep_len = hdr.len();
                println!("{hdr}");
                println!("{}", "-".repeat(sep_len));
                for (lbl, gm, sd_g, raw_wg, _norm_wg, ng) in &grp_stats {
                    let mut line = format!("{lbl:>lbl_w$}");
                    if show_means {
                        line.push_str(&format!("  {:>10}", fmt_stat(*gm)));
                    }
                    if show_std {
                        line.push_str(&format!("  {:>10}", fmt_stat(*sd_g)));
                    }
                    if show_freq {
                        let fs = if (raw_wg - raw_wg.round()).abs() < 1e-6 {
                            format!("{:.0}", raw_wg.round())
                        } else {
                            coef_table::fmt_g(*raw_wg, 11)
                        };
                        line.push_str(&format!("  {:>11}", fs));
                    }
                    if show_obs {
                        line.push_str(&format!("  {:>6}", ng));
                    }
                    println!("{line}");
                }
                println!("{}", "-".repeat(sep_len));
                let mut tot_line = format!("{:>lbl_w$}", "Total");
                if show_means {
                    tot_line.push_str(&format!("  {:>10}", fmt_stat(grand_mean)));
                }
                if show_std {
                    tot_line.push_str(&format!("  {:>10}", fmt_stat(tot_sd)));
                }
                if show_freq {
                    let fs = if (sum_raw_w - sum_raw_w.round()).abs() < 1e-6 {
                        format!("{:.0}", sum_raw_w.round())
                    } else {
                        coef_table::fmt_g(sum_raw_w, 11)
                    };
                    tot_line.push_str(&format!("  {:>11}", fs));
                }
                if show_obs {
                    tot_line.push_str(&format!("  {:>6}", total_obs));
                }
                println!("{tot_line}");
            }
            if !noanova {
                println!("                        Analysis of variance");
                println!("    Source              SS         df      MS            F     Prob > F");
                println!("------------------------------------------------------------------------");
                println!(
                    "Between groups     {:>10}  {:>6.0}  {:>10}   {:>7.2}    {:>6.4}",
                    coef_table::fmt_g(ss_b, 11),
                    df_m,
                    coef_table::fmt_g(ms_b, 11),
                    f_stat,
                    p_val,
                );
                println!(
                    " Within groups     {:>10}  {:>6.0}  {:>10}",
                    coef_table::fmt_g(ss_w, 11),
                    df_r,
                    coef_table::fmt_g(ms_w, 11),
                );
                println!("------------------------------------------------------------------------");
                println!(
                    "    Total          {:>10}  {:>6.0}  {:>10}",
                    coef_table::fmt_g(ss_t, 11),
                    df_t,
                    coef_table::fmt_g(ms_t, 11),
                );
                if let Some(cb) = chi2_bart_opt {
                    let pb = chi2_sf(cb, df_m);
                    println!(
                        "Bartlett's equal-variances test: chi2({df_m:.0}) = {cb:>8.4}   Prob>chi2 = {pb:.3}"
                    );
                }
            }
            let n_comp = (k * (k - 1)) as f64 / 2.0;
            let print_mc = |method_label: &str, mode: u8| {
                println!("                Comparison of {y_title} by {g_title}");
                println!("                               ({method_label})");
                let max_lbl = grp_stats
                    .iter()
                    .map(|(l, ..)| l.len())
                    .max()
                    .unwrap_or(8)
                    .max(9);
                let col_w = 10usize;
                let step = if wrap { k.saturating_sub(1).max(1) } else { 6 };
                let mut j_start = 0usize;
                while j_start < k - 1 {
                    let j_end = (j_start + step).min(k - 1);
                    println!("{:>max_lbl$}", "Row Mean-");
                    let mut hdr = format!("{:>max_lbl$}", "Col Mean");
                    for col_idx in j_start..j_end {
                        hdr.push_str(&format!("  {:>col_w$}", grp_stats[col_idx].0));
                    }
                    println!("{hdr}");
                    println!(
                        "{}",
                        "-".repeat(max_lbl + (j_end - j_start) * (col_w + 2))
                    );
                    for i in (j_start + 1)..k {
                        let row_col_end = i.min(j_end);
                        let mut diff_line = format!("{:>max_lbl$}", grp_stats[i].0);
                        let mut p_line = format!("{:>max_lbl$}", "");
                        for j in j_start..row_col_end {
                            let diff = grp_stats[i].1 - grp_stats[j].1;
                            let wi = grp_stats[i].4;
                            let wj = grp_stats[j].4;
                            let se = (ms_w * (1.0 / wi + 1.0 / wj)).sqrt();
                            let t_sq = if se > 0.0 { (diff / se).powi(2) } else { f64::INFINITY };
                            let adj_p = match mode {
                                0 => {
                                    // Bonferroni
                                    let e = if t_sq.is_finite() { f_sf(t_sq, 1.0, df_r) } else { 0.0 };
                                    (e * n_comp).min(1.0)
                                }
                                1 => {
                                    // Scheffe
                                    if t_sq.is_finite() {
                                        f_sf(t_sq / df_m, df_m, df_r)
                                    } else {
                                        0.0
                                    }
                                }
                                _ => {
                                    // Sidak
                                    let e = if t_sq.is_finite() { f_sf(t_sq, 1.0, df_r) } else { 0.0 };
                                    if e >= 1.0 {
                                        1.0
                                    } else {
                                        (-(n_comp * (-e).ln_1p()).exp_m1()).clamp(0.0, 1.0)
                                    }
                                }
                            };
                            diff_line.push_str(&format!("  {:>col_w$}", coef_table::fmt_g(diff, 8)));
                            p_line.push_str(&format!("  {:>col_w$.3}", adj_p));
                        }
                        println!("{diff_line}");
                        println!("{p_line}");
                        if i + 1 < k {
                            println!();
                        }
                    }
                    j_start = j_end;
                }
            };
            if bonferroni {
                print_mc("Bonferroni", 0);
            }
            if scheffe {
                print_mc("Scheffe", 1);
            }
            if sidak {
                print_mc("Sidak", 2);
            }
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_factor(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut max_factors: Option<usize> = None;
        let mut mineigen: Option<f64> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "pcf" || low == "pf" || low == "ipf" || low == "ml" || low == "blank" {
                // accepted factor methods
            } else if let Some(inner) = parse_paren_option(&opt, &["factors", "fac", "f"]) {
                max_factors = Some(
                    inner
                        .trim()
                        .parse::<usize>()
                        .map_err(|_| format!("invalid factors({inner})"))?,
                );
            } else if let Some(inner) = parse_paren_option(&opt, &["mineigen", "mine"]) {
                mineigen = Some(
                    inner
                        .trim()
                        .parse::<f64>()
                        .map_err(|_| format!("invalid mineigen({inner})"))?,
                );
            } else {
                return Err(format!("factor option is not implemented: {opt}"));
            }
        }
        let (var_names, means, sds, corr, n_obs) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            if cols.len() < 2 {
                return Err("factor requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let mut rows_data: Vec<Vec<f64>> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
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
                if ok {
                    rows_data.push(vals);
                }
            }
            let n = rows_data.len();
            let p = cols.len();
            if n < p + 1 {
                return Err("insufficient observations for factor".to_string());
            }
            let mut means = vec![0.0; p];
            for row in &rows_data {
                for j in 0..p {
                    means[j] += row[j];
                }
            }
            for m in &mut means {
                *m /= n as f64;
            }
            let mut sds = vec![0.0; p];
            for row in &rows_data {
                for j in 0..p {
                    let d = row[j] - means[j];
                    sds[j] += d * d;
                }
            }
            for s in &mut sds {
                *s = (*s / ((n - 1) as f64)).sqrt();
            }
            let mut corr = vec![vec![0.0; p]; p];
            for row in &rows_data {
                for i in 0..p {
                    let zi = (row[i] - means[i]) / sds[i];
                    for j in i..p {
                        let zj = (row[j] - means[j]) / sds[j];
                        corr[i][j] += zi * zj;
                    }
                }
            }
            for i in 0..p {
                for j in i..p {
                    corr[i][j] /= (n - 1) as f64;
                    corr[j][i] = corr[i][j];
                }
                corr[i][i] = 1.0;
            }
            let names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
            (names, means, sds, corr, n)
        };

        let p = var_names.len();
        let (evals, mut evecs) = crate::regression::jacobi_eigen_symmetric(&corr);
        for k in 0..p {
            let s: f64 = (0..p).map(|j| evecs[j][k]).sum();
            if s < 0.0 {
                for row in evecs.iter_mut().take(p) {
                    row[k] = -row[k];
                }
            }
        }
        let min_ev = mineigen.unwrap_or(1.0);
        let mut n_fac = evals.iter().filter(|&&ev| ev >= min_ev).count().max(1);
        if let Some(mf) = max_factors {
            n_fac = n_fac.min(mf).max(1);
        }
        n_fac = n_fac.min(p);

        let mut loadings = vec![vec![0.0; n_fac]; p];
        let mut scoring = vec![vec![0.0; n_fac]; p];
        let mut uniqueness = vec![0.0; p];
        for j in 0..p {
            let mut h2 = 0.0;
            for k in 0..n_fac {
                let lam = evals[k].max(0.0);
                let l_jk = lam.sqrt() * evecs[j][k];
                loadings[j][k] = l_jk;
                scoring[j][k] = if lam > 1e-12 { evecs[j][k] / lam.sqrt() } else { 0.0 };
                h2 += l_jk * l_jk;
            }
            uniqueness[j] = (1.0 - h2).max(0.0);
        }

        let det_r: f64 = evals.iter().copied().filter(|&v| v > 1e-15).product();
        let df_i = (p * (p - 1)) / 2;
        let chi2_i = if det_r > 0.0 {
            -((n_obs as f64) - 1.0 - (2.0 * (p as f64) + 5.0) / 6.0) * det_r.ln()
        } else {
            f64::NAN
        };
        let p_i = if chi2_i.is_finite() {
            chi2_sf(chi2_i, df_i as f64)
        } else {
            f64::NAN
        };

        if !quiet {
            println!("Factor analysis/correlation (pcf)       Number of obs    = {n_obs}");
            println!("  Retained factors = {n_fac}");
            for (k, &ev) in evals.iter().enumerate() {
                println!(
                    "  Factor{:2}  Eigenvalue = {:9.5}  Proportion = {:7.4}",
                    k + 1,
                    ev,
                    ev / (p as f64)
                );
            }
            println!("  LR test: independent vs. saturated: chi2({df_i}) = {chi2_i:.2}  Prob>chi2 = {p_i:.4}");
            for j in 0..p {
                let ls: Vec<String> = (0..n_fac).map(|k| format!("{:8.4}", loadings[j][k])).collect();
                println!("  {:14} {}  Uniq = {:6.4}", var_names[j], ls.join(" "), uniqueness[j]);
            }
        }

        let mut e_map = HashMap::new();
        e_map.insert("cmd".to_string(), Cell::String("factor".to_string()));
        e_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        e_map.insert("f".to_string(), Cell::Number(n_fac as f64));
        e_map.insert("chi2_i".to_string(), Cell::Number(chi2_i));
        e_map.insert("df_i".to_string(), Cell::Number(df_i as f64));
        e_map.insert("p_i".to_string(), Cell::Number(p_i));
        self.e_results = e_map;

        self.e_matrices
            .insert("ev".to_string(), StataMatrix::new(1, p, evals));
        let mut l_flat = Vec::with_capacity(p * n_fac);
        for row in &loadings {
            l_flat.extend_from_slice(row);
        }
        self.e_matrices
            .insert("L".to_string(), StataMatrix::new(p, n_fac, l_flat));

        self.last_factor = Some(FactorModel {
            var_names,
            means,
            sds,
            scoring,
            n_factors: n_fac,
        });
        Ok(())
    }

    pub(super) fn exec_predict_factor(&mut self, rest: &str) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (spec, qualifiers) = split_qualifiers(main)?;
        let newvars = split_names(&spec);
        if newvars.is_empty() {
            return Err("predict after factor requires at least one new variable name".to_string());
        }
        let fm = self
            .last_factor
            .clone()
            .ok_or_else(|| "no factor estimates found".to_string())?;
        let n_out = newvars.len().min(fm.n_factors);
        let cols_out: Vec<Vec<Cell>> = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;
            let var_cols: Vec<usize> = fm
                .var_names
                .iter()
                .map(|v| ds.column_index(v))
                .collect::<Result<Vec<_>, _>>()?;
            let n_rows = ds.row_count();
            let mut out = vec![vec![Cell::Missing; n_rows]; n_out];
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let mut zs = Vec::with_capacity(var_cols.len());
                let mut ok = true;
                for (j, &c) in var_cols.iter().enumerate() {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        zs.push((v - fm.means[j]) / fm.sds[j]);
                    } else {
                        ok = false;
                        break;
                    }
                }
                if !ok {
                    continue;
                }
                for (k, col_out) in out.iter_mut().enumerate().take(n_out) {
                    let score: f64 = (0..zs.len()).map(|j| zs[j] * fm.scoring[j][k]).sum();
                    col_out[r] = Cell::Number(score);
                }
            }
            out
        };
        let ds = self
            .dataset
            .as_mut()
            .ok_or_else(|| "no data in memory".to_string())?;
        for (k, vals) in cols_out.into_iter().enumerate() {
            ds.add_variable(newvars[k].clone(), VariableType::Float, vals)?;
        }
        Ok(())
    }

    #[allow(clippy::needless_range_loop)]
    pub(super) fn exec_alpha(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (var_part, qualifiers) = split_qualifiers(main)?;
        let mut std_items = false;
        let mut asis = false;
        let mut casewise = false;
        let mut gen_var: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "std" || low == "s" {
                std_items = true;
            } else if low == "asis" {
                asis = true;
            } else if low == "casewise" || low == "c" {
                casewise = true;
            } else if low == "item" || low == "i" || low == "detail" || low == "d" || low == "label" {
                // accepted display options
            } else if let Some(inner) = parse_paren_option(
                &opt,
                &["generate", "generat", "genera", "gener", "gene", "gen", "ge", "g"],
            ) {
                gen_var = Some(inner.trim().to_string());
            } else {
                return Err(format!("alpha option is not implemented: {opt}"));
            }
        }
        let (k, alpha_val, avg_off, scale_vals, n_obs) = {
            let ds = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(ds, &var_part)?;
            let k = cols.len();
            if k < 2 {
                return Err("alpha requires at least 2 variables".to_string());
            }
            let mask = self.selected_mask(ds, &qualifiers)?;
            let n_rows = ds.row_count();
            let mut valid_row = vec![false; n_rows];
            for r in 0..n_rows {
                if !mask[r] {
                    continue;
                }
                if casewise {
                    valid_row[r] = cols.iter().all(|&c| ds.rows[r][c].as_number().is_some());
                } else {
                    valid_row[r] = cols.iter().any(|&c| ds.rows[r][c].as_number().is_some());
                }
            }
            let mut means = vec![0.0; k];
            let mut sds = vec![0.0; k];
            let mut cnts = vec![0usize; k];
            for r in 0..n_rows {
                if !valid_row[r] {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        means[j] += v;
                        cnts[j] += 1;
                    }
                }
            }
            for j in 0..k {
                if cnts[j] > 0 {
                    means[j] /= cnts[j] as f64;
                }
            }
            for r in 0..n_rows {
                if !valid_row[r] {
                    continue;
                }
                for (j, &c) in cols.iter().enumerate() {
                    if let Some(v) = ds.rows[r][c].as_number() {
                        let d = v - means[j];
                        sds[j] += d * d;
                    }
                }
            }
            for j in 0..k {
                sds[j] = if cnts[j] > 1 {
                    (sds[j] / ((cnts[j] - 1) as f64)).sqrt()
                } else {
                    0.0
                };
            }
            let mut corr = vec![vec![0.0; k]; k];
            let mut cov = vec![vec![0.0; k]; k];
            for i in 0..k {
                corr[i][i] = 1.0;
                cov[i][i] = sds[i] * sds[i];
                for j in (i + 1)..k {
                    let mut xs = Vec::new();
                    let mut ys = Vec::new();
                    for r in 0..n_rows {
                        if !valid_row[r] {
                            continue;
                        }
                        if let (Some(x), Some(y)) = (ds.rows[r][cols[i]].as_number(), ds.rows[r][cols[j]].as_number()) {
                            xs.push(x);
                            ys.push(y);
                        }
                    }
                    let m = xs.len();
                    if m > 1 {
                        let mx = xs.iter().sum::<f64>() / (m as f64);
                        let my = ys.iter().sum::<f64>() / (m as f64);
                        let mut sxy = 0.0;
                        let mut sxx = 0.0;
                        let mut syy = 0.0;
                        for t in 0..m {
                            let dx = xs[t] - mx;
                            let dy = ys[t] - my;
                            sxy += dx * dy;
                            sxx += dx * dx;
                            syy += dy * dy;
                        }
                        cov[i][j] = sxy / ((m - 1) as f64);
                        cov[j][i] = cov[i][j];
                        corr[i][j] = if sxx > 0.0 && syy > 0.0 {
                            sxy / (sxx * syy).sqrt()
                        } else {
                            0.0
                        };
                        corr[j][i] = corr[i][j];
                    }
                }
            }
            let mut signs = vec![1.0; k];
            if !asis {
                let (_, evecs) = crate::regression::jacobi_eigen_symmetric(&corr);
                let s_sum: f64 = (0..k).map(|j| evecs[j][0]).sum();
                let flip = if s_sum < 0.0 { -1.0 } else { 1.0 };
                for j in 0..k {
                    if evecs[j][0] * flip < 0.0 {
                        signs[j] = -1.0;
                    }
                }
            }
            let n_pairs = (k * (k - 1)) as f64;
            let (alpha_val, avg_off) = if std_items {
                let mut sum_r = 0.0;
                for i in 0..k {
                    for j in 0..k {
                        if i != j {
                            sum_r += signs[i] * signs[j] * corr[i][j];
                        }
                    }
                }
                let r_bar = sum_r / n_pairs;
                let a = ((k as f64) * r_bar) / (1.0 + ((k - 1) as f64) * r_bar);
                (a, r_bar)
            } else {
                let v_bar: f64 = (0..k).map(|i| cov[i][i]).sum::<f64>() / (k as f64);
                let mut sum_c = 0.0;
                for i in 0..k {
                    for j in 0..k {
                        if i != j {
                            sum_c += signs[i] * signs[j] * cov[i][j];
                        }
                    }
                }
                let c_bar = sum_c / n_pairs;
                let a = ((k as f64) * c_bar) / (v_bar + ((k - 1) as f64) * c_bar);
                (a, c_bar)
            };
            let mut scale_vals = vec![Cell::Missing; n_rows];
            if gen_var.is_some() {
                for r in 0..n_rows {
                    if !valid_row[r] {
                        continue;
                    }
                    let mut sum = 0.0;
                    let mut c = 0usize;
                    for (j, &col) in cols.iter().enumerate() {
                        if let Some(v) = ds.rows[r][col].as_number() {
                            let val = if std_items && sds[j] > 0.0 {
                                signs[j] * (v - means[j]) / sds[j]
                            } else {
                                signs[j] * v
                            };
                            sum += val;
                            c += 1;
                        }
                    }
                    if c > 0 {
                        scale_vals[r] = Cell::Number(sum / (c as f64));
                    }
                }
            }
            let n_obs = valid_row.iter().filter(|&&b| b).count();
            (k, alpha_val, avg_off, scale_vals, n_obs)
        };

        if let Some(gname) = gen_var {
            self.dataset
                .as_mut()
                .ok_or_else(|| "no data in memory".to_string())?
                .add_variable(gname, VariableType::Float, scale_vals)?;
        }
        if !quiet {
            println!(
                "Test scale = mean({})",
                if std_items { "standardized items" } else { "unstandardized items" }
            );
            println!(
                "  Average interitem {}: {:.4}",
                if std_items { "correlation" } else { "covariance" },
                avg_off
            );
            println!("  Number of items in the scale: {k}");
            println!("  Scale reliability coefficient: {alpha_val:.4}");
        }
        let mut r_map = HashMap::new();
        r_map.insert("alpha".to_string(), Cell::Number(alpha_val));
        r_map.insert("k".to_string(), Cell::Number(k as f64));
        r_map.insert("N".to_string(), Cell::Number(n_obs as f64));
        if std_items {
            r_map.insert("r".to_string(), Cell::Number(avg_off));
        } else {
            r_map.insert("cov".to_string(), Cell::Number(avg_off));
        }
        self.r_results = r_map;
        Ok(())
    }

    pub(super) fn exec_ttest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut unequal = false;
        let mut welch = false;
        let mut unpaired = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("welch") {
                unequal = true;
                welch = true;
            } else if opt.eq_ignore_ascii_case("unequal") {
                unequal = true;
            } else if opt.eq_ignore_ascii_case("unpaired") {
                unpaired = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner);
            } else if parse_paren_option(&opt, &["level"]).is_some() {
                // accepted
            } else {
                return Err(format!("ttest option is not implemented: {opt}"));
            }
        }
        let (spec_str, qualifiers) = split_qualifiers(main)?;
        let print_two_sample = |lbl1: &str, lbl2: &str, g1: &[f64], g2: &[f64], diff_expr: &str, unequal_m: bool, welch_m: bool, level: f64| -> (f64, f64, f64, f64, f64, f64, f64, f64, f64) {
            let n1 = g1.len();
            let n2 = g2.len();
            let mu1 = g1.iter().sum::<f64>() / n1 as f64;
            let mu2 = g2.iter().sum::<f64>() / n2 as f64;
            let var1 = g1.iter().map(|v| (v - mu1).powi(2)).sum::<f64>() / (n1 - 1) as f64;
            let var2 = g2.iter().map(|v| (v - mu2).powi(2)).sum::<f64>() / (n2 - 1) as f64;
            let sd1 = var1.sqrt();
            let sd2 = var2.sqrt();
            let se1 = sd1 / (n1 as f64).sqrt();
            let se2 = sd2 / (n2 as f64).sqrt();
            let nc = n1 + n2;
            let muc = (g1.iter().sum::<f64>() + g2.iter().sum::<f64>()) / nc as f64;
            let varc = (g1.iter().chain(g2.iter()).map(|v| (v - muc).powi(2)).sum::<f64>()) / (nc - 1) as f64;
            let sdc = varc.sqrt();
            let sec = sdc / (nc as f64).sqrt();
            let (se, df_t) = if unequal_m {
                let v1 = var1 / n1 as f64;
                let v2 = var2 / n2 as f64;
                let se = (v1 + v2).sqrt();
                let df = if welch_m {
                    (v1 + v2).powi(2) / (v1 * v1 / (n1 + 1) as f64 + v2 * v2 / (n2 + 1) as f64) - 2.0
                } else {
                    (v1 + v2).powi(2) / (v1 * v1 / (n1 - 1) as f64 + v2 * v2 / (n2 - 1) as f64)
                };
                (se, df)
            } else {
                let df = (n1 + n2 - 2) as f64;
                let sp2 = ((n1 - 1) as f64 * var1 + (n2 - 1) as f64 * var2) / df;
                ((sp2 * (1.0 / n1 as f64 + 1.0 / n2 as f64)).sqrt(), df)
            };
            let diff = mu1 - mu2;
            let t = diff / se;
            let p_two = crate::regression::f_sf(t * t, 1.0, df_t);
            let (p_lt, p_gt) = if t < 0.0 { (p_two / 2.0, 1.0 - p_two / 2.0) } else { (1.0 - p_two / 2.0, p_two / 2.0) };
            let alpha = 1.0 - level / 100.0;
            let t1 = crate::regression::t_inv_two_sided(alpha, (n1 - 1) as f64);
            let t2 = crate::regression::t_inv_two_sided(alpha, (n2 - 1) as f64);
            let tc = crate::regression::t_inv_two_sided(alpha, (nc - 1) as f64);
            let td = crate::regression::t_inv_two_sided(alpha, df_t);
            if !quiet {
                let hdr = if unequal_m { "Two-sample t test with unequal variances" } else { "Two-sample t test with equal variances" };
                println!("{hdr}");
                println!();
                println!("   Group     Obs        Mean    Std. err.   Std. dev.   [{}% conf. interval]", coef_table::fmt_level(level));
                println!("-----------------------------------------------------------------------------");
                println!("{lbl1:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", n1, coef_table::fmt_g(mu1, 9), coef_table::fmt_g(se1, 9), coef_table::fmt_g(sd1, 9), coef_table::fmt_g(mu1 - t1 * se1, 9), coef_table::fmt_g(mu1 + t1 * se1, 9));
                println!("{lbl2:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", n2, coef_table::fmt_g(mu2, 9), coef_table::fmt_g(se2, 9), coef_table::fmt_g(sd2, 9), coef_table::fmt_g(mu2 - t2 * se2, 9), coef_table::fmt_g(mu2 + t2 * se2, 9));
                println!("Combined   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", nc, coef_table::fmt_g(muc, 9), coef_table::fmt_g(sec, 9), coef_table::fmt_g(sdc, 9), coef_table::fmt_g(muc - tc * sec, 9), coef_table::fmt_g(muc + tc * sec, 9));
                println!("    diff          {:>10}  {:>10}              {:>10}  {:>10}", coef_table::fmt_g(diff, 9), coef_table::fmt_g(se, 9), coef_table::fmt_g(diff - td * se, 9), coef_table::fmt_g(diff + td * se, 9));
                println!();
                println!("    diff = {diff_expr:<42} t = {t:>8.4}");
                if welch_m {
                    println!("H0: diff = 0                           Welch's degrees of freedom = {df_t:>8.4}");
                } else if unequal_m {
                    println!("H0: diff = 0                    Satterthwaite's degrees of freedom = {df_t:>8.4}");
                } else {
                    println!("H0: diff = 0                                   Degrees of freedom = {df_t:>8.0}");
                }
                println!();
                println!("    Ha: diff < 0                 Ha: diff != 0                Ha: diff > 0");
                println!("Pr(T < t) = {p_lt:.4}            Pr(|T| > |t|) = {p_two:.4}           Pr(T > t) = {p_gt:.4}");
            }
            (mu1, mu2, sd1, sd2, se, t, df_t, p_lt, p_two)
        };

        if let Some(group_var) = by_var {
            let var_name = spec_str.trim();
            let (lbl1, lbl2, g1_vals, g2_vals) = {
                let dataset = self
                    .dataset
                    .as_ref()
                    .ok_or_else(|| "no data in memory".to_string())?;
                let y_col = dataset.column_index(var_name)?;
                let g_col = dataset.column_index(&group_var)?;
                let mask = self.selected_mask(dataset, &qualifiers)?;
                let mut groups: std::collections::BTreeMap<String, (Cell, Vec<f64>)> =
                    std::collections::BTreeMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let gcell = &dataset.rows[r][g_col];
                    if gcell.is_missing() {
                        continue;
                    }
                    let Some(y) = dataset.rows[r][y_col].as_number() else {
                        continue;
                    };
                    let key = format_cell_for_display(gcell);
                    groups
                        .entry(key)
                        .or_insert_with(|| (gcell.clone(), Vec::new()))
                        .1
                        .push(y);
                }
                let mut list: Vec<(Cell, Vec<f64>)> = groups.into_values().collect();
                list.sort_by(|a, b| compare_cells(&a.0, &b.0));
                if list.len() != 2 {
                    return Err(format!(
                        "ttest by({group_var}) requires exactly 2 groups, found {}",
                        list.len()
                    ));
                }
                let fmt_lbl = |cell: &Cell| -> String {
                    if let Some(v) = cell.as_number() {
                        let code_s = if v.fract() == 0.0 {
                            format!("{:.0}", v)
                        } else {
                            format!("{v}")
                        };
                        if let Some(lbl) = coef_table::lookup_value_label(Some(dataset), &group_var, &code_s) {
                            return lbl;
                        }
                    }
                    format_cell_for_display(cell)
                };
                (fmt_lbl(&list[0].0), fmt_lbl(&list[1].0), list[0].1.clone(), list[1].1.clone())
            };
            let n1 = g1_vals.len();
            let n2 = g2_vals.len();
            if n1 < 2 || n2 < 2 {
                return Err("ttest requires at least 2 observations per group".to_string());
            }
            let diff_expr = format!("mean({lbl1}) - mean({lbl2})");
            let (mu1, mu2, sd1, sd2, se, t, df_t, p_l, p_two) =
                print_two_sample(&lbl1, &lbl2, &g1_vals, &g2_vals, &diff_expr, unequal, welch, self.level);
            let mut r_map = HashMap::new();
            r_map.insert("N_1".to_string(), Cell::Number(n1 as f64));
            r_map.insert("N_2".to_string(), Cell::Number(n2 as f64));
            r_map.insert("N_combined".to_string(), Cell::Number((n1 + n2) as f64));
            r_map.insert("mu_1".to_string(), Cell::Number(mu1));
            r_map.insert("mu_2".to_string(), Cell::Number(mu2));
            r_map.insert("sd_1".to_string(), Cell::Number(sd1));
            r_map.insert("sd_2".to_string(), Cell::Number(sd2));
            r_map.insert("se".to_string(), Cell::Number(se));
            r_map.insert("t".to_string(), Cell::Number(t));
            r_map.insert("df_t".to_string(), Cell::Number(df_t));
            r_map.insert("p_l".to_string(), Cell::Number(p_l));
            r_map.insert("p".to_string(), Cell::Number(p_two));
            r_map.insert("p_u".to_string(), Cell::Number(1.0 - p_l));
            self.r_results = r_map;
            return Ok(());
        }

        // One-sample or two-variable ttest: varname == # | var1 == var2
        let eq_pos = spec_str
            .find("==")
            .ok_or_else(|| "ttest requires 'varname == #' or ', by(groupvar)'".to_string())?;
        let var_name = spec_str[..eq_pos].trim();
        let rhs = spec_str[eq_pos + 2..].trim();
        if let Ok(rhs_col) = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?
            .column_index(rhs)
        {
            let dataset = self.dataset.as_ref().unwrap();
            let lhs_col = dataset.column_index(var_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            if unpaired {
                let mut g1_vals = Vec::new();
                let mut g2_vals = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel { continue; }
                    if let Some(v) = dataset.rows[r][lhs_col].as_number() { g1_vals.push(v); }
                    if let Some(v) = dataset.rows[r][rhs_col].as_number() { g2_vals.push(v); }
                }
                let (n1, n2) = (g1_vals.len(), g2_vals.len());
                if n1 < 2 || n2 < 2 {
                    return Err("ttest requires at least 2 observations per group".to_string());
                }
                let diff_expr = format!("mean({var_name}) - mean({rhs})");
                let (mu1, mu2, sd1, sd2, se, t, df_t, p_l, p_two) =
                    print_two_sample(var_name, rhs, &g1_vals, &g2_vals, &diff_expr, unequal, welch, self.level);
                let mut r_map = HashMap::new();
                r_map.insert("N_1".to_string(), Cell::Number(n1 as f64));
                r_map.insert("N_2".to_string(), Cell::Number(n2 as f64));
                r_map.insert("N_combined".to_string(), Cell::Number((n1 + n2) as f64));
                r_map.insert("mu_1".to_string(), Cell::Number(mu1));
                r_map.insert("mu_2".to_string(), Cell::Number(mu2));
                r_map.insert("sd_1".to_string(), Cell::Number(sd1));
                r_map.insert("sd_2".to_string(), Cell::Number(sd2));
                r_map.insert("se".to_string(), Cell::Number(se));
                r_map.insert("t".to_string(), Cell::Number(t));
                r_map.insert("df_t".to_string(), Cell::Number(df_t));
                r_map.insert("p_l".to_string(), Cell::Number(p_l));
                r_map.insert("p".to_string(), Cell::Number(p_two));
                r_map.insert("p_u".to_string(), Cell::Number(1.0 - p_l));
                self.r_results = r_map;
            } else {
                let mut a_vals = Vec::new();
                let mut b_vals = Vec::new();
                let mut diffs = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel { continue; }
                    if let (Some(a), Some(b)) = (dataset.rows[r][lhs_col].as_number(), dataset.rows[r][rhs_col].as_number()) {
                        a_vals.push(a);
                        b_vals.push(b);
                        diffs.push(a - b);
                    }
                }
                let n = diffs.len();
                if n < 2 {
                    return Err("ttest requires at least 2 observations".to_string());
                }
                let mu = diffs.iter().sum::<f64>() / n as f64;
                let var = diffs.iter().map(|v| (v - mu).powi(2)).sum::<f64>() / (n - 1) as f64;
                let sd = var.sqrt();
                let se = sd / (n as f64).sqrt();
                let df_t = (n - 1) as f64;
                let t = mu / se;
                let p_two = crate::regression::f_sf(t * t, 1.0, df_t);
                let (p_lt, p_gt) = if t < 0.0 { (p_two / 2.0, 1.0 - p_two / 2.0) } else { (1.0 - p_two / 2.0, p_two / 2.0) };
                let mut r_map = HashMap::new();
                r_map.insert("N_1".to_string(), Cell::Number(n as f64));
                r_map.insert("mu_1".to_string(), Cell::Number(mu));
                r_map.insert("sd_1".to_string(), Cell::Number(sd));
                r_map.insert("se".to_string(), Cell::Number(se));
                r_map.insert("t".to_string(), Cell::Number(t));
                r_map.insert("df_t".to_string(), Cell::Number(df_t));
                r_map.insert("p_l".to_string(), Cell::Number(p_lt));
                r_map.insert("p".to_string(), Cell::Number(p_two));
                r_map.insert("p_u".to_string(), Cell::Number(p_gt));
                self.r_results = r_map;
                if !quiet {
                    let mu1 = a_vals.iter().sum::<f64>() / n as f64;
                    let mu2 = b_vals.iter().sum::<f64>() / n as f64;
                    let sd1 = (a_vals.iter().map(|v| (v - mu1).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt();
                    let sd2 = (b_vals.iter().map(|v| (v - mu2).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt();
                    let se1 = sd1 / (n as f64).sqrt();
                    let se2 = sd2 / (n as f64).sqrt();
                    let tc = crate::regression::t_inv_two_sided(1.0 - self.level / 100.0, df_t);
                    println!("Paired t test");
                    println!();
                    println!("Variable     Obs        Mean    Std. err.   Std. dev.   [{}% conf. interval]", coef_table::fmt_level(self.level));
                    println!("-----------------------------------------------------------------------------");
                    println!("{var_name:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", n, coef_table::fmt_g(mu1, 9), coef_table::fmt_g(se1, 9), coef_table::fmt_g(sd1, 9), coef_table::fmt_g(mu1 - tc * se1, 9), coef_table::fmt_g(mu1 + tc * se1, 9));
                    println!("{rhs:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", n, coef_table::fmt_g(mu2, 9), coef_table::fmt_g(se2, 9), coef_table::fmt_g(sd2, 9), coef_table::fmt_g(mu2 - tc * se2, 9), coef_table::fmt_g(mu2 + tc * se2, 9));
                    println!("    diff   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", n, coef_table::fmt_g(mu, 9), coef_table::fmt_g(se, 9), coef_table::fmt_g(sd, 9), coef_table::fmt_g(mu - tc * se, 9), coef_table::fmt_g(mu + tc * se, 9));
                    println!();
                    println!("    mean(diff) = mean({var_name} - {rhs})                              t = {t:>8.4}");
                    println!("H0: mean(diff) = 0                                   Degrees of freedom = {df_t:>8.0}");
                    println!();
                    println!("    Ha: mean(diff) < 0          Ha: mean(diff) != 0          Ha: mean(diff) > 0");
                    println!("Pr(T < t) = {p_lt:.4}            Pr(|T| > |t|) = {p_two:.4}           Pr(T > t) = {p_gt:.4}");
                }
            }
            return Ok(());
        }
        let mu0: f64 = rhs
            .parse::<f64>()
            .map_err(|_| "ttest requires a numeric null hypothesis value".to_string())?;
        let vals = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let col = dataset.column_index(var_name)?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut out = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if sel {
                    if let Some(v) = dataset.rows[r][col].as_number() {
                        out.push(v);
                    }
                }
            }
            out
        };
        let n = vals.len();
        if n < 2 {
            return Err("ttest requires at least 2 observations".to_string());
        }
        let mu = vals.iter().sum::<f64>() / n as f64;
        let var = vals.iter().map(|v| (v - mu).powi(2)).sum::<f64>() / (n - 1) as f64;
        let sd = var.sqrt();
        let se = sd / (n as f64).sqrt();
        let df_t = (n - 1) as f64;
        let t = (mu - mu0) / se;
        let mut r_map = HashMap::new();
        r_map.insert("N_1".to_string(), Cell::Number(n as f64));
        r_map.insert("mu_1".to_string(), Cell::Number(mu));
        r_map.insert("sd_1".to_string(), Cell::Number(sd));
        r_map.insert("se".to_string(), Cell::Number(se));
        r_map.insert("t".to_string(), Cell::Number(t));
        r_map.insert("df_t".to_string(), Cell::Number(df_t));
        self.r_results = r_map;
        if !quiet {
            let t_crit = crate::regression::t_inv_two_sided(1.0 - self.level / 100.0, df_t);
            let p_l = 1.0 - crate::regression::f_sf(t * t, 1.0, df_t);
            let p_two = crate::regression::f_sf(t * t, 1.0, df_t);
            let (p_lt, p_gt) = if t < 0.0 {
                (p_two / 2.0, 1.0 - p_two / 2.0)
            } else {
                (1.0 - p_two / 2.0, p_two / 2.0)
            };
            let _ = p_l;
            println!("One-sample t test");
            println!();
            println!("Variable     Obs        Mean    Std. err.   Std. dev.   [{}% conf. interval]", coef_table::fmt_level(self.level));
            println!("-----------------------------------------------------------------------------");
            println!(
                "{var_name:>8}   {:>5}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                n,
                coef_table::fmt_g(mu, 9),
                coef_table::fmt_g(se, 9),
                coef_table::fmt_g(sd, 9),
                coef_table::fmt_g(mu - t_crit * se, 9),
                coef_table::fmt_g(mu + t_crit * se, 9),
            );
            println!();
            println!("    mean = mean({var_name})                                     t = {t:>8.4}");
            println!("H0: mean = {mu0}                                   Degrees of freedom = {df_t:>8.0}");
            println!();
            println!("    Ha: mean < {mu0}            Ha: mean != {mu0}            Ha: mean > {mu0}");
            println!("Pr(T < t) = {p_lt:.4}         Pr(|T| > |t|) = {p_two:.4}         Pr(T > t) = {p_gt:.4}");
        }
        Ok(())
    }

    pub(super) fn exec_loneway(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.level;
        let mut use_mean = false;
        let mut use_median = false;
        let mut use_exact = false;
        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("mean") {
                use_mean = true;
            } else if opt.eq_ignore_ascii_case("median") {
                use_median = true;
            } else if opt.eq_ignore_ascii_case("exact") {
                use_exact = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner.trim().parse::<f64>().unwrap_or(self.level);
            }
        }
        let (vars_str, qualifiers) = split_qualifiers(main)?;
        let names = split_names(&vars_str);
        if names.len() != 2 {
            return Err("loneway requires response_var and group_var".to_string());
        }
        let (n_total, g_count, ssb, ssw, sum_ng2, sum_ng3, y_label) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let y_col = dataset.column_index(&names[0])?;
            let g_col = dataset.column_index(&names[1])?;
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let mut groups: HashMap<String, Vec<f64>> = HashMap::new();
            let mut total_sum = 0.0;
            let mut n_total = 0usize;
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                let Some(y) = dataset.rows[r][y_col].as_number() else {
                    continue;
                };
                if dataset.rows[r][g_col].is_missing() {
                    continue;
                }
                let gk = format_cell_for_display(&dataset.rows[r][g_col]);
                groups.entry(gk).or_default().push(y);
                total_sum += y;
                n_total += 1;
            }
            if groups.len() < 2 || n_total <= groups.len() {
                return Err("loneway: insufficient groups or observations".to_string());
            }
            let grand_mean = total_sum / (n_total as f64);
            let mut ssb = 0.0;
            let mut ssw = 0.0;
            let mut sum_ng2 = 0.0;
            let mut sum_ng3 = 0.0;
            for vals in groups.values() {
                let ng = vals.len() as f64;
                sum_ng2 += ng * ng;
                sum_ng3 += ng * ng * ng;
                let gmean = vals.iter().sum::<f64>() / ng;
                ssb += ng * (gmean - grand_mean).powi(2);
                for &v in vals {
                    ssw += (v - gmean).powi(2);
                }
            }
            let y_label = dataset.variables[y_col].label.clone();
            (n_total, groups.len(), ssb, ssw, sum_ng2, sum_ng3, y_label)
        };
        let df1 = (g_count - 1) as f64;
        let df2 = (n_total - g_count) as f64;
        let df_tot = (n_total - 1) as f64;
        let sst = ssb + ssw;
        let msb = ssb / df1;
        let msw = ssw / df2;
        let mst = sst / df_tot;
        let r2 = if sst > 0.0 { ssb / sst } else { 0.0 };
        let f_stat = if msw > 0.0 { msb / msw } else { 0.0 };
        let p_f = f_sf(f_stat, df1, df2);
        let nf = n_total as f64;
        let g = (1.0 / df1) * (nf - sum_ng2 / nf);
        let fm = if use_mean && df2 > 2.0 {
            df2 / (df2 - 2.0)
        } else {
            1.0
        };
        let rho = if f_stat > fm {
            ((f_stat - fm) / (f_stat + (g - 1.0) * fm)).max(0.0)
        } else {
            0.0
        };
        let sd_b = if g > 0.0 && msb > msw {
            ((msb - msw) / g).sqrt()
        } else {
            0.0
        };
        let sd_w = msw.max(0.0).sqrt();
        let rho_t = if 1.0 + (g - 1.0) * rho > 0.0 {
            (g * rho) / (1.0 + (g - 1.0) * rho)
        } else {
            0.0
        };
        // Donner (1986) asymptotic variance for rho_A
        let a_term = (1.0 + rho * (g - 1.0)).powi(2) / df2;
        let b_term = (1.0 - rho) * (1.0 + rho * (2.0 * g - 1.0)) / df1;
        let c_term = rho * rho * (sum_ng2 - 2.0 * sum_ng3 / nf + sum_ng2 * sum_ng2 / (nf * nf)) / (df1 * df1);
        let se = if g > 0.0 && !use_mean && !use_median {
            (2.0 * (1.0 - rho).powi(2) / (g * g) * (a_term + b_term + c_term)).max(0.0).sqrt()
        } else {
            f64::NAN
        };
        let z_crit = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let (lb, ub) = if se.is_finite() && !use_exact {
            ((rho - z_crit * se).max(0.0), (rho + z_crit * se).min(1.0))
        } else {
            (f64::NAN, f64::NAN)
        };
        self.r_results.clear();
        self.r_results.insert("N".to_string(), Cell::Number(nf));
        self.r_results.insert("rho".to_string(), Cell::Number(rho));
        self.r_results.insert("rho_t".to_string(), Cell::Number(rho_t));
        self.r_results.insert("sd_b".to_string(), Cell::Number(sd_b));
        self.r_results.insert("sd_w".to_string(), Cell::Number(sd_w));
        self.r_results.insert("F".to_string(), Cell::Number(f_stat));
        self.r_results.insert("df_1".to_string(), Cell::Number(df1));
        self.r_results.insert("df_2".to_string(), Cell::Number(df2));
        if se.is_finite() {
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
        }
        if !quiet {
            let abbrev_g = data::abbrev_name(&names[1], 12);
            let title_suffix = if y_label.is_empty() {
                String::new()
            } else {
                format!(": {y_label}")
            };
            println!("               One-way analysis of variance for {}{title_suffix}", names[0]);
            println!();
            println!("{:>58} = {:>10}", "Number of obs", n_total);
            println!("{:>58} = {:>10.4}", "R-squared", r2);
            println!();
            println!("    Source                  SS         df         MS            F     Prob > F");
            println!("{}", "-".repeat(78));
            println!(
                "{:<21} {:>10} {:>10.0} {:>10} {:>12.2} {:>10.4}",
                format!("Between {abbrev_g}"),
                super::coef_table::fmt_g(ssb, 10),
                df1,
                super::coef_table::fmt_g(msb, 10),
                f_stat,
                p_f
            );
            println!(
                "{:<21} {:>10} {:>10.0} {:>10}",
                format!("Within {abbrev_g}"),
                super::coef_table::fmt_g(ssw, 10),
                df2,
                super::coef_table::fmt_g(msw, 10)
            );
            println!("{}", "-".repeat(78));
            println!(
                "{:<21} {:>10} {:>10.0} {:>10}",
                "Total",
                super::coef_table::fmt_g(sst, 10),
                df_tot,
                super::coef_table::fmt_g(mst, 10)
            );
            println!();
            let lvl_txt = super::coef_table::fmt_level(level);
            println!("         Intraclass       Asy.");
            println!("         correlation      S.E.       [{lvl_txt}% conf. interval]");
            println!("         {}", "-".repeat(48));
            if se.is_finite() {
                println!("             {rho:.5}   {se:.5}        {lb:.5}       {ub:.5}");
            } else {
                println!("             {rho:.5}");
            }
            println!();
            println!("         Estimated SD of {abbrev_g} effect     {sd_b:.6}");
            println!("         Estimated SD within {abbrev_g}        {sd_w:.6}");
            println!("         Est. reliability of a {abbrev_g} mean {rho_t:.5}");
            println!("              (evaluated at n={g:.2})");
        }
        Ok(())
    }

    pub(super) fn exec_power(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (subcmd, after) = split_word(rest.trim());
        let sub_lower = subcmd.to_ascii_lowercase();
        if !matches!(sub_lower.as_str(), "twomeans" | "twomean" | "onemean" | "twoproportions") {
            return Err(subcommand_err("power", subcmd));
        }
        let (main, options) = split_comma(after.trim());
        let args: Vec<f64> = main
            .split_whitespace()
            .filter_map(|t| t.parse::<f64>().ok())
            .collect();
        let m1_base = args.first().copied().unwrap_or(0.0);
        let m2_opt = args.get(1).copied();

        let mut alpha = 0.05_f64;
        let mut power_opt: Option<f64> = Some(0.8);
        let mut n_opt: Option<f64> = None;
        let mut nratio = 1.0_f64;
        let mut sd_vals: Vec<f64> = vec![1.0];
        let mut diff_vals: Vec<f64> = Vec::new();
        let mut cluster = false;
        let mut m1_cl: Option<f64> = None;
        let mut mratio = 1.0_f64;
        let mut k1_cl: Option<f64> = None;
        let mut kratio = 1.0_f64;
        let mut rho = 0.0_f64;

        let parse_f64_list = |s: &str| -> Result<Vec<f64>, String> {
            let mut out = Vec::new();
            for tok in s.split_whitespace() {
                if let (Some(lp), Some(rp)) = (tok.find('('), tok.find(')')) {
                    if lp > 0 && rp > lp + 1 && rp + 1 < tok.len() {
                        let start: f64 = tok[..lp].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        let step: f64 = tok[lp + 1..rp].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        let end: f64 = tok[rp + 1..].parse().map_err(|_| format!("invalid numlist: {tok}"))?;
                        if step > 0.0 {
                            let mut v = start;
                            while v <= end + 1e-12 {
                                out.push(v);
                                v += step;
                            }
                            continue;
                        }
                    }
                }
                if let Ok(v) = tok.parse::<f64>() {
                    out.push(v);
                }
            }
            Ok(out)
        };

        for opt in split_option_tokens(options) {
            if opt.eq_ignore_ascii_case("table")
                || opt.eq_ignore_ascii_case("notable")
                || opt.eq_ignore_ascii_case("onesided")
                || opt.eq_ignore_ascii_case("knownsds")
            {
                // accepted
            } else if opt.eq_ignore_ascii_case("cluster") {
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["alpha", "a"]) {
                alpha = parse_f64_list(&inner)?.last().copied().unwrap_or(0.05);
            } else if let Some(inner) = parse_paren_option(&opt, &["power", "p"]) {
                power_opt = Some(parse_f64_list(&inner)?.last().copied().unwrap_or(0.8));
            } else if let Some(inner) = parse_paren_option(&opt, &["n"]) {
                n_opt = Some(parse_f64_list(&inner)?.last().copied().unwrap_or(100.0));
            } else if let Some(inner) = parse_paren_option(&opt, &["nratio", "nrat"]) {
                nratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
            } else if let Some(inner) = parse_paren_option(&opt, &["sd", "sd1", "sd2"]) {
                let vals = parse_f64_list(&inner)?;
                if !vals.is_empty() {
                    sd_vals = vals;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["diff", "d"]) {
                diff_vals = parse_f64_list(&inner)?;
            } else if let Some(inner) = parse_paren_option(&opt, &["m1", "m"]) {
                m1_cl = parse_f64_list(&inner)?.last().copied();
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["mratio", "mrat"]) {
                mratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["k1", "k"]) {
                k1_cl = parse_f64_list(&inner)?.last().copied();
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["kratio", "krat"]) {
                kratio = parse_f64_list(&inner)?.last().copied().unwrap_or(1.0);
                cluster = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["rho"]) {
                rho = parse_f64_list(&inner)?.last().copied().unwrap_or(0.0);
                cluster = true;
            } else {
                return Err(format!("power option is not implemented: {opt}"));
            }
        }

        let sd = *sd_vals.last().unwrap_or(&1.0);
        let pwr = power_opt.unwrap_or(0.8);
        let z_a = normal_inv_cdf(1.0 - alpha / 2.0);
        let z_b = normal_inv_cdf(pwr);

        let delta_opt = if let Some(d) = diff_vals.last().copied() {
            Some(d.abs())
        } else {
            m2_opt.map(|m2| (m2 - m1_base).abs())
        };

        self.r_results.clear();
        self.r_results.insert("alpha".to_string(), Cell::Number(alpha));
        self.r_results.insert("power".to_string(), Cell::Number(pwr));
        self.r_results.insert("m1".to_string(), Cell::Number(m1_base));
        self.r_results.insert("sd".to_string(), Cell::Number(sd));

        if cluster {
            self.r_results.insert("rho".to_string(), Cell::Number(rho));
            if let (Some(m1_size), Some(delta)) = (m1_cl, delta_opt) {
                if let Some(k1_given) = k1_cl {
                    // Compute power or MDE given K1 and M1
                    let k2 = (k1_given * kratio).ceil().max(1.0);
                    let m2_size = (m1_size * mratio).max(1.0);
                    let n1 = k1_given * m1_size;
                    let n2 = k2 * m2_size;
                    self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                    self.r_results.insert("K2".to_string(), Cell::Number(k2));
                    self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                    self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                    self.r_results.insert("N1".to_string(), Cell::Number(n1));
                    self.r_results.insert("N2".to_string(), Cell::Number(n2));
                    self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                    self.r_results.insert("delta".to_string(), Cell::Number(delta));
                    self.r_results.insert("diff".to_string(), Cell::Number(delta));
                } else {
                    // Solve for number of clusters K1, K2
                    let m2_size = (m1_size * mratio).max(1.0);
                    let deff1 = 1.0 + (m1_size - 1.0) * rho;
                    let deff2 = 1.0 + (m2_size - 1.0) * rho;
                    let var_term = sd * sd * (deff1 / m1_size + deff2 / (m2_size * kratio));
                    let mut k1 = ((z_a + z_b).powi(2) * var_term / (delta * delta)).ceil().max(2.0);
                    for _ in 0..3 {
                        let df = (k1 + (k1 * kratio).ceil() - 2.0).max(2.0);
                        let t_crit = t_inv_two_sided(alpha, df);
                        k1 = ((t_crit + z_b).powi(2) * var_term / (delta * delta)).ceil().max(2.0);
                    }
                    let k2 = (k1 * kratio).ceil().max(2.0);
                    let n1 = k1 * m1_size;
                    let n2 = k2 * m2_size;
                    self.r_results.insert("K1".to_string(), Cell::Number(k1));
                    self.r_results.insert("K2".to_string(), Cell::Number(k2));
                    self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                    self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                    self.r_results.insert("N1".to_string(), Cell::Number(n1));
                    self.r_results.insert("N2".to_string(), Cell::Number(n2));
                    self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                    self.r_results.insert("delta".to_string(), Cell::Number(delta));
                    self.r_results.insert("diff".to_string(), Cell::Number(delta));
                }
            } else if let (Some(k1_given), Some(delta)) = (k1_cl, delta_opt) {
                // Solve for cluster size M1, M2 given K1
                let k2 = (k1_given * kratio).ceil().max(2.0);
                let df = (k1_given + k2 - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                let req_var = (delta / (t_crit + z_b)).powi(2) / (sd * sd);
                let inv_k = 1.0 / k1_given + 1.0 / k2;
                let denom = (req_var / inv_k) - rho;
                let m1_solved = if denom > 1e-12 {
                    ((1.0 - rho) / denom).ceil().max(1.0)
                } else {
                    1.0
                };
                let m2_solved = (m1_solved * mratio).ceil().max(1.0);
                let n1 = k1_given * m1_solved;
                let n2 = k2 * m2_solved;
                self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                self.r_results.insert("K2".to_string(), Cell::Number(k2));
                self.r_results.insert("M1".to_string(), Cell::Number(m1_solved));
                self.r_results.insert("M2".to_string(), Cell::Number(m2_solved));
                self.r_results.insert("N1".to_string(), Cell::Number(n1));
                self.r_results.insert("N2".to_string(), Cell::Number(n2));
                self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                self.r_results.insert("delta".to_string(), Cell::Number(delta));
                self.r_results.insert("diff".to_string(), Cell::Number(delta));
            } else if let (Some(k1_given), Some(m1_size)) = (k1_cl, m1_cl) {
                // Solve for MDE (delta) given K1 and M1
                let k2 = (k1_given * kratio).ceil().max(2.0);
                let m2_size = (m1_size * mratio).max(1.0);
                let df = (k1_given + k2 - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                let deff1 = 1.0 + (m1_size - 1.0) * rho;
                let deff2 = 1.0 + (m2_size - 1.0) * rho;
                let se = sd * (deff1 / (k1_given * m1_size) + deff2 / (k2 * m2_size)).sqrt();
                let mde = (t_crit + z_b) * se;
                let n1 = k1_given * m1_size;
                let n2 = k2 * m2_size;
                self.r_results.insert("K1".to_string(), Cell::Number(k1_given));
                self.r_results.insert("K2".to_string(), Cell::Number(k2));
                self.r_results.insert("M1".to_string(), Cell::Number(m1_size));
                self.r_results.insert("M2".to_string(), Cell::Number(m2_size));
                self.r_results.insert("N1".to_string(), Cell::Number(n1));
                self.r_results.insert("N2".to_string(), Cell::Number(n2));
                self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
                self.r_results.insert("delta".to_string(), Cell::Number(mde));
                self.r_results.insert("diff".to_string(), Cell::Number(mde));
                self.r_results.insert("m2".to_string(), Cell::Number(m1_base + mde));
            }
        } else if let Some(n_given) = n_opt {
            // Solve for MDE (delta) given N
            let n1 = (n_given / (1.0 + nratio)).round().max(2.0);
            let n2 = (n_given - n1).max(2.0);
            let df = (n1 + n2 - 2.0).max(2.0);
            let t_crit = t_inv_two_sided(alpha, df);
            let mde = sd * (1.0 / n1 + 1.0 / n2).sqrt() * (t_crit + z_b);
            self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
            self.r_results.insert("N1".to_string(), Cell::Number(n1));
            self.r_results.insert("N2".to_string(), Cell::Number(n2));
            self.r_results.insert("delta".to_string(), Cell::Number(mde));
            self.r_results.insert("diff".to_string(), Cell::Number(mde));
            self.r_results.insert("m2".to_string(), Cell::Number(m1_base + mde));
        } else if let Some(delta) = delta_opt {
            // Solve for sample size N1, N2 given delta
            let var_factor = (1.0 + 1.0 / nratio) * sd * sd;
            let mut n1 = ((z_a + z_b).powi(2) * var_factor / (delta * delta)).ceil().max(2.0);
            for _ in 0..3 {
                let df = (n1 + (n1 * nratio).ceil() - 2.0).max(2.0);
                let t_crit = t_inv_two_sided(alpha, df);
                n1 = ((t_crit + z_b).powi(2) * var_factor / (delta * delta)).ceil().max(2.0);
            }
            let n2 = (n1 * nratio).ceil().max(2.0);
            self.r_results.insert("N".to_string(), Cell::Number(n1 + n2));
            self.r_results.insert("N1".to_string(), Cell::Number(n1));
            self.r_results.insert("N2".to_string(), Cell::Number(n2));
            self.r_results.insert("delta".to_string(), Cell::Number(delta));
            self.r_results.insert("diff".to_string(), Cell::Number(delta));
            self.r_results.insert("m2".to_string(), Cell::Number(m1_base + delta));
        }

        if !quiet {
            let n_disp = self.r_results.get("N").and_then(Cell::as_number).unwrap_or(0.0);
            let d_disp = self.r_results.get("delta").and_then(Cell::as_number).unwrap_or(0.0);
            println!("power {subcmd}: alpha = {alpha:.4}, power = {pwr:.4}, N = {n_disp:.0}, delta = {d_disp:.4}");
        }
        Ok(())
    }

    /// Compute `(K, M_avg, CV_cluster, C_adj)` for cluster-adjusted proportion/z tests (Ahn, Heo, and Zhang 2015).
    fn cluster_adj_stats(counts: &HashMap<String, usize>, rho: f64) -> Result<(usize, f64, f64, f64), String> {
        let k = counts.len();
        if k == 0 {
            return Err(crate::errors::rc_err(2000, "no clusters found"));
        }
        let n: f64 = counts.values().sum::<usize>() as f64;
        let m_avg = n / (k as f64);
        let var_m = counts
            .values()
            .map(|&m| ((m as f64) - m_avg).powi(2))
            .sum::<f64>()
            / (k as f64);
        let cv = if m_avg > 0.0 { var_m.sqrt() / m_avg } else { 0.0 };
        let sum_term: f64 = counts
            .values()
            .map(|&m| {
                let mf = m as f64;
                mf * (1.0 + rho * (mf - 1.0))
            })
            .sum();
        if sum_term < 0.0 {
            return Err(crate::errors::rc_err(198, "invalid rho() for observed cluster sizes"));
        }
        let c_adj = (sum_term / n).sqrt();
        Ok((k, m_avg, cv, c_adj))
    }

    pub(super) fn exec_prtest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut by_var: Option<String> = None;
        let mut level = self.level;
        let mut cluster_var: Option<String> = None;
        let mut rho_opt: Option<f64> = None;
        let mut rho1_opt: Option<f64> = None;
        let mut rho2_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l", "lev"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["rho"]) {
                let rv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid rho({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho() must be between -1 and 1"));
                }
                rho_opt = Some(rv);
            } else if let Some(inner) = parse_paren_option(&opt, &["rho1"]) {
                let rv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid rho1({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho1() must be between -1 and 1"));
                }
                rho1_opt = Some(rv);
            } else if let Some(inner) = parse_paren_option(&opt, &["rho2"]) {
                let rv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid rho2({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho2() must be between -1 and 1"));
                }
                rho2_opt = Some(rv);
            } else {
                return Err(format!("prtest option is not implemented: {opt}"));
            }
        }
        if cluster_var.is_none() && (rho_opt.is_some() || rho1_opt.is_some() || rho2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "rho()/rho1()/rho2() require cluster()"));
        }
        if rho_opt.is_some() && (rho1_opt.is_some() || rho2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "rho() may not be combined with rho1() or rho2()"));
        }
        if rho1_opt.is_some() != rho2_opt.is_some() {
            return Err(crate::errors::rc_err(198, "rho1() and rho2() must be specified together"));
        }
        let (spec, qualifiers) = split_qualifiers(main)?;
        let spec = spec.trim();
        let zc = normal_inv_cdf(1.0 - (1.0 - level / 100.0) / 2.0);
        let lvl_txt = coef_table::fmt_level(level);

        let build_two_sample_table = |col_hdr: &str,
                                      lbl1: &str,
                                      lbl2: &str,
                                      n1: f64,
                                      n2: f64,
                                      p1: f64,
                                      p2: f64,
                                      se1: f64,
                                      se2: f64,
                                      se_diff: f64,
                                      se0: f64,
                                      cl_header: Option<String>|
         -> (HashMap<String, Cell>, String) {
            let diff = p1 - p2;
            let z = if se0 > 0.0 { diff / se0 } else { 0.0 };
            let p_l = normal_cdf(z);
            let p_u = 1.0 - p_l;
            let p_two = (2.0 * (1.0 - normal_cdf(z.abs()))).clamp(0.0, 1.0);
            let lb1 = p1 - zc * se1;
            let ub1 = p1 + zc * se1;
            let lb2 = p2 - zc * se2;
            let ub2 = p2 + zc * se2;
            let lb_diff = diff - zc * se_diff;
            let ub_diff = diff + zc * se_diff;

            let mut r_map = HashMap::new();
            r_map.insert("N_1".to_string(), Cell::Number(n1));
            r_map.insert("N_2".to_string(), Cell::Number(n2));
            r_map.insert("P_1".to_string(), Cell::Number(p1));
            r_map.insert("P_2".to_string(), Cell::Number(p2));
            r_map.insert("P_diff".to_string(), Cell::Number(diff));
            r_map.insert("se1".to_string(), Cell::Number(se1));
            r_map.insert("se2".to_string(), Cell::Number(se2));
            r_map.insert("se_diff".to_string(), Cell::Number(se_diff));
            r_map.insert("se_diff0".to_string(), Cell::Number(se0));
            r_map.insert("lb1".to_string(), Cell::Number(lb1));
            r_map.insert("ub1".to_string(), Cell::Number(ub1));
            r_map.insert("lb2".to_string(), Cell::Number(lb2));
            r_map.insert("ub2".to_string(), Cell::Number(ub2));
            r_map.insert("lb_diff".to_string(), Cell::Number(lb_diff));
            r_map.insert("ub_diff".to_string(), Cell::Number(ub_diff));
            r_map.insert("z".to_string(), Cell::Number(z));
            r_map.insert("p".to_string(), Cell::Number(p_two));
            r_map.insert("p_l".to_string(), Cell::Number(p_l));
            r_map.insert("p_u".to_string(), Cell::Number(p_u));
            r_map.insert("level".to_string(), Cell::Number(level));

            let header = cl_header.unwrap_or_else(|| {
                format!(
                    "Two-sample test of proportions                  {lbl1:>8}: Number of obs = {:>7}\n\
                                                                     {lbl2:>8}: Number of obs = {:>7}",
                    n1 as usize, n2 as usize
                )
            });
            let tbl = format!(
                "{header}\n\
                 ------------------------------------------------------------------------------\n\
                 {col_hdr:>12}          Mean   Std. err.      z    P>|z|     [{lvl_txt}% conf. interval]\n\
                 ------------------------------------------------------------------------------\n\
                 {lbl1:>12}   {:>10}  {:>10}                      {:>10}  {:>10}\n\
                 {lbl2:>12}   {:>10}  {:>10}                      {:>10}  {:>10}\n\
                 ------------------------------------------------------------------------------\n\
                         diff   {:>10}  {:>10}                      {:>10}  {:>10}\n\
                        under H0:          {:>10}   {z:>6.2}   {p_two:>6.3}\n\
                 ------------------------------------------------------------------------------\n\
                         diff = prop({lbl1}) - prop({lbl2})                               z = {z:>8.4}\n\
                   H0: diff = 0\n\
                 \n\
                     Ha: diff < 0                Ha: diff != 0                Ha: diff > 0\n\
                   Pr(Z < z) = {p_l:.4}          Pr(|Z| > |z|) = {p_two:.4}          Pr(Z > z) = {p_u:.4}",
                coef_table::fmt_g(p1, 9),
                coef_table::fmt_g(se1, 9),
                coef_table::fmt_g(lb1, 9),
                coef_table::fmt_g(ub1, 9),
                coef_table::fmt_g(p2, 9),
                coef_table::fmt_g(se2, 9),
                coef_table::fmt_g(lb2, 9),
                coef_table::fmt_g(ub2, 9),
                coef_table::fmt_g(diff, 9),
                coef_table::fmt_g(se_diff, 9),
                coef_table::fmt_g(lb_diff, 9),
                coef_table::fmt_g(ub_diff, 9),
                coef_table::fmt_g(se0, 9),
            );
            (r_map, tbl)
        };

        let (r_map, summary_line) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(dataset, &qualifiers)?;

            if let Some(gvar) = by_var {
                let col = dataset.column_index(spec)?;
                let gcol = dataset.column_index(&gvar)?;
                let gname = dataset.variables[gcol].name.clone();
                let cl_col = match &cluster_var {
                    Some(cv) => {
                        if rho_opt.is_none() && rho1_opt.is_none() {
                            return Err(crate::errors::rc_err(
                                198,
                                "cluster() requires rho() or both rho1() and rho2()",
                            ));
                        }
                        Some(dataset.column_index(cv)?)
                    }
                    None => None,
                };
                let mut groups: std::collections::BTreeMap<String, (f64, Vec<f64>, HashMap<String, usize>)> =
                    std::collections::BTreeMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel {
                        continue;
                    }
                    let Some(val) = dataset.rows[r][col].as_number() else {
                        continue;
                    };
                    let Some(gval) = dataset.rows[r][gcol].as_number() else {
                        continue;
                    };
                    let cl_key = if let Some(cc) = cl_col {
                        if dataset.rows[r][cc].is_missing() {
                            continue;
                        }
                        Some(format_cell_for_display(&dataset.rows[r][cc]))
                    } else {
                        None
                    };
                    let key = format!("{gval:020.6}");
                    let entry = groups
                        .entry(key)
                        .or_insert_with(|| (gval, Vec::new(), HashMap::new()));
                    entry.1.push(if val != 0.0 { 1.0 } else { 0.0 });
                    if let Some(ck) = cl_key {
                        *entry.2.entry(ck).or_insert(0) += 1;
                    }
                }
                if groups.len() != 2 {
                    return Err(format!(
                        "prtest by({gvar}): expected exactly 2 groups, found {}",
                        groups.len()
                    ));
                }
                let mut iter = groups.into_values();
                let (gv1, g1, cl1) = iter.next().unwrap();
                let (gv2, g2, cl2) = iter.next().unwrap();
                let n1 = g1.len() as f64;
                let n2 = g2.len() as f64;
                let p1 = g1.iter().sum::<f64>() / n1;
                let p2 = g2.iter().sum::<f64>() / n2;
                let p_pool = (g1.iter().sum::<f64>() + g2.iter().sum::<f64>()) / (n1 + n2);
                let lbl1 = coef_table::lookup_value_label(Some(dataset), &gname, &coef_table::fmt_g(gv1, 9))
                    .unwrap_or_else(|| coef_table::fmt_g(gv1, 9));
                let lbl2 = coef_table::lookup_value_label(Some(dataset), &gname, &coef_table::fmt_g(gv2, 9))
                    .unwrap_or_else(|| coef_table::fmt_g(gv2, 9));

                if let Some(cc) = cl_col {
                    let cl_name = dataset.variables[cc].name.clone();
                    let rho1 = rho_opt.or(rho1_opt).unwrap();
                    let rho2 = rho_opt.or(rho2_opt).unwrap();
                    let (k1, m1, cv1, c_adj1) = Self::cluster_adj_stats(&cl1, rho1)?;
                    let (k2, m2, cv2, c_adj2) = Self::cluster_adj_stats(&cl2, rho2)?;
                    let se1 = c_adj1 * (p1 * (1.0 - p1) / n1).sqrt();
                    let se2 = c_adj2 * (p2 * (1.0 - p2) / n2).sqrt();
                    let se_diff = (se1 * se1 + se2 * se2).sqrt();
                    let se0 = (p_pool * (1.0 - p_pool) * (c_adj1 * c_adj1 / n1 + c_adj2 * c_adj2 / n2)).sqrt();
                    let sz1_line = if cv1 < 1e-12 {
                        format!("  Cluster size       = {:>10}", coef_table::fmt_g(m1, 9))
                    } else {
                        format!("  Avg. cluster size  = {:>10.2}", m1)
                    };
                    let sz2_line = if cv2 < 1e-12 {
                        format!("  Cluster size       = {:>10}", coef_table::fmt_g(m2, 9))
                    } else {
                        format!("  Avg. cluster size  = {:>10.2}", m2)
                    };
                    let cv_row = if cv1 < 1e-12 && cv2 < 1e-12 {
                        String::new()
                    } else {
                        let c1_txt = if cv1 < 1e-12 {
                            "                                ".to_string()
                        } else {
                            format!("  CV cluster size    = {:>10.4}", cv1)
                        };
                        let c2_txt = if cv2 < 1e-12 {
                            String::new()
                        } else {
                            format!("  CV cluster size    = {:>10.4}", cv2)
                        };
                        format!("{c1_txt:<45}{c2_txt}\n")
                    };
                    let cl_hdr = format!(
                        "Two-sample test of proportions\n\
                         Cluster variable: {cl_name}\n\
                         Group: {lbl1:<38}Group: {lbl2}\n\
                         {}            Number of obs      = {:>10}\n\
                         {}            Number of clusters = {:>10}\n\
                         {}            {}\n\
                         {cv_row}\
                         {}            Intraclass corr.   = {:>10.4}",
                        format_args!("  Number of obs      = {:>10}", n1 as usize),
                        n2 as usize,
                        format_args!("  Number of clusters = {:>10}", k1),
                        k2,
                        sz1_line,
                        sz2_line.trim_start(),
                        format_args!("  Intraclass corr.   = {:>10.4}", rho1),
                        rho2,
                    );
                    let (mut r_map, tbl) = build_two_sample_table(
                        "Group",
                        &lbl1,
                        &lbl2,
                        n1,
                        n2,
                        p1,
                        p2,
                        se1,
                        se2,
                        se_diff,
                        se0,
                        Some(cl_hdr),
                    );
                    r_map.insert("K_1".to_string(), Cell::Number(k1 as f64));
                    r_map.insert("K_2".to_string(), Cell::Number(k2 as f64));
                    r_map.insert("M_1".to_string(), Cell::Number(m1));
                    r_map.insert("M_2".to_string(), Cell::Number(m2));
                    r_map.insert("rho1".to_string(), Cell::Number(rho1));
                    r_map.insert("rho2".to_string(), Cell::Number(rho2));
                    if let Some(rv) = rho_opt {
                        r_map.insert("rho".to_string(), Cell::Number(rv));
                    }
                    r_map.insert("CV_cluster1".to_string(), Cell::Number(cv1));
                    r_map.insert("CV_cluster2".to_string(), Cell::Number(cv2));
                    (r_map, tbl)
                } else {
                    let se1 = (p1 * (1.0 - p1) / n1).sqrt();
                    let se2 = (p2 * (1.0 - p2) / n2).sqrt();
                    let se_diff = (se1 * se1 + se2 * se2).sqrt();
                    let se0 = (p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2)).sqrt();
                    build_two_sample_table(
                        "Group", &lbl1, &lbl2, n1, n2, p1, p2, se1, se2, se_diff, se0, None,
                    )
                }
            } else if let Some(eq_pos) = spec.find("==") {
                let lhs = spec[..eq_pos].trim();
                let rhs = spec[eq_pos + 2..].trim();
                let col1 = dataset.column_index(lhs)?;
                let var1 = dataset.variables[col1].name.clone();
                if let Some(col2) = rhs.parse::<f64>().err().and_then(|_| dataset.column_index(rhs).ok()) {
                    if cluster_var.is_some() {
                        return Err(crate::errors::rc_err(
                            198,
                            "cluster() is not allowed with two-sample variable prtest",
                        ));
                    }
                    let var2 = dataset.variables[col2].name.clone();
                    let mut v1 = Vec::new();
                    let mut v2 = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        if let Some(v) = dataset.rows[r][col1].as_number() {
                            v1.push(if v != 0.0 { 1.0 } else { 0.0 });
                        }
                        if let Some(v) = dataset.rows[r][col2].as_number() {
                            v2.push(if v != 0.0 { 1.0 } else { 0.0 });
                        }
                    }
                    let n1 = v1.len() as f64;
                    let n2 = v2.len() as f64;
                    if n1 == 0.0 || n2 == 0.0 {
                        return Err(crate::errors::rc_err(2000, "no observations"));
                    }
                    let s1: f64 = v1.iter().sum();
                    let s2: f64 = v2.iter().sum();
                    let p1 = s1 / n1;
                    let p2 = s2 / n2;
                    let p_pool = (s1 + s2) / (n1 + n2);
                    let se1 = (p1 * (1.0 - p1) / n1).sqrt();
                    let se2 = (p2 * (1.0 - p2) / n2).sqrt();
                    let se_diff = (se1 * se1 + se2 * se2).sqrt();
                    let se0 = (p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2)).sqrt();
                    build_two_sample_table(
                        "Variable", &var1, &var2, n1, n2, p1, p2, se1, se2, se_diff, se0, None,
                    )
                } else {
                    if rho1_opt.is_some() || rho2_opt.is_some() {
                        return Err(crate::errors::rc_err(
                            198,
                            "rho1() and rho2() are only allowed with two-sample prtest, by()",
                        ));
                    }
                    let p0: f64 = rhs
                        .parse()
                        .map_err(|_| format!("invalid hypothesized proportion '{rhs}'"))?;
                    let cl_col = match &cluster_var {
                        Some(cv) => {
                            if rho_opt.is_none() {
                                return Err(crate::errors::rc_err(198, "cluster() requires rho()"));
                            }
                            Some(dataset.column_index(cv)?)
                        }
                        None => None,
                    };
                    let mut vals = Vec::new();
                    let mut cl_counts: HashMap<String, usize> = HashMap::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if !sel {
                            continue;
                        }
                        let Some(v) = dataset.rows[r][col1].as_number() else {
                            continue;
                        };
                        if let Some(cc) = cl_col {
                            if dataset.rows[r][cc].is_missing() {
                                continue;
                            }
                            *cl_counts
                                .entry(format_cell_for_display(&dataset.rows[r][cc]))
                                .or_insert(0) += 1;
                        }
                        vals.push(if v != 0.0 { 1.0 } else { 0.0 });
                    }
                    let n = vals.len() as f64;
                    if n == 0.0 {
                        return Err(crate::errors::rc_err(2000, "no observations"));
                    }
                    let p = vals.iter().sum::<f64>() / n;
                    let mut se0 = (p0 * (1.0 - p0) / n).sqrt();
                    let mut se_p = (p * (1.0 - p) / n).sqrt();
                    let mut r_map = HashMap::new();
                    let cl_hdr = if let Some(cc) = cl_col {
                        let cl_name = dataset.variables[cc].name.clone();
                        let rho = rho_opt.unwrap();
                        let (k, m_avg, cv, c_adj) = Self::cluster_adj_stats(&cl_counts, rho)?;
                        se0 *= c_adj;
                        se_p *= c_adj;
                        r_map.insert("K".to_string(), Cell::Number(k as f64));
                        r_map.insert("M".to_string(), Cell::Number(m_avg));
                        r_map.insert("rho".to_string(), Cell::Number(rho));
                        r_map.insert("CV_cluster".to_string(), Cell::Number(cv));
                        let sz_rows = if cv < 1e-12 {
                            format!(
                                "                                                        Cluster size       = {:>10}",
                                coef_table::fmt_g(m_avg, 9)
                            )
                        } else {
                            format!(
                                "                                                        Avg. cluster size  = {:>10.2}\n\
                                                                                         CV cluster size    = {:>10.4}",
                                m_avg, cv
                            )
                        };
                        format!(
                            "One-sample test of proportion                           Number of obs      = {:>10}\n\
                             Cluster variable: {cl_name:<38}Number of clusters = {:>10}\n\
                             {sz_rows}\n\
                                                                                     Intraclass corr.   = {:>10.4}",
                            coef_table::fmt_int_commas(n as usize),
                            k,
                            rho,
                        )
                    } else {
                        format!(
                            "One-sample test of proportion                   Number of obs = {:>10}",
                            coef_table::fmt_int_commas(n as usize)
                        )
                    };
                    let z = if se0 > 0.0 { (p - p0) / se0 } else { 0.0 };
                    let p_l = normal_cdf(z);
                    let p_u = 1.0 - p_l;
                    let p_two = (2.0 * (1.0 - normal_cdf(z.abs()))).clamp(0.0, 1.0);
                    let ci_lo = p - zc * se_p;
                    let ci_hi = p + zc * se_p;

                    r_map.insert("N".to_string(), Cell::Number(n));
                    r_map.insert("P".to_string(), Cell::Number(p));
                    r_map.insert("se".to_string(), Cell::Number(se_p));
                    r_map.insert("lb".to_string(), Cell::Number(ci_lo));
                    r_map.insert("ub".to_string(), Cell::Number(ci_hi));
                    r_map.insert("z".to_string(), Cell::Number(z));
                    r_map.insert("p".to_string(), Cell::Number(p_two));
                    r_map.insert("p_l".to_string(), Cell::Number(p_l));
                    r_map.insert("p_u".to_string(), Cell::Number(p_u));
                    r_map.insert("level".to_string(), Cell::Number(level));

                    let p0_txt = format!("{p0}");
                    let tbl = format!(
                        "{cl_hdr}\n\
                         \n\
                         Variable          Mean   Std. err.      [{lvl_txt}% conf. interval]\n\
                         ------------------------------------------------------------\n\
                         {var1:>8}   {:>10}  {:>10}      {:>10}  {:>10}\n\
                         \n\
                             p = proportion({var1})                               z = {z:>8.4}\n\
                         H0: p = {p0_txt}\n\
                         \n\
                             Ha: p < {p0_txt}               Ha: p != {p0_txt}               Ha: p > {p0_txt}\n\
                         Pr(Z < z) = {p_l:.4}         Pr(|Z| > |z|) = {p_two:.4}         Pr(Z > z) = {p_u:.4}",
                        coef_table::fmt_g(p, 9),
                        coef_table::fmt_g(se_p, 9),
                        coef_table::fmt_g(ci_lo, 9),
                        coef_table::fmt_g(ci_hi, 9),
                    );
                    (r_map, tbl)
                }
            } else {
                return Err("prtest requires 'var == #', 'var1 == var2', or ', by(groupvar)'".to_string());
            }
        };

        self.r_results = r_map;
        if !quiet {
            println!("{summary_line}");
        }
        Ok(())
    }

    pub(super) fn exec_codebook(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let show_all = split_option_tokens(options)
            .iter()
            .any(|o| matches!(o.to_ascii_lowercase().as_str(), "all" | "a" | "al"));
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let cols: Vec<usize> = if varlist_str.trim().is_empty() {
            (0..dataset.variables.len()).collect()
        } else {
            expand_varlist_columns(dataset, varlist_str.trim())?
        };
        let mask = self.selected_mask(dataset, &qualifiers)?;
        if quiet {
            return Ok(());
        }
        let n_sel = mask.iter().filter(|&&b| b).count();
        let dta_type_name = |vt: VariableType| -> String {
            match vt {
                VariableType::Byte => "Numeric (byte)".to_string(),
                VariableType::Int => "Numeric (int)".to_string(),
                VariableType::Long => "Numeric (long)".to_string(),
                VariableType::Float => "Numeric (float)".to_string(),
                VariableType::Double => "Numeric (double)".to_string(),
                VariableType::FixedString(n) => format!("String (str{n})"),
                VariableType::LongString => "String (strL)".to_string(),
            }
        };
        if show_all {
            println!("Dataset: {}", dataset.dataset_label);
            println!("  Number of variables:    {}", dataset.variables.len());
            println!("  Number of observations: {}", dataset.row_count());
            for ch in &dataset.characteristics {
                if matches!(
                    ch.target(),
                    dta::stata::dta::characteristic::CharacteristicTarget::Dataset
                ) && ch.name().starts_with("note")
                    && !ch.name().eq_ignore_ascii_case("note0")
                {
                    println!("  Note: {}", ch.value());
                }
            }
        }
        for col in cols {
            let meta = &dataset.variables[col];
            let mut std_missing = 0usize;
            let mut ext_missing = 0usize;
            let mut ext_codes: std::collections::BTreeMap<String, usize> =
                std::collections::BTreeMap::new();
            let mut unique: std::collections::HashSet<String> = std::collections::HashSet::new();
            let mut nums: Vec<f64> = Vec::new();
            for (r, &sel) in mask.iter().enumerate() {
                if !sel {
                    continue;
                }
                match &dataset.rows[r][col] {
                    Cell::Missing => std_missing += 1,
                    Cell::ExtendedMissing(m) => {
                        ext_missing += 1;
                        *ext_codes.entry(m.to_string()).or_insert(0) += 1;
                    }
                    Cell::Number(v) => {
                        let norm = if *v == 0.0 { 0.0 } else { *v };
                        nums.push(norm);
                        unique.insert(format!("{norm}"));
                    }
                    Cell::String(s) => {
                        if s.is_empty() {
                            std_missing += 1;
                        } else {
                            unique.insert(s.clone());
                        }
                    }
                }
            }
            println!(
                "-------------------------------------------------------------------------------"
            );
            println!("{}  {}", meta.name, meta.label);
            println!(
                "-------------------------------------------------------------------------------"
            );
            println!("                  Type: {}", dta_type_name(meta.storage_type));
            if !meta.value_label.is_empty() {
                println!("                 Label: {}", meta.value_label);
            }
            if !nums.is_empty() {
                let min = nums.iter().copied().fold(f64::INFINITY, f64::min);
                let max = nums.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                println!(
                    "                 Range: [{},{}]",
                    format_stata_number(min),
                    format_stata_number(max)
                );
            }
            println!(
                "         Unique values: {:<10}  Missing .: {}/{}",
                unique.len(),
                std_missing,
                n_sel
            );
            if ext_missing > 0 || !ext_codes.is_empty() {
                let n_mv_codes = ext_codes.len() + if std_missing > 0 { 1 } else { 0 };
                println!(
                    "       Unique mv codes: {:<10}  Missing .*: {}/{}",
                    n_mv_codes,
                    ext_missing,
                    n_sel
                );
            }
            if !nums.is_empty() {
                let n = nums.len() as f64;
                let mean = nums.iter().sum::<f64>() / n;
                let sd = if nums.len() > 1 {
                    (nums.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt()
                } else {
                    0.0
                };
                let fmt_stat = |v: f64| -> String {
                    if v.abs() >= 10_000.0 && v.abs() < 1e12 {
                        format!("{v:.0}")
                    } else {
                        coef_table::fmt_g(v, 7)
                    }
                };
                println!("                  Mean: {}", fmt_stat(mean));
                println!("             Std. dev.: {}", fmt_stat(sd));
            }
            let vl_opt = if !meta.value_label.is_empty() {
                dataset
                    .value_labels
                    .iter()
                    .find(|s| s.name() == meta.value_label)
            } else {
                None
            };
            let mut val_counts: Vec<(f64, usize)> = Vec::new();
            if (!meta.value_label.is_empty() || unique.len() <= 9) && !nums.is_empty() {
                nums.sort_by(|a, b| a.total_cmp(b));
                let mut cur = nums[0];
                let mut cnt = 1usize;
                for &v in &nums[1..] {
                    if v == cur {
                        cnt += 1;
                    } else {
                        val_counts.push((cur, cnt));
                        if val_counts.len() > 20 {
                            break;
                        }
                        cur = v;
                        cnt = 1;
                    }
                }
                if val_counts.len() <= 20 {
                    val_counts.push((cur, cnt));
                }
            }
            if (!meta.value_label.is_empty() || unique.len() <= 9) && !val_counts.is_empty() && val_counts.len() <= 20 {
                println!("            Tabulation: Freq.   Numeric  Label");
                for (val, cnt) in &val_counts {
                    let lbl = vl_opt
                        .and_then(|vl| {
                            if val.fract() == 0.0 && val.abs() < i32::MAX as f64 {
                                vl.entries()
                                    .iter()
                                    .find(|e| e.value() as f64 == *val)
                                    .map(|e| e.label().to_string())
                            } else {
                                None
                            }
                        })
                        .unwrap_or_default();
                    println!("                        {:>5}  {:>8}  {}", cnt, format_stata_number(*val), lbl);
                }
                if std_missing > 0 {
                    println!("                        {:>5}  {:>8}", std_missing, ".");
                }
                for (code, cnt) in &ext_codes {
                    println!("                        {:>5}  {:>8}", cnt, code);
                }
            }
            if let Some(vl) = vl_opt {
                let all_doc = nums.iter().all(|v| {
                    v.fract() == 0.0 && vl.entries().iter().any(|e| e.value() == *v as i32)
                });
                if all_doc {
                    println!(
                        "  {} is labeled and all values are documented in the label.",
                        meta.name
                    );
                }
            }
            // Variable notes
            for ch in &dataset.characteristics {
                if let dta::stata::dta::characteristic::CharacteristicTarget::Variable(vn) =
                    ch.target()
                {
                    if vn == &meta.name
                        && ch.name().starts_with("note")
                        && !ch.name().eq_ignore_ascii_case("note0")
                    {
                        println!("  Notes: {}", ch.value());
                    }
                }
            }
        }
        Ok(())
    }

    pub(super) fn exec_dtable(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let (varlist_str, qualifiers) = split_qualifiers(main)?;
        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(dataset, &qualifiers)?;
        let mut export_path: Option<PathBuf> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["export"]) {
                let (raw_file, _) = split_comma(&inner);
                let cleaned = strip_quotes(raw_file.trim());
                if !cleaned.is_empty() {
                    export_path = Some(self.resolve_path(cleaned)?);
                }
            }
        }
        let fmt_int_commas = |x: usize| -> String {
            let s = x.to_string();
            let mut out = String::new();
            let bytes = s.as_bytes();
            for (idx, &b) in bytes.iter().enumerate() {
                if idx > 0 && (bytes.len() - idx).is_multiple_of(3) {
                    out.push(',');
                }
                out.push(b as char);
            }
            out
        };
        let raw_tokens = split_names(varlist_str.trim());
        let has_factors = raw_tokens.iter().any(|t| {
            let tl = t.to_ascii_lowercase();
            tl.starts_with("i.") || tl.starts_with("ib")
        });
        let total_n = mask.iter().filter(|&&m| m).count();
        let mut lines = Vec::new();
        if has_factors && export_path.is_none() {
            lines.push(format!("{:<30} {:>16}", "", "Summary"));
            lines.push(format!("{:<30} {:>16}", "N", fmt_int_commas(total_n)));
            for tok in &raw_tokens {
                let is_fac = tok.to_ascii_lowercase().starts_with("i.")
                    || tok.to_ascii_lowercase().starts_with("ib");
                let vname = if let Some((_, rest)) = tok.split_once('.') {
                    if is_fac { rest } else { tok.as_str() }
                } else {
                    tok.as_str()
                };
                let col = dataset.column_index(vname)?;
                let var = &dataset.variables[col];
                let vlabel = if !var.label.is_empty() {
                    var.label.as_str()
                } else {
                    var.name.as_str()
                };
                if is_fac {
                    lines.push(vlabel.to_string());
                    let mut counts: std::collections::BTreeMap<i64, usize> =
                        std::collections::BTreeMap::new();
                    let mut n_nonmiss = 0usize;
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                *counts.entry(v.round() as i64).or_insert(0) += 1;
                                n_nonmiss += 1;
                            }
                        }
                    }
                    let lname = var.value_label.as_str();
                    for (code, cnt) in counts {
                        let lbl = if !lname.is_empty() {
                            dataset
                                .value_labels
                                .iter()
                                .find(|s| s.name() == lname)
                                .and_then(|s| s.entries().iter().find(|e| e.value() as i64 == code))
                                .map(|e| e.label().to_string())
                                .unwrap_or_else(|| code.to_string())
                        } else {
                            code.to_string()
                        };
                        let pct = if n_nonmiss > 0 {
                            100.0 * (cnt as f64) / (n_nonmiss as f64)
                        } else {
                            0.0
                        };
                        lines.push(format!(
                            "  {:<28} {:>8} ({:.1}%)",
                            lbl,
                            fmt_int_commas(cnt),
                            pct
                        ));
                    }
                } else {
                    let mut nums = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                nums.push(v);
                            }
                        }
                    }
                    let n = nums.len();
                    let mean = if n > 0 {
                        nums.iter().sum::<f64>() / n as f64
                    } else {
                        f64::NAN
                    };
                    let sd = if n > 1 {
                        (nums.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64)
                            .sqrt()
                    } else {
                        f64::NAN
                    };
                    lines.push(format!("{:<30} {:>8.3} ({:.3})", vlabel, mean, sd));
                }
            }
        } else {
            let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
            lines.push(format!("{:<20} {:>10} {:>12} {:>12}", "Variable", "N", "Mean", "SD"));
            for col in cols {
                let mut nums = Vec::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if sel {
                        if let Some(v) = dataset.rows[r][col].as_number() {
                            nums.push(v);
                        }
                    }
                }
                let n = nums.len();
                let mean = if n > 0 {
                    nums.iter().sum::<f64>() / n as f64
                } else {
                    f64::NAN
                };
                let sd = if n > 1 {
                    (nums.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1) as f64).sqrt()
                } else {
                    f64::NAN
                };
                lines.push(format!(
                    "{:<20} {:>10} {:>12.4} {:>12.4}",
                    dataset.variables[col].name, n, mean, sd
                ));
            }
        }
        let content = lines.join("\n") + "\n";
        if let Some(path) = export_path {
            let ext = path
                .extension()
                .and_then(|e| e.to_str())
                .map(|s| s.to_ascii_lowercase())
                .unwrap_or_default();
            if ext == "xlsx" {
                let mut wb = rust_xlsxwriter::Workbook::new();
                let ws = wb.add_worksheet();
                ws.write_string(0, 0, "Variable").map_err(|e| e.to_string())?;
                ws.write_string(0, 1, "N").map_err(|e| e.to_string())?;
                ws.write_string(0, 2, "Mean").map_err(|e| e.to_string())?;
                ws.write_string(0, 3, "SD").map_err(|e| e.to_string())?;
                let cols_re = expand_varlist_columns(dataset, varlist_str.trim())?;
                for (r_idx, col) in cols_re.iter().enumerate() {
                    let row_num = (r_idx + 1) as u32;
                    let mut nums = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(v) = dataset.rows[r][*col].as_number() {
                                nums.push(v);
                            }
                        }
                    }
                    let n = nums.len();
                    ws.write_string(row_num, 0, &dataset.variables[*col].name)
                        .map_err(|e| e.to_string())?;
                    ws.write_number(row_num, 1, n as f64)
                        .map_err(|e| e.to_string())?;
                    if n > 0 {
                        let mean = nums.iter().sum::<f64>() / n as f64;
                        ws.write_number(row_num, 2, mean).map_err(|e| e.to_string())?;
                        if n > 1 {
                            let sd = (nums.iter().map(|x| (x - mean).powi(2)).sum::<f64>()
                                / (n - 1) as f64)
                                .sqrt();
                            ws.write_number(row_num, 3, sd).map_err(|e| e.to_string())?;
                        }
                    }
                }
                wb.save(&path)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
            } else if ext == "docx" {
                let mut rows_docx: Vec<Vec<String>> = Vec::new();
                let cols_re = expand_varlist_columns(dataset, varlist_str.trim())?;
                for col in cols_re {
                    let mut nums = Vec::new();
                    for (r, &sel) in mask.iter().enumerate() {
                        if sel {
                            if let Some(v) = dataset.rows[r][col].as_number() {
                                nums.push(v);
                            }
                        }
                    }
                    let n = nums.len();
                    let mean_s = if n > 0 {
                        format!("{:.4}", nums.iter().sum::<f64>() / n as f64)
                    } else {
                        String::new()
                    };
                    let sd_s = if n > 1 {
                        let m = nums.iter().sum::<f64>() / n as f64;
                        format!(
                            "{:.4}",
                            (nums.iter().map(|x| (x - m).powi(2)).sum::<f64>() / (n - 1) as f64)
                                .sqrt()
                        )
                    } else {
                        String::new()
                    };
                    rows_docx.push(vec![
                        dataset.variables[col].name.clone(),
                        n.to_string(),
                        mean_s,
                        sd_s,
                    ]);
                }
                write_table_docx(
                    &path,
                    None,
                    &[
                        "Variable".to_string(),
                        "N".to_string(),
                        "Mean".to_string(),
                        "SD".to_string(),
                    ],
                    &rows_docx,
                    None,
                )?;
            } else if matches!(ext.as_str(), "pdf" | "xls") {
                return Err(format!(
                    "dtable export format '.{ext}' is not supported (supported: .xlsx, .docx, .txt, .md, .tex, .csv, .html)"
                ));
            } else {
                fs::write(&path, &content)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
            }
        }
        if !quiet {
            print!("{content}");
        }
        Ok(())
    }

    pub(super) fn exec_etable(&self, rest: &str, quiet: bool) -> Result<(), String> {
        let (_main, options) = split_comma(rest);
        let mut est_names: Vec<String> = Vec::new();
        let mut export_path: Option<PathBuf> = None;
        let mut export_replace = false;
        let mut mstats: Vec<String> = Vec::new();
        let mut showstars = false;
        let mut showstarsnote = false;
        let mut showeq = false;
        let mut col_index = false;
        let mut show_ci = false;
        let mut title: Option<String> = None;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if low == "showstars" {
                showstars = true;
            } else if low == "showstarsnote" {
                showstarsnote = true;
            } else if low == "showeq" {
                showeq = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["column", "col"]) {
                col_index = inner.trim().eq_ignore_ascii_case("index");
            } else if let Some(inner) = parse_paren_option(&opt, &["cstat"]) {
                if inner.to_ascii_lowercase().contains("_r_ci") {
                    show_ci = true;
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["estimates", "estimate"]) {
                est_names = split_names(&inner);
            } else if let Some(inner) = parse_paren_option(&opt, &["mstat"]) {
                mstats.push(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["title"]) {
                title = Some(strip_quotes(inner.trim()).to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["export"]) {
                let (raw_file, eopts) = split_comma(&inner);
                export_replace = eopts.to_ascii_lowercase().contains("replace");
                let cleaned = strip_quotes(raw_file.trim());
                if !cleaned.is_empty() {
                    export_path = Some(self.resolve_path(cleaned)?);
                }
            }
        }
        let mut regs: Vec<(&str, &crate::regression::FittedRegression)> = Vec::new();
        if est_names.is_empty() {
            let last = self
                .last_regression
                .as_ref()
                .ok_or_else(|| rc_err(301, "last estimates not found"))?;
            regs.push((last.depvar_name.as_str(), last));
        } else {
            for name in &est_names {
                let reg = self
                    .stored_estimates
                    .get(name)
                    .ok_or_else(|| format!("etable: stored estimation '{name}' not found"))?;
                regs.push((name.as_str(), reg));
            }
        }

        // Collect union of parameter names across all models (keeping _cons last)
        let mut all_params: Vec<String> = Vec::new();
        let mut has_cons = false;
        for &(_, reg) in &regs {
            for pname in reg.param_names() {
                if pname == "_cons" {
                    has_cons = true;
                } else if !all_params.contains(&pname) {
                    all_params.push(pname);
                }
            }
        }
        if has_cons {
            all_params.push("_cons".to_string());
        }

        let fmt_coef = |reg: &crate::regression::FittedRegression, idx: usize| -> String {
            let b = reg.coefs[idx];
            let se = reg.ses[idx];
            let stars = if showstars && se > 0.0 && se.is_finite() {
                let t = (b / se).abs();
                let p = if reg.df_r > 0 {
                    crate::regression::t_two_sided_p(t, reg.df_r as f64)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(t))
                };
                if p < 0.01 {
                    "**"
                } else if p < 0.05 {
                    "*"
                } else {
                    ""
                }
            } else {
                ""
            };
            format!("{b:.4}{stars}")
        };

        let mut lines = Vec::new();
        if let Some(ref t) = title {
            lines.push(t.clone());
        }
        for &(name, reg) in &regs {
            lines.push(format!("=== {name} (N = {}) ===", reg.n_obs));
            for (idx, pname) in reg.param_names().iter().enumerate() {
                lines.push(format!(
                    "  {pname:<16} {:>10} ({:.4})",
                    fmt_coef(reg, idx),
                    reg.ses[idx]
                ));
            }
        }
        const STARS_NOTE: &str = "** p<.01, * p<.05";
        if showstarsnote {
            lines.push(STARS_NOTE.to_string());
        }
        let content = lines.join("\n") + "\n";

        if let Some(path) = export_path {
            if path.exists() && !export_replace {
                return Err(format!(
                    "file {} already exists; specify replace",
                    path.display()
                ));
            }
            let ext = path
                .extension()
                .and_then(|e| e.to_str())
                .map(|s| s.to_ascii_lowercase())
                .unwrap_or_default();
            if ext == "xlsx" {
                let mut wb = rust_xlsxwriter::Workbook::new();
                let ws = wb.add_worksheet();
                let mut row_out: u32 = 0;
                if let Some(ref t) = title {
                    ws.write_string(row_out, 0, t).map_err(|e| e.to_string())?;
                    row_out += 1;
                }
                for (c_idx, &(name, reg)) in regs.iter().enumerate() {
                    let hdr = format!("{name} ({})", reg.depvar_name);
                    ws.write_string(row_out, (c_idx + 1) as u16, &hdr)
                        .map_err(|e| e.to_string())?;
                }
                row_out += 1;
                for pname in &all_params {
                    ws.write_string(row_out, 0, pname)
                        .map_err(|e| e.to_string())?;
                    for (c_idx, &(_, reg)) in regs.iter().enumerate() {
                        let pnames = reg.param_names();
                        if let Some(idx) = pnames.iter().position(|p| p == pname) {
                            ws.write_string(row_out, (c_idx + 1) as u16, fmt_coef(reg, idx))
                                .map_err(|e| e.to_string())?;
                            ws.write_string(
                                row_out + 1,
                                (c_idx + 1) as u16,
                                format!("({:.4})", reg.ses[idx]),
                            )
                            .map_err(|e| e.to_string())?;
                        }
                    }
                    row_out += 2;
                }
                let eff_mstats: Vec<&str> = if mstats.is_empty() {
                    vec!["N"]
                } else {
                    mstats.iter().map(String::as_str).collect()
                };
                for ms in eff_mstats {
                    let label = match ms {
                        "N" => "Number of observations",
                        "r2" => "R-squared",
                        "r2_a" => "Adjusted R-squared",
                        other => other,
                    };
                    ws.write_string(row_out, 0, label)
                        .map_err(|e| e.to_string())?;
                    for (c_idx, &(_, reg)) in regs.iter().enumerate() {
                        let val_opt = match ms {
                            "N" => Some(reg.n_obs as f64),
                            "r2" => Some(reg.r2),
                            "r2_a" => Some(reg.r2_a),
                            "rmse" => Some(reg.rmse),
                            "F" => reg.f_stat,
                            "ll" => reg.ll,
                            _ => None,
                        };
                        if let Some(v) = val_opt {
                            ws.write_number(row_out, (c_idx + 1) as u16, v)
                                .map_err(|e| e.to_string())?;
                        }
                    }
                    row_out += 1;
                }
                if showstarsnote {
                    ws.write_string(row_out, 0, STARS_NOTE)
                        .map_err(|e| e.to_string())?;
                }
                if let Some(parent) = path.parent() {
                    if !parent.as_os_str().is_empty() {
                        let _ = fs::create_dir_all(parent);
                    }
                }
                wb.save(&path)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
            } else if ext == "docx" {
                let mut headers = vec![String::new()];
                for &(name, reg) in &regs {
                    headers.push(format!("{name} ({})", reg.depvar_name));
                }
                let mut rows_docx: Vec<Vec<String>> = Vec::new();
                for pname in &all_params {
                    let mut coef_row = vec![pname.clone()];
                    let mut se_row = vec![String::new()];
                    for &(_, reg) in &regs {
                        let pnames = reg.param_names();
                        if let Some(idx) = pnames.iter().position(|p| p == pname) {
                            coef_row.push(fmt_coef(reg, idx));
                            se_row.push(format!("({:.4})", reg.ses[idx]));
                        } else {
                            coef_row.push(String::new());
                            se_row.push(String::new());
                        }
                    }
                    rows_docx.push(coef_row);
                    rows_docx.push(se_row);
                }
                let eff_mstats: Vec<&str> = if mstats.is_empty() {
                    vec!["N"]
                } else {
                    mstats.iter().map(String::as_str).collect()
                };
                for ms in eff_mstats {
                    let label = match ms {
                        "N" => "Number of observations",
                        "r2" => "R-squared",
                        "r2_a" => "Adjusted R-squared",
                        other => other,
                    };
                    let mut mrow = vec![label.to_string()];
                    for &(_, reg) in &regs {
                        let s = match ms {
                            "N" => reg.n_obs.to_string(),
                            "r2" => format!("{:.4}", reg.r2),
                            "r2_a" => format!("{:.4}", reg.r2_a),
                            "rmse" => format!("{:.4}", reg.rmse),
                            "F" => reg.f_stat.map(|v| format!("{v:.4}")).unwrap_or_default(),
                            "ll" => reg.ll.map(|v| format!("{v:.4}")).unwrap_or_default(),
                            _ => String::new(),
                        };
                        mrow.push(s);
                    }
                    rows_docx.push(mrow);
                }
                let note = if showstarsnote {
                    Some(STARS_NOTE)
                } else {
                    None
                };
                write_table_docx(&path, title.as_deref(), &headers, &rows_docx, note)?;
            } else if matches!(ext.as_str(), "pdf" | "xls") {
                return Err(format!(
                    "etable export format '.{ext}' is not supported (supported: .xlsx, .docx, .txt, .md, .tex, .csv, .html)"
                ));
            } else {
                fs::write(&path, &content)
                    .map_err(|err| format!("{}: {err}", path.display()))?;
            }
        }
        if !quiet {
            let ds_opt = self.dataset.as_ref();
            let var_label_of = |vname: &str| -> String {
                if vname == "_cons" {
                    return "Intercept".to_string();
                }
                if let Some(ds) = ds_opt {
                    if let Ok(c) = ds.column_index(vname) {
                        let lbl = ds.variables[c].label.trim();
                        if !lbl.is_empty() {
                            return lbl.to_string();
                        }
                    }
                }
                vname.to_string()
            };
            let star_suffix = |reg: &crate::regression::FittedRegression, idx: usize| -> &'static str {
                if !showstars {
                    return "";
                }
                let (b, se) = (reg.coefs[idx], reg.ses[idx]);
                if se <= 0.0 || !se.is_finite() {
                    return "";
                }
                let t = (b / se).abs();
                let p = if reg.df_r > 0 {
                    crate::regression::t_two_sided_p(t, reg.df_r as f64)
                } else {
                    2.0 * (1.0 - crate::regression::normal_cdf(t))
                };
                if p < 0.01 { " **" } else if p < 0.05 { " *" } else { "" }
            };
            if let Some(ref t) = title {
                println!("{t}");
            }
            if showeq && regs.len() == 1 && regs[0].1.param_names().iter().any(|p| p.contains(':')) {
                let reg = regs[0].1;
                let pnames = reg.param_names();
                let mut eqs: Vec<String> = Vec::new();
                for p in &pnames {
                    if let Some((eq, _)) = p.split_once(':') {
                        if !eqs.iter().any(|e| e == eq) {
                            eqs.push(eq.to_string());
                        }
                    }
                }
                let mut terms: Vec<String> = Vec::new();
                for p in &pnames {
                    if let Some((_, v)) = p.split_once(':') {
                        if v != "_cons" && !terms.iter().any(|x| x == v) {
                            terms.push(v.to_string());
                        }
                    }
                }
                if pnames.iter().any(|p| p.ends_with(":_cons")) {
                    terms.push("_cons".to_string());
                }
                for (ei, eq) in eqs.iter().enumerate() {
                    println!("{}", var_label_of(eq));
                    for tm in &terms {
                        let key = format!("{eq}:{tm}");
                        if let Some(idx) = pnames.iter().position(|p| p == &key) {
                            println!("{:<26} {:>14}", var_label_of(tm), format!("{:.3}{}", reg.coefs[idx], star_suffix(reg, idx)));
                            println!("{:<26} {:>14}", "", format!("({:.3})", reg.ses[idx]));
                        }
                    }
                    let _ = ei;
                }
                println!("{:<26} {:>14}", "Number of observations", reg.n_obs);
            } else {
                let mut hdr = format!("{:<26}", "");
                for (ci, &(nm, reg)) in regs.iter().enumerate() {
                    let col_lbl = if col_index {
                        format!("{}", ci + 1)
                    } else if est_names.is_empty() {
                        reg.depvar_name.clone()
                    } else {
                        nm.to_string()
                    };
                    hdr.push_str(&format!(" {:>16}", col_lbl));
                }
                println!("{hdr}");
                let mut last_fvar = String::new();
                for pname in &all_params {
                    let row_lbl = if let Some((lvl_s, vname)) = pname.split_once('.') {
                        if !pname.contains('#') {
                            let code = lvl_s.trim_end_matches(['b', 'n', 'o']);
                            if vname != last_fvar {
                                println!("{}", var_label_of(vname));
                                last_fvar = vname.to_string();
                            }
                            format!("  {}", super::coef_table::lookup_value_label(ds_opt, vname, code).unwrap_or_else(|| code.to_string()))
                        } else {
                            last_fvar.clear();
                            pname.clone()
                        }
                    } else {
                        last_fvar.clear();
                        var_label_of(pname)
                    };
                    let mut row_b = format!("{row_lbl:<26}");
                    let mut row_s = format!("{:<26}", "");
                    for &(_, reg) in &regs {
                        let pnames = reg.param_names();
                        if let Some(idx) = pnames.iter().position(|p| p == pname) {
                            let cell_b = format!("{:.3}{}", reg.coefs[idx], star_suffix(reg, idx));
                            row_b.push_str(&format!(" {:>16}", cell_b));
                            if show_ci {
                                let crit = if reg.df_r > 0 {
                                    crate::regression::t_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0, reg.df_r as f64)
                                } else {
                                    crate::regression::normal_inv_cdf(1.0 - (1.0 - self.level / 100.0) / 2.0)
                                };
                                let lo = reg.coefs[idx] - crit * reg.ses[idx];
                                let hi = reg.coefs[idx] + crit * reg.ses[idx];
                                row_s.push_str(&format!(" {:>16}", format!("[{:.1}, {:>4.1}]", lo, hi)));
                            } else {
                                row_s.push_str(&format!(" {:>16}", format!("({:.3})", reg.ses[idx])));
                            }
                        } else {
                            row_b.push_str(&format!(" {:>16}", ""));
                            row_s.push_str(&format!(" {:>16}", ""));
                        }
                    }
                    println!("{row_b}");
                    println!("{row_s}");
                }
                let eff_mstats: Vec<&str> = if mstats.is_empty() {
                    vec!["N"]
                } else {
                    mstats.iter().map(String::as_str).collect()
                };
                for ms in eff_mstats {
                    let lbl = match ms {
                        "N" => "Number of observations",
                        "r2" => "R-squared",
                        "r2_a" => "Adjusted R-squared",
                        other => other,
                    };
                    let mut mrow = format!("{lbl:<26}");
                    for &(_, reg) in &regs {
                        let s = match ms {
                            "N" => reg.n_obs.to_string(),
                            "r2" => format!("{:.2}", reg.r2),
                            "r2_a" => format!("{:.2}", reg.r2_a),
                            "rmse" => format!("{:.2}", reg.rmse),
                            "F" => reg.f_stat.map(|v| format!("{v:.2}")).unwrap_or_default(),
                            "ll" => reg.ll.map(|v| format!("{v:.2}")).unwrap_or_default(),
                            _ => String::new(),
                        };
                        mrow.push_str(&format!(" {:>16}", s));
                    }
                    println!("{mrow}");
                }
                if showstarsnote {
                    println!("{STARS_NOTE}");
                }
            }
        }
        Ok(())
    }

    /// `[XT] xtdescribe [if] [in] [, patterns(#) width(#) i(varname) t(varname)]`: describe participation pattern of panel data.
    pub(super) fn exec_xtdescribe(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest.trim());
        let mut pvar_opt: Option<String> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["i"]) {
                pvar_opt = Some(inner.trim().to_string());
            } else if parse_paren_option(&opt, &["patterns", "p", "width", "w", "t"]).is_some() {
                // accepted display / time-var options
            } else {
                return Err(rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let pvar = pvar_opt
            .or_else(|| self.panel_var.clone())
            .ok_or_else(|| rc_err(459, "panel variable not set; use xtset varname"))?;
        let (_, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let pcol = ds.column_index(&pvar)?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let mut counts: HashMap<KeyVal, usize> = HashMap::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel || ds.rows[r][pcol].is_missing() {
                continue;
            }
            *counts.entry(KeyVal::from_cell(&ds.rows[r][pcol])).or_insert(0) += 1;
        }
        let mut t_lens: Vec<f64> = counts.values().map(|&c| c as f64).collect();
        t_lens.sort_by(|a, b| a.total_cmp(b));
        let n_panels = t_lens.len();
        let total_obs: f64 = t_lens.iter().sum();
        self.r_results.clear();
        self.r_results
            .insert("N".to_string(), Cell::Number(n_panels as f64));
        self.r_results
            .insert("sum".to_string(), Cell::Number(total_obs));
        if !t_lens.is_empty() {
            let stats = summary_stats(&t_lens, None, None);
            self.r_results.insert("min".to_string(), Cell::Number(stats.min));
            self.r_results.insert("max".to_string(), Cell::Number(stats.max));
            self.r_results.insert("mean".to_string(), Cell::Number(stats.mean));
            if let Some(v) = stats.var {
                self.r_results.insert("sd".to_string(), Cell::Number(v.sqrt()));
            }
            for &(p, key) in &[
                (5.0, "p5"),
                (25.0, "p25"),
                (50.0, "p50"),
                (75.0, "p75"),
                (95.0, "p95"),
            ] {
                self.r_results
                    .insert(key.to_string(), Cell::Number(stata_percentile(&t_lens, p)));
            }
            if !quiet {
                println!(
                    "{pvar}: n = {n_panels}, T_i: min = {:.0}, mean = {:.2}, max = {:.0}",
                    stats.min, stats.mean, stats.max
                );
            }
        }
        Ok(())
    }

    pub(super) fn exec_tabstat(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut stats: Vec<String> = vec!["mean".to_string()];
        let mut by_var: Option<String> = None;
        let mut nototal = false;
        let mut include_missing = false;
        let mut save_mats = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["statistics", "stats", "stat", "s"]) {
                stats = split_names(&inner)
                    .into_iter()
                    .map(|s| s.to_ascii_lowercase())
                    .collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner);
            } else if opt.eq_ignore_ascii_case("nototal") {
                nototal = true;
            } else if opt.eq_ignore_ascii_case("missing") || opt.eq_ignore_ascii_case("miss") {
                include_missing = true;
            } else if opt.eq_ignore_ascii_case("save") {
                save_mats = true;
            } else if opt.eq_ignore_ascii_case("long")
                || opt.eq_ignore_ascii_case("longstub")
                || opt.eq_ignore_ascii_case("format")
                || opt.eq_ignore_ascii_case("noseparator")
                || opt.eq_ignore_ascii_case("casewise")
                || parse_paren_option(&opt, &["format", "f", "fmt", "columns", "col", "c", "varwidth", "labelwidth"]).is_some()
            {
                // accepted display options
            } else {
                return Err(format!("tabstat option is not implemented: {opt}"));
            }
        }
        let _ = save_mats;
        let (main_nw, _weight_raw) = split_weight_clause(main)?;
        let (varlist_str, qualifiers) = split_qualifiers(&main_nw)?;
        let (cols, col_names, groups, all_rows) = {
            let dataset = self
                .dataset
                .as_ref()
                .ok_or_else(|| "no data in memory".to_string())?;
            let cols = expand_varlist_columns(dataset, varlist_str.trim())?;
            if cols.is_empty() {
                return Err("tabstat requires a varlist".to_string());
            }
            let col_names: Vec<String> = cols
                .iter()
                .map(|&c| dataset.variables[c].name.clone())
                .collect();
            let mask = self.selected_mask(dataset, &qualifiers)?;
            let all_rows: Vec<usize> = (0..dataset.row_count()).filter(|&r| mask[r]).collect();
            let groups: Vec<(String, Vec<usize>)> = if let Some(ref gvar) = by_var {
                let gcol = dataset.column_index(gvar)?;
                let mut map: std::collections::BTreeMap<String, Vec<usize>> =
                    std::collections::BTreeMap::new();
                for (r, &sel) in mask.iter().enumerate() {
                    if !sel || (!include_missing && dataset.rows[r][gcol].is_missing()) {
                        continue;
                    }
                    let key = format_cell_for_display(&dataset.rows[r][gcol]);
                    map.entry(key).or_default().push(r);
                }
                map.into_iter().collect()
            } else {
                Vec::new()
            };
            (cols, col_names, groups, all_rows)
        };

        let build_stat_matrix = |rows: &[usize]| -> Result<StataMatrix, String> {
            let dataset = self.dataset.as_ref().unwrap();
            let mut data = Vec::with_capacity(stats.len() * cols.len());
            for stat in &stats {
                for &c in &cols {
                    let cells: Vec<&Cell> = rows.iter().map(|&r| &dataset.rows[r][c]).collect();
                    let val = compute_tabstat_value(stat, &cells)?;
                    data.push(val.as_number().unwrap_or(f64::NAN));
                }
            }
            Ok(StataMatrix {
                rows: stats.len(),
                cols: cols.len(),
                data,
                row_names: stats.clone(),
                col_names: col_names.clone(),
                row_eqs: Vec::new(),
                col_eqs: Vec::new(),
            })
        };

        self.r_results.clear();
        self.r_matrices.clear();
        let total_mat = build_stat_matrix(&all_rows)?;
        if !nototal || by_var.is_none() {
            self.r_matrices.insert("StatTotal".to_string(), total_mat.clone());
        }
        let mut group_mats: Vec<(String, StataMatrix)> = Vec::with_capacity(groups.len());
        for (idx, (glabel, rows)) in groups.iter().enumerate() {
            let m = build_stat_matrix(rows)?;
            self.r_matrices.insert(format!("Stat{}", idx + 1), m.clone());
            self.r_results
                .insert(format!("name{}", idx + 1), Cell::String(glabel.clone()));
            group_mats.push((glabel.clone(), m));
        }

        if quiet {
            return Ok(());
        }

        let ds_ref_opt = self.dataset.as_ref();
        let fmt_tabstat_label = |raw: &str| -> String {
            match raw.to_ascii_lowercase().as_str() {
                "mean" => "Mean".to_string(),
                "sd" => "SD".to_string(),
                "min" => "Min".to_string(),
                "max" => "Max".to_string(),
                "n" | "count" => "N".to_string(),
                "sum" => "Sum".to_string(),
                "median" | "p50" => "p50".to_string(),
                "iqr" | "q" => "IQR".to_string(),
                other => other.to_string(),
            }
        };
        let fmt_tabstat_val = |v: f64, cname: &str| -> String {
            if !v.is_finite() {
                return ".".to_string();
            }
            let use_format = options.to_ascii_lowercase().contains("format");
            let (width, use_comma) = if use_format {
                let vfmt = ds_ref_opt
                    .and_then(|ds| ds.variable_index(cname).map(|c| ds.variables[c].format.as_str()))
                    .unwrap_or("%9.0g");
                let w: usize = vfmt
                    .trim_start_matches('%')
                    .trim_start_matches('-')
                    .split('.')
                    .next()
                    .and_then(|p| p.parse().ok())
                    .unwrap_or(9);
                (w.clamp(6, 12), vfmt.ends_with('c'))
            } else {
                (9, false)
            };
            let s = if use_comma && v.abs() >= 1000.0 {
                // Reserve one position for the thousands comma in `%8.0gc`-style output
                coef_table::fmt_g(v, width.saturating_sub(1).max(6))
            } else {
                coef_table::fmt_g(v, width)
            };
            if use_comma {
                if let Some((int_p, frac_p)) = s.split_once('.') {
                    if let Ok(iv) = int_p.parse::<usize>() {
                        return format!("{}.{}", coef_table::fmt_int_commas(iv), frac_p);
                    }
                } else if let Ok(iv) = s.parse::<usize>() {
                    return coef_table::fmt_int_commas(iv);
                }
            }
            s
        };
        if by_var.is_some() && total_mat.rows == 1 {
            let bv = by_var.as_deref().unwrap_or("");
            print!("{:>12}  ", bv);
            for cname in &total_mat.col_names {
                print!(" {:>11}", cname);
            }
            println!();
            for (glabel, m) in &group_mats {
                let disp = coef_table::lookup_value_label(ds_ref_opt, bv, glabel)
                    .unwrap_or_else(|| glabel.clone());
                print!("{disp:>12}  ");
                for c in 0..m.cols {
                    print!(" {:>11}", fmt_tabstat_val(m.get(0, c), &m.col_names[c]));
                }
                println!();
            }
            if !nototal {
                print!("{:>12}  ", "Total");
                for c in 0..total_mat.cols {
                    print!(" {:>11}", fmt_tabstat_val(total_mat.get(0, c), &total_mat.col_names[c]));
                }
                println!();
            }
            return Ok(());
        }
        let print_mat = |label: &str, mat: &StataMatrix| {
            let disp_label = if let Some(ref bv) = by_var {
                coef_table::lookup_value_label(ds_ref_opt, bv, label)
                    .unwrap_or_else(|| label.to_string())
            } else {
                label.to_string()
            };
            println!("{disp_label}");
            print!("{:>12}  ", "stats");
            for cname in &mat.col_names {
                print!(" {:>11}", cname);
            }
            println!();
            for (r, stat) in mat.row_names.iter().enumerate() {
                print!("{:>12}  ", fmt_tabstat_label(stat));
                for c in 0..mat.cols {
                    let v = mat.get(r, c);
                    print!(" {:>11}", fmt_tabstat_val(v, &mat.col_names[c]));
                }
                println!();
            }
        };

        if by_var.is_some() {
            for (glabel, m) in &group_mats {
                print_mat(glabel, m);
            }
            if !nototal {
                print_mat("Total", &total_mat);
            }
        } else {
            print_mat("Total", &total_mat);
        }
        Ok(())
    }

    /// Stata 17-19 `[R] table`: flexible 1-way / 2-way summary tables
    /// `table rowvar [colvar] [if] [in] [, statistic(stat [var]) ... nformat(%fmt) nototals]`.
    pub(super) fn exec_table(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main_raw, options) = split_comma(rest);
        let (main_no_wt, _wt) = split_weight_clause(main_raw.trim())?;
        let (varlist_raw, qualifiers) = split_qualifiers(&main_no_wt)?;
        let dim_vars: Vec<String> = split_names(&varlist_raw)
            .into_iter()
            .map(|s| s.trim_matches(|c| c == '(' || c == ')').to_string())
            .filter(|s| !s.is_empty())
            .collect();

        let mut stat_specs: Vec<(String, Option<String>)> = Vec::new();
        let mut nfmt: Option<String> = None;
        let mut nototals = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["statistic", "stat", "stats"]) {
                let parts = split_names(&inner);
                if let Some((st, rest_vars)) = parts.split_first() {
                    let st_low = st.to_ascii_lowercase();
                    if rest_vars.is_empty() {
                        stat_specs.push((st_low, None));
                    } else {
                        for v in rest_vars {
                            stat_specs.push((st_low.clone(), Some(v.clone())));
                        }
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["nformat", "format"]) {
                let f = strip_quotes(inner.trim()).split_whitespace().next().unwrap_or("");
                if !f.is_empty() {
                    nfmt = Some(f.to_string());
                }
            } else if opt.eq_ignore_ascii_case("nototals") || opt.eq_ignore_ascii_case("nototal") {
                nototals = true;
            } else if parse_paren_option(
                &opt,
                &["totals", "sformat", "name", "style", "command", "title"],
            )
            .is_some()
                || opt.eq_ignore_ascii_case("replace")
                || opt.eq_ignore_ascii_case("append")
                || opt.eq_ignore_ascii_case("zerocounts")
                || opt.eq_ignore_ascii_case("missing")
            {
                // accepted formatting/metadata options
            } else {
                return Err(rc_err(198, format!("table option is not implemented: {opt}")));
            }
        }
        if stat_specs.is_empty() {
            stat_specs.push(("frequency".to_string(), None));
        }

        let dataset = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(dataset, &qualifiers)?;

        let row_col = dim_vars
            .first()
            .map(|n| dataset.column_index(n))
            .transpose()?;
        let col_col = dim_vars
            .get(1)
            .map(|n| dataset.column_index(n))
            .transpose()?;

        let mut row_keys: Vec<Cell> = Vec::new();
        let mut col_keys: Vec<Cell> = Vec::new();
        for (r, &sel) in mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if let Some(rc) = row_col {
                let c = &dataset.rows[r][rc];
                if !c.is_missing() && !row_keys.iter().any(|k| compare_cells(k, c).is_eq()) {
                    row_keys.push(c.clone());
                }
            }
            if let Some(cc) = col_col {
                let c = &dataset.rows[r][cc];
                if !c.is_missing() && !col_keys.iter().any(|k| compare_cells(k, c).is_eq()) {
                    col_keys.push(c.clone());
                }
            }
        }
        row_keys.sort_by(compare_cells);
        col_keys.sort_by(compare_cells);

        let compute_stat = |stat: &str, var_opt: &Option<String>, rows: &[usize]| -> Result<f64, String> {
            match stat {
                "frequency" | "freq" => Ok(rows.len() as f64),
                _ => {
                    let vname = var_opt
                        .as_deref()
                        .ok_or_else(|| format!("table stat({stat}) requires a variable"))?;
                    let vcol = dataset.column_index(vname)?;
                    let mut vals: Vec<f64> = rows
                        .iter()
                        .filter_map(|&r| dataset.rows[r][vcol].as_number())
                        .collect();
                    let n = vals.len();
                    if stat == "count" || stat == "n" {
                        return Ok(n as f64);
                    }
                    if n == 0 {
                        return Ok(f64::NAN);
                    }
                    vals.sort_by(f64::total_cmp);
                    let sum: f64 = vals.iter().sum();
                    let mean = sum / (n as f64);
                    match stat {
                        "mean" => Ok(mean),
                        "sum" | "total" => Ok(sum),
                        "min" => Ok(vals[0]),
                        "max" => Ok(vals[n - 1]),
                        "sd" => {
                            if n < 2 {
                                Ok(f64::NAN)
                            } else {
                                let var = vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
                                    / ((n - 1) as f64);
                                Ok(var.sqrt())
                            }
                        }
                        "variance" | "var" => {
                            if n < 2 {
                                Ok(f64::NAN)
                            } else {
                                Ok(vals.iter().map(|v| (v - mean).powi(2)).sum::<f64>()
                                    / ((n - 1) as f64))
                            }
                        }
                        "median" | "p50" => Ok(stata_percentile(&vals, 50.0)),
                        _ => Err(rc_err(198, format!("table statistic '{stat}' is not implemented"))),
                    }
                }
            }
        };

        let active_rows: Vec<usize> = mask
            .iter()
            .enumerate()
            .filter_map(|(r, &s)| if s { Some(r) } else { None })
            .collect();

        // Build row-label slices (either row_keys + Total, or Total only)
        let cell_disp = |c: &Cell| -> String {
            match c {
                Cell::Number(v) => {
                    if (*v - v.round()).abs() < 1e-9 && v.abs() < 1e15 {
                        format!("{}", v.round() as i64)
                    } else {
                        format!("{v:.4}")
                    }
                }
                Cell::String(s) => s.clone(),
                _ => ".".to_string(),
            }
        };
        let mut row_groups: Vec<(String, Vec<usize>)> = Vec::new();
        if let Some(rc) = row_col {
            for rk in &row_keys {
                let subset: Vec<usize> = active_rows
                    .iter()
                    .copied()
                    .filter(|&r| compare_cells(&dataset.rows[r][rc], rk).is_eq())
                    .collect();
                row_groups.push((cell_disp(rk), subset));
            }
            if !nototals {
                row_groups.push(("Total".to_string(), active_rows.clone()));
            }
        } else {
            row_groups.push(("Total".to_string(), active_rows.clone()));
        }

        let mut col_filters: Vec<(String, Option<Cell>)> = Vec::new();
        if col_col.is_some() {
            for ck in &col_keys {
                col_filters.push((cell_disp(ck), Some(ck.clone())));
            }
            if !nototals {
                col_filters.push(("Total".to_string(), None));
            }
        } else {
            col_filters.push(("Total".to_string(), None));
        }

        let fmt_val = |v: f64| -> String {
            if !v.is_finite() {
                return ".".to_string();
            }
            if let Some(ref f) = nfmt {
                let s = crate::expression::format_with_stata_fmt(v, f);
                if !s.is_empty() {
                    return s;
                }
            }
            format!("{v:.2}")
        };

        if !quiet {
            print!("{:>28} |", "");
            for (cname, _) in &col_filters {
                print!(" {:>11}", cname);
            }
            println!();
            println!("{}", "-".repeat(30 + 12 * col_filters.len()));
            for (rlabel, r_indices) in &row_groups {
                for (st, vopt) in &stat_specs {
                    let lbl = match vopt {
                        Some(v) => format!("{rlabel} {st}({v})"),
                        None => format!("{rlabel} {st}"),
                    };
                    print!("{lbl:>28} |");
                    for (_, ckey_opt) in &col_filters {
                        let cell_rows: Vec<usize> = match (col_col, ckey_opt) {
                            (Some(cc), Some(ck)) => r_indices
                                .iter()
                                .copied()
                                .filter(|&r| compare_cells(&dataset.rows[r][cc], ck).is_eq())
                                .collect(),
                            _ => r_indices.clone(),
                        };
                        let val = compute_stat(st, vopt, &cell_rows)?;
                        print!(" {:>11}", fmt_val(val));
                    }
                    println!();
                }
            }
        }
        Ok(())
    }

    /// Estimate means and their covariance matrix (`[R] mean`), supporting
    /// `[if] [in] [weight]`, `over(varlist)`, `vce(analytic | cluster clustvar)`,
    /// `cluster(clustvar)`, `level(#)`, and `noheader`.
    pub(super) fn exec_mean(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_mean_or_total(rest, quiet, false)
    }

    pub(super) fn exec_total(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        self.exec_mean_or_total(rest, quiet, true)
    }

    fn exec_mean_or_total(
        &mut self,
        rest: &str,
        quiet: bool,
        is_total: bool,
    ) -> Result<(), String> {
        let cmd_name = if is_total { "total" } else { "mean" };
        let (main_raw, options) = split_comma(rest);
        let (main_no_wt, weight_spec) = split_weight_clause(main_raw.trim())?;
        let (varlist_raw, qualifiers) = split_qualifiers(&main_no_wt)?;

        let mut over_vars: Vec<String> = Vec::new();
        let mut cluster_var: Option<String> = None;
        let mut vce_kind = "analytic".to_string();
        let mut noheader = false;
        let mut level = self.default_level;

        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["over"]) {
                over_vars = inner.split_whitespace().map(str::to_string).collect();
            } else if let Some(inner) = parse_paren_option(&opt, &["vce"]) {
                let mut parts = inner.split_whitespace();
                let kind = parts.next().unwrap_or("").to_ascii_lowercase();
                match kind.as_str() {
                    "analytic" | "anal" => {
                        vce_kind = "analytic".to_string();
                    }
                    "cluster" | "cl" | "clu" | "clus" | "clust" => {
                        let cv = parts
                            .next()
                            .ok_or_else(|| "vce(cluster) requires a cluster variable".to_string())?;
                        vce_kind = "cluster".to_string();
                        cluster_var = Some(cv.to_string());
                    }
                    other => {
                        return Err(crate::errors::rc_err(
                            198,
                            format!("mean: vce({other}) is not supported"),
                        ));
                    }
                }
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                vce_kind = "cluster".to_string();
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
            } else if opt.eq_ignore_ascii_case("noheader") || opt.eq_ignore_ascii_case("nohead") {
                noheader = true;
            } else if opt.eq_ignore_ascii_case("nolabel") || opt.eq_ignore_ascii_case("coeflegend") {
                // accepted display modifiers
            } else {
                return Err(crate::errors::rc_err(
                    198,
                    format!("option {opt} not allowed"),
                ));
            }
        }

        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let base_mask = self.selected_mask(ds, &qualifiers)?;
        let cols = expand_varlist_columns(ds, varlist_raw.trim())?;
        if cols.is_empty() {
            return Err(crate::errors::rc_err(100, "varlist required"));
        }
        let var_names: Vec<String> = cols.iter().map(|&c| ds.variables[c].name.clone()).collect();
        let over_cols: Vec<usize> = over_vars
            .iter()
            .map(|v| ds.column_index(v))
            .collect::<Result<_, _>>()?;
        let wt_col = match &weight_spec {
            Some((_, wv)) => Some(ds.column_index(wv)?),
            None => None,
        };
        let cl_col = match &cluster_var {
            Some(cv) => Some(ds.column_index(cv)?),
            None => None,
        };

        // Complete-case sample mask across varlist, over(), weight, and cluster variables.
        let n_all = ds.row_count();
        let mut sample_mask = vec![false; n_all];
        let mut valid_rows: Vec<usize> = Vec::new();
        for (r, &sel) in base_mask.iter().enumerate() {
            if !sel {
                continue;
            }
            if cols.iter().any(|&c| ds.rows[r][c].as_number().is_none()) {
                continue;
            }
            if over_cols.iter().any(|&c| ds.rows[r][c].is_missing()) {
                continue;
            }
            if let Some(wc) = wt_col {
                match ds.rows[r][wc].as_number() {
                    Some(w) if w > 0.0 => {}
                    _ => continue,
                }
            }
            if let Some(cc) = cl_col {
                if ds.rows[r][cc].is_missing() {
                    continue;
                }
            }
            sample_mask[r] = true;
            valid_rows.push(r);
        }
        if valid_rows.is_empty() {
            return Err(crate::errors::rc_err(2000, "no observations"));
        }

        // Partition valid rows into sorted over() subpopulations (or single group).
        type OverSortKey = Vec<(bool, i64, String)>;
        let mut group_order: Vec<(String, Vec<usize>)> = Vec::new();
        if over_cols.is_empty() {
            group_order.push(("_".to_string(), valid_rows.clone()));
        } else {
            let mut by_key: std::collections::BTreeMap<OverSortKey, (String, Vec<usize>)> =
                std::collections::BTreeMap::new();
            for &r in &valid_rows {
                let mut sort_key = Vec::with_capacity(over_cols.len());
                let mut labels = Vec::with_capacity(over_cols.len());
                for &oc in &over_cols {
                    match &ds.rows[r][oc] {
                        Cell::Number(x) => {
                            let xv = *x;
                            sort_key.push((false, (xv * 1e6).round() as i64, String::new()));
                            labels.push(if xv.fract() == 0.0 {
                                format!("{}", xv as i64)
                            } else {
                                format_stata_number(xv)
                            });
                        }
                        other => {
                            let s = format_cell_for_display(other);
                            sort_key.push((true, 0, s.clone()));
                            labels.push(s);
                        }
                    }
                }
                let lbl = labels.join(" ");
                by_key
                    .entry(sort_key)
                    .or_insert_with(|| (lbl, Vec::new()))
                    .1
                    .push(r);
            }
            for (_k, (lbl, rows)) in by_key {
                group_order.push((lbl, rows));
            }
        }

        let k = cols.len();
        let g_count = group_order.len();
        let p = k * g_count;
        let wkind = weight_spec.as_ref().map(|(k, _)| *k);

        // Extract per-row weights on the valid sample.
        let mut row_weights: HashMap<usize, f64> = HashMap::with_capacity(valid_rows.len());
        let mut total_w = 0.0_f64;
        for &r in &valid_rows {
            let w = wt_col
                .and_then(|wc| ds.rows[r][wc].as_number())
                .unwrap_or(1.0);
            row_weights.insert(r, w);
            total_w += w;
        }
        // Normalize aweights to sum to n (Stata [R] mean; total uses raw weights).
        if !is_total && matches!(wkind, Some(WeightKind::AWeight)) && total_w > 0.0 {
            let scale = valid_rows.len() as f64 / total_w;
            for w in row_weights.values_mut() {
                *w *= scale;
            }
            total_w = valid_rows.len() as f64;
        }
        let n_eff: f64 = if matches!(wkind, Some(WeightKind::FWeight)) {
            total_w
        } else {
            valid_rows.len() as f64
        };

        // Compute group means, group weights, group counts, and per-variable SDs.
        // Parameter layout (Stata `mean, over()`): variable-major, group-minor:
        // index = v * g_count + g, col_eq = var_name (or "_" if no over), col_name = group_label (or var_name).
        let mut b_vec = vec![0.0_f64; p];
        let mut sd_vec = vec![0.0_f64; p];
        let mut n_vec = vec![0.0_f64; p];
        let mut col_eqs = Vec::with_capacity(p);
        let mut col_names = Vec::with_capacity(p);
        let mut group_w = vec![0.0_f64; g_count];

        for (g, (_, grows)) in group_order.iter().enumerate() {
            let wg: f64 = grows.iter().map(|r| row_weights[r]).sum();
            group_w[g] = wg;
            for (v, &c) in cols.iter().enumerate() {
                let idx = v * g_count + g;
                let sum_vg: f64 = grows
                    .iter()
                    .map(|&r| row_weights[&r] * ds.rows[r][c].as_number().unwrap())
                    .sum::<f64>();
                let mean_vg = sum_vg / wg;
                b_vec[idx] = if is_total { sum_vg } else { mean_vg };
                n_vec[idx] = if matches!(wkind, Some(WeightKind::FWeight)) {
                    wg
                } else {
                    grows.len() as f64
                };
                let ss: f64 = grows
                    .iter()
                    .map(|&r| {
                        let d = ds.rows[r][c].as_number().unwrap() - mean_vg;
                        row_weights[&r] * d * d
                    })
                    .sum();
                let denom = if matches!(wkind, Some(WeightKind::FWeight)) {
                    wg - 1.0
                } else if matches!(wkind, Some(WeightKind::AWeight)) {
                    wg * (1.0 - 1.0 / (grows.len() as f64))
                } else {
                    (grows.len() as f64) - 1.0
                };
                sd_vec[idx] = if denom > 0.0 { (ss / denom).sqrt() } else { f64::NAN };
            }
        }
        for (v, vname) in var_names.iter().enumerate() {
            for (g, (glbl, _)) in group_order.iter().enumerate() {
                let _ = (v, g);
                if over_cols.is_empty() {
                    col_eqs.push("_".to_string());
                    col_names.push(vname.clone());
                } else {
                    col_eqs.push(vname.clone());
                    col_names.push(glbl.clone());
                }
            }
        }

        // Covariance matrix e(V) of size p x p.
        let mut v_mat = vec![0.0_f64; p * p];
        let mut n_clust_opt: Option<usize> = None;
        let use_linearized =
            cluster_var.is_some() || matches!(wkind, Some(WeightKind::PWeight));

        if is_total {
            // Exact Stata [R] total linearization covariance:
            // z_{i, v*G + g} = w_i * x_{iv} * 1(i in g), summed within each cluster c (or obs i),
            // V = (M / (M - 1)) * sum_c (Z_c - Z_bar)(Z_c - Z_bar)'.
            let mut row_to_group: HashMap<usize, usize> = HashMap::with_capacity(valid_rows.len());
            for (g, (_, grows)) in group_order.iter().enumerate() {
                for &r in grows {
                    row_to_group.insert(r, g);
                }
            }
            if matches!(wkind, Some(WeightKind::FWeight)) && cluster_var.is_none() {
                let m_tot = total_w;
                if m_tot > 1.0 {
                    let z_bar: Vec<f64> = b_vec.iter().map(|&t| t / m_tot).collect();
                    let factor = m_tot / (m_tot - 1.0);
                    for &r in &valid_rows {
                        let g = row_to_group[&r];
                        let w = row_weights[&r];
                        let mut z = vec![0.0_f64; p];
                        for (v, &c) in cols.iter().enumerate() {
                            z[v * g_count + g] = ds.rows[r][c].as_number().unwrap();
                        }
                        for a in 0..p {
                            let da = z[a] - z_bar[a];
                            for b in 0..p {
                                v_mat[a * p + b] += factor * w * da * (z[b] - z_bar[b]);
                            }
                        }
                    }
                }
            } else {
                let mut cluster_totals: std::collections::BTreeMap<String, Vec<f64>> =
                    std::collections::BTreeMap::new();
                for &r in &valid_rows {
                    let g = row_to_group[&r];
                    let w = row_weights[&r];
                    let wg = group_w[g];
                    let ckey = match cl_col {
                        Some(cc) => format_cell_for_display(&ds.rows[r][cc]),
                        None => r.to_string(),
                    };
                    let zc = cluster_totals.entry(ckey).or_insert_with(|| vec![0.0; p]);
                    for (v, &c) in cols.iter().enumerate() {
                        let idx = v * g_count + g;
                        let mean_vg = if wg > 0.0 { b_vec[idx] / wg } else { 0.0 };
                        zc[idx] += w * (ds.rows[r][c].as_number().unwrap() - mean_vg);
                    }
                }
                let m_cl = cluster_totals.len();
                if cluster_var.is_some() {
                    n_clust_opt = Some(m_cl);
                }
                if m_cl > 1 {
                    let m_f = m_cl as f64;
                    let factor = m_f / (m_f - 1.0);
                    for zc in cluster_totals.values() {
                        for a in 0..p {
                            let da = zc[a];
                            for b in 0..p {
                                v_mat[a * p + b] += factor * da * zc[b];
                            }
                        }
                    }
                }
            }
        } else if use_linearized {
            // Score vectors z_i in R^p: for obs i in group g, z_{i, v*G + g} = w_i * (x_{iv} - xbar_{gv}) / W_g.
            let mut row_to_group: HashMap<usize, usize> = HashMap::with_capacity(valid_rows.len());
            for (g, (_, grows)) in group_order.iter().enumerate() {
                for &r in grows {
                    row_to_group.insert(r, g);
                }
            }
            let mut cluster_scores: std::collections::BTreeMap<String, Vec<f64>> =
                std::collections::BTreeMap::new();
            for &r in &valid_rows {
                let g = row_to_group[&r];
                let w = row_weights[&r];
                let wg = group_w[g];
                let ckey = match cl_col {
                    Some(cc) => format_cell_for_display(&ds.rows[r][cc]),
                    None => r.to_string(),
                };
                let sc = cluster_scores.entry(ckey).or_insert_with(|| vec![0.0; p]);
                for (v, &c) in cols.iter().enumerate() {
                    let idx = v * g_count + g;
                    let x = ds.rows[r][c].as_number().unwrap();
                    sc[idx] += w * (x - b_vec[idx]) / wg;
                }
            }
            let m_cl = cluster_scores.len();
            if cluster_var.is_some() {
                n_clust_opt = Some(m_cl);
            }
            let factor = if m_cl > 1 {
                (m_cl as f64) / ((m_cl - 1) as f64)
            } else {
                0.0
            };
            for sc in cluster_scores.values() {
                for a in 0..p {
                    let sa = sc[a];
                    if sa == 0.0 {
                        continue;
                    }
                    for b in 0..p {
                        v_mat[a * p + b] += factor * sa * sc[b];
                    }
                }
            }
        } else {
            // Analytic covariance ([R] mean): block-diagonal across over() groups.
            for (g, (_, grows)) in group_order.iter().enumerate() {
                let wg = group_w[g];
                let denom = if matches!(wkind, Some(WeightKind::FWeight)) {
                    wg * (wg - 1.0)
                } else {
                    let ng = grows.len() as f64;
                    if matches!(wkind, Some(WeightKind::AWeight)) {
                        // aweights normalized within group: sum w_j (x-m)(y-m) / (W_g * (W_g * (ng-1)/ng))
                        wg * wg * (ng - 1.0) / ng
                    } else {
                        ng * (ng - 1.0)
                    }
                };
                if denom <= 0.0 {
                    continue;
                }
                for (a, &ca) in cols.iter().enumerate() {
                    let ia = a * g_count + g;
                    let ma = b_vec[ia];
                    for (b, &cb) in cols.iter().enumerate().skip(a) {
                        let ib = b * g_count + g;
                        let mb = b_vec[ib];
                        let cov: f64 = grows
                            .iter()
                            .map(|&r| {
                                let xa = ds.rows[r][ca].as_number().unwrap() - ma;
                                let xb = ds.rows[r][cb].as_number().unwrap() - mb;
                                row_weights[&r] * xa * xb
                            })
                            .sum::<f64>()
                            / denom;
                        v_mat[ia * p + ib] = cov;
                        v_mat[ib * p + ia] = cov;
                    }
                }
            }
        }

        let df_r = match n_clust_opt {
            Some(nc) => nc.saturating_sub(1) as f64,
            None => (n_eff - 1.0).max(0.0),
        };
        let mut b_mat = StataMatrix::new(1, p, b_vec.clone());
        b_mat.row_names = vec!["y1".to_string()];
        b_mat.row_eqs = vec!["_".to_string()];
        b_mat.col_names = col_names.clone();
        b_mat.col_eqs = col_eqs.clone();

        let mut v_smat = StataMatrix::new(p, p, v_mat.clone());
        v_smat.row_names = col_names.clone();
        v_smat.row_eqs = col_eqs.clone();
        v_smat.col_names = col_names.clone();
        v_smat.col_eqs = col_eqs.clone();

        let mut sd_mat = StataMatrix::new(1, p, sd_vec);
        sd_mat.row_names = vec!["r1".to_string()];
        sd_mat.row_eqs = vec!["_".to_string()];
        sd_mat.col_names = col_names.clone();
        sd_mat.col_eqs = col_eqs.clone();

        let mut n_mat = StataMatrix::new(1, p, n_vec);
        n_mat.row_names = vec!["r1".to_string()];
        n_mat.row_eqs = vec!["_".to_string()];
        n_mat.col_names = col_names.clone();
        n_mat.col_eqs = col_eqs.clone();

        // Store e() results per [R] mean.
        self.e_results.clear();
        self.e_matrices.clear();
        self.e_sample = None;
        self.e_results.insert("N".to_string(), Cell::Number(n_eff));
        self.e_results.insert("df_r".to_string(), Cell::Number(df_r));
        self.e_results.insert("rank".to_string(), Cell::Number(p as f64));
        self.e_results.insert(
            "k_eq".to_string(),
            Cell::Number((if over_cols.is_empty() { 1 } else { k }) as f64),
        );
        if !over_cols.is_empty() {
            self.e_results
                .insert("N_over".to_string(), Cell::Number(g_count as f64));
            self.e_results
                .insert("over".to_string(), Cell::String(over_vars.join(" ")));
        }
        if let Some(nc) = n_clust_opt {
            self.e_results
                .insert("N_clust".to_string(), Cell::Number(nc as f64));
        }
        if let Some(cv) = &cluster_var {
            self.e_results
                .insert("clustvar".to_string(), Cell::String(cv.clone()));
            self.e_results
                .insert("vcetype".to_string(), Cell::String("Robust".to_string()));
        }
        self.e_results
            .insert("vce".to_string(), Cell::String(vce_kind.clone()));
        self.e_results
            .insert("cmd".to_string(), Cell::String(cmd_name.to_string()));
        self.e_results
            .insert("cmdline".to_string(), Cell::String(format!("{cmd_name} {rest}")));
        self.e_results
            .insert("varlist".to_string(), Cell::String(var_names.join(" ")));
        self.e_results.insert(
            "title".to_string(),
            Cell::String(
                if is_total {
                    "Total estimation"
                } else {
                    "Mean estimation"
                }
                .to_string(),
            ),
        );
        self.e_results
            .insert("properties".to_string(), Cell::String("b V".to_string()));
        if let Some((wk, wv)) = &weight_spec {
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
        self.e_matrices.insert("b".to_string(), b_mat);
        self.e_matrices.insert("V".to_string(), v_smat);
        self.e_matrices.insert("sd".to_string(), sd_mat);
        self.e_matrices.insert("_N".to_string(), n_mat);

        // Preserve e(sample) via last_regression with matching b/V and populate _b[]/_se[].
        let ses: Vec<f64> = (0..p).map(|i| v_mat[i * p + i].max(0.0).sqrt()).collect();
        let mut b_map = HashMap::new();
        let mut se_map = HashMap::new();
        for i in 0..p {
            b_map.insert(col_names[i].clone(), b_vec[i]);
            se_map.insert(col_names[i].clone(), ses[i]);
            if col_eqs[i] != "_" {
                let full = format!("{}:{}", col_eqs[i], col_names[i]);
                b_map.insert(full.clone(), b_vec[i]);
                se_map.insert(full, ses[i]);
            }
        }
        self.b_coefs = Some(b_map);
        self.se_coefs = Some(se_map);
        let vcov: Vec<Vec<f64>> = (0..p)
            .map(|i| v_mat[i * p..(i + 1) * p].to_vec())
            .collect();
        let vce_mode = match &cluster_var {
            Some(cv) => VceMode::Cluster(cv.clone()),
            None => VceMode::Ols,
        };
        self.last_regression = Some(FittedRegression {
            kind: ModelKind::Ols,
            depvar_col: cols[0],
            depvar_name: var_names[0].clone(),
            term_names: col_names.clone(),
            terms: Vec::new(),
            coefs: b_vec.clone(),
            ses: ses.clone(),
            vcov,
            noconstant: true,
            sample_mask,
            n_obs: valid_rows.len(),
            df_m: 0,
            df_r: df_r as usize,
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
            rank: p,
            vce: vce_mode,
            n_clust: n_clust_opt,
            offset_col: None,
            offset_is_log: false,
            categories: Vec::new(),
            base_outcome: None,
            extra_e: HashMap::new(),
        });

        let t_crit = if df_r >= 1.0 {
            crate::regression::t_inv_cdf(0.5 + level / 200.0, df_r)
        } else {
            1.959963984540054
        };
        // Populate r(table) matrix (9 x p): b, se, t, pvalue, ll, ul, df, crit, eform.
        let mut t_data = vec![0.0_f64; 9 * p];
        for i in 0..p {
            let b = b_vec[i];
            let se = ses[i];
            let t_stat = if se > 0.0 { b / se } else { f64::NAN };
            let pval = if t_stat.is_finite() && df_r >= 1.0 {
                crate::regression::t_two_sided_p(t_stat.abs(), df_r)
            } else {
                f64::NAN
            };
            t_data[i] = b;
            t_data[p + i] = se;
            t_data[2 * p + i] = t_stat;
            t_data[3 * p + i] = pval;
            t_data[4 * p + i] = b - t_crit * se;
            t_data[5 * p + i] = b + t_crit * se;
            t_data[6 * p + i] = df_r;
            t_data[7 * p + i] = t_crit;
            t_data[8 * p + i] = 0.0;
        }
        self.r_matrices.insert(
            "table".to_string(),
            StataMatrix {
                rows: 9,
                cols: p,
                data: t_data,
                row_names: vec![
                    "b".into(), "se".into(), "t".into(), "pvalue".into(),
                    "ll".into(), "ul".into(), "df".into(), "crit".into(), "eform".into(),
                ],
                col_names: col_names.clone(),
                row_eqs: vec![String::new(); 9],
                col_eqs: col_eqs.clone(),
            },
        );

        if !quiet {
            let title = if is_total { "Total estimation" } else { "Mean estimation" };
            let col_hdr = if is_total { "Total" } else { "Mean" };
            if !noheader {
                println!("{title:<32} Number of obs = {:>10}", coef_table::fmt_int_commas(valid_rows.len()));
            }
            println!("{:>12}   {:>10}  Std. err.     [{:.0}% conf. interval]", "", col_hdr, level);
            println!("-------------+------------------------------------------------");
            let mut last_eq = String::new();
            for i in 0..p {
                if !over_cols.is_empty() && col_eqs[i] != last_eq {
                    println!("{:>12}", format!("c.{}@{}", col_eqs[i], over_vars.join("#")));
                    last_eq = col_eqs[i].clone();
                }
                let lbl = if over_cols.is_empty() {
                    col_names[i].clone()
                } else if over_cols.len() == 1 {
                    coef_table::lookup_value_label(self.dataset.as_ref(), &over_vars[0], &col_names[i])
                        .unwrap_or_else(|| col_names[i].clone())
                } else {
                    let parts: Vec<&str> = col_names[i].split_whitespace().collect();
                    let labeled: Vec<String> = over_vars
                        .iter()
                        .zip(parts.iter())
                        .map(|(ov, pv)| {
                            coef_table::lookup_value_label(self.dataset.as_ref(), ov, pv)
                                .unwrap_or_else(|| (*pv).to_string())
                        })
                        .collect();
                    labeled.join("#")
                };
                let m = b_vec[i];
                let se = ses[i];
                let lo = m - t_crit * se;
                let hi = m + t_crit * se;
                println!(
                    "{lbl:>12}   {:>10} {:>10}  {:>10}  {:>10}",
                    coef_table::fmt_g(m, 9),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(lo, 9),
                    coef_table::fmt_g(hi, 9),
                );
            }
        }
        Ok(())
    }

    /// Immediate t-test (`[R] ttest` — `ttesti #obs #mean #sd #val` or
    /// `ttesti #obs1 #mean1 #sd1 #obs2 #mean2 #sd2 [, unequal welch level(#)]`).
    pub(super) fn exec_ttesti(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        let mut unequal = false;
        let mut welch = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                level = inner
                    .trim()
                    .parse::<f64>()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
            } else if opt.eq_ignore_ascii_case("unequal") || opt.eq_ignore_ascii_case("uneq") {
                unequal = true;
            } else if opt.eq_ignore_ascii_case("welch") {
                welch = true;
                unequal = true;
            } else {
                return Err(crate::errors::rc_err(198, format!("option {opt} not allowed")));
            }
        }
        let nums: Vec<f64> = main
            .split_whitespace()
            .map(|t| {
                let env = self.scalar_env();
                evaluate(t, &env)?
                    .as_number()
                    .ok_or_else(|| crate::errors::rc_err(198, format!("ttesti: invalid number '{t}'")))
            })
            .collect::<Result<_, _>>()?;
        self.r_results.clear();
        self.r_results.insert("level".to_string(), Cell::Number(level));
        if nums.len() == 4 {
            let (n, mean, sd, val) = (nums[0], nums[1], nums[2], nums[3]);
            if n < 2.0 || sd < 0.0 {
                return Err(crate::errors::rc_err(198, "ttesti: invalid observations or sd"));
            }
            let df = n - 1.0;
            let se = sd / n.sqrt();
            let t = if se > 0.0 { (mean - val) / se } else { f64::NAN };
            let p_u = if t.is_nan() {
                f64::NAN
            } else {
                evaluate(&format!("ttail({df}, {t})"), &self.scalar_env())
                    .ok()
                    .and_then(|c| c.as_number())
                    .unwrap_or(f64::NAN)
            };
            let p_l = if p_u.is_nan() { f64::NAN } else { 1.0 - p_u };
            let p = if t.is_nan() {
                f64::NAN
            } else {
                2.0 * p_u.min(p_l)
            };
            self.r_results.insert("N_1".to_string(), Cell::Number(n));
            self.r_results.insert("mu_1".to_string(), Cell::Number(mean));
            self.r_results.insert("sd_1".to_string(), Cell::Number(sd));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("t".to_string(), Cell::Number(t));
            self.r_results.insert("df_t".to_string(), Cell::Number(df));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            if !quiet {
                let tc = crate::regression::t_inv_two_sided(1.0 - self.level / 100.0, df);
                println!("One-sample t test");
                println!();
                println!("             Obs        Mean    Std. err.   Std. dev.   [{}% conf. interval]", coef_table::fmt_level(self.level));
                println!("-----------------------------------------------------------------------------");
                println!("{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", "x", n, coef_table::fmt_g(mean, 9), coef_table::fmt_g(se, 9), coef_table::fmt_g(sd, 9), coef_table::fmt_g(mean - tc * se, 9), coef_table::fmt_g(mean + tc * se, 9));
                println!();
                println!("    mean = mean(x)                                              t = {t:>8.4}");
                println!("H0: mean = {val}                                   Degrees of freedom = {df:>8.0}");
                println!();
                println!("    Ha: mean < {val}            Ha: mean != {val}            Ha: mean > {val}");
                println!("Pr(T < t) = {p_l:.4}         Pr(|T| > |t|) = {p:.4}         Pr(T > t) = {p_u:.4}");
            }
            Ok(())
        } else if nums.len() == 6 {
            let (n1, m1, sd1, n2, m2, sd2) = (nums[0], nums[1], nums[2], nums[3], nums[4], nums[5]);
            if n1 < 2.0 || n2 < 2.0 || sd1 < 0.0 || sd2 < 0.0 {
                return Err(crate::errors::rc_err(198, "ttesti: invalid observations or sd"));
            }
            let (se, df) = if unequal {
                let v1 = sd1 * sd1 / n1;
                let v2 = sd2 * sd2 / n2;
                let se = (v1 + v2).sqrt();
                let df = if welch {
                    (v1 + v2).powi(2) / (v1 * v1 / (n1 + 1.0) + v2 * v2 / (n2 + 1.0)) - 2.0
                } else {
                    (v1 + v2).powi(2) / (v1 * v1 / (n1 - 1.0) + v2 * v2 / (n2 - 1.0))
                };
                (se, df)
            } else {
                let df = n1 + n2 - 2.0;
                let sp2 = ((n1 - 1.0) * sd1 * sd1 + (n2 - 1.0) * sd2 * sd2) / df;
                ((sp2 * (1.0 / n1 + 1.0 / n2)).sqrt(), df)
            };
            let t = if se > 0.0 { (m1 - m2) / se } else { f64::NAN };
            let p_u = if t.is_nan() {
                f64::NAN
            } else {
                evaluate(&format!("ttail({df}, {t})"), &self.scalar_env())
                    .ok()
                    .and_then(|c| c.as_number())
                    .unwrap_or(f64::NAN)
            };
            let p_l = if p_u.is_nan() { f64::NAN } else { 1.0 - p_u };
            let p = if t.is_nan() { f64::NAN } else { 2.0 * p_u.min(p_l) };
            self.r_results.insert("N_1".to_string(), Cell::Number(n1));
            self.r_results.insert("N_2".to_string(), Cell::Number(n2));
            self.r_results.insert("mu_1".to_string(), Cell::Number(m1));
            self.r_results.insert("mu_2".to_string(), Cell::Number(m2));
            self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
            self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("t".to_string(), Cell::Number(t));
            self.r_results.insert("df_t".to_string(), Cell::Number(df));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            if !quiet {
                let se1 = sd1 / n1.sqrt();
                let se2 = sd2 / n2.sqrt();
                let nc = n1 + n2;
                let muc = (n1 * m1 + n2 * m2) / nc;
                let sdc = (((n1 - 1.0) * sd1 * sd1 + (n2 - 1.0) * sd2 * sd2 + n1 * (m1 - muc).powi(2) + n2 * (m2 - muc).powi(2)) / (nc - 1.0)).sqrt();
                let sec = sdc / nc.sqrt();
                let alpha = 1.0 - self.level / 100.0;
                let t1 = crate::regression::t_inv_two_sided(alpha, n1 - 1.0);
                let t2 = crate::regression::t_inv_two_sided(alpha, n2 - 1.0);
                let tc = crate::regression::t_inv_two_sided(alpha, nc - 1.0);
                let td = crate::regression::t_inv_two_sided(alpha, df);
                let diff = m1 - m2;
                let hdr = if unequal { "Two-sample t test with unequal variances" } else { "Two-sample t test with equal variances" };
                println!("{hdr}");
                println!();
                println!("             Obs        Mean    Std. err.   Std. dev.   [{}% conf. interval]", coef_table::fmt_level(self.level));
                println!("-----------------------------------------------------------------------------");
                println!("{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", "x", n1, coef_table::fmt_g(m1, 9), coef_table::fmt_g(se1, 9), coef_table::fmt_g(sd1, 9), coef_table::fmt_g(m1 - t1 * se1, 9), coef_table::fmt_g(m1 + t1 * se1, 9));
                println!("{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", "y", n2, coef_table::fmt_g(m2, 9), coef_table::fmt_g(se2, 9), coef_table::fmt_g(sd2, 9), coef_table::fmt_g(m2 - t2 * se2, 9), coef_table::fmt_g(m2 + t2 * se2, 9));
                println!("Combined   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}", nc, coef_table::fmt_g(muc, 9), coef_table::fmt_g(sec, 9), coef_table::fmt_g(sdc, 9), coef_table::fmt_g(muc - tc * sec, 9), coef_table::fmt_g(muc + tc * sec, 9));
                println!("    diff          {:>10}  {:>10}              {:>10}  {:>10}", coef_table::fmt_g(diff, 9), coef_table::fmt_g(se, 9), coef_table::fmt_g(diff - td * se, 9), coef_table::fmt_g(diff + td * se, 9));
                println!();
                println!("    diff = mean(x) - mean(y)                                    t = {t:>8.4}");
                if welch {
                    println!("H0: diff = 0                           Welch's degrees of freedom = {df:>8.4}");
                } else if unequal {
                    println!("H0: diff = 0                    Satterthwaite's degrees of freedom = {df:>8.4}");
                } else {
                    println!("H0: diff = 0                                   Degrees of freedom = {df:>8.0}");
                }
                println!();
                println!("    Ha: diff < 0                 Ha: diff != 0                Ha: diff > 0");
                println!("Pr(T < t) = {p_l:.4}            Pr(|T| > |t|) = {p:.4}           Pr(T > t) = {p_u:.4}");
            }
            Ok(())
        } else {
            Err(crate::errors::rc_err(198, "ttesti requires 4 or 6 numeric arguments"))
        }
    }

    /// `[R] ci` (`ci means|proportions|variances [varlist] [if] [in] [, level(#) exact wald wilson agresti jeffreys]`).
    pub(super) fn exec_ci(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        let mut method = "exact".to_string();
        let mut is_poisson = false;
        let mut exposure_var: Option<String> = None;
        let mut show_sd = false;
        let mut bonett = false;
        let mut _show_total = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else if let Some(inner) = parse_paren_option(&opt, &["exposure", "exp"]) {
                exposure_var = Some(inner.trim().to_string());
                is_poisson = true;
            } else if matches!(
                low.as_str(),
                "exact" | "wald" | "wilson" | "agresti" | "jeffreys" | "binomial"
            ) {
                method = low;
            } else if matches!(low.as_str(), "poisson" | "poiss" | "pois") {
                is_poisson = true;
            } else if low == "sd" {
                show_sd = true;
            } else if low == "bonett" || low == "bonet" || low == "bon" {
                bonett = true;
            } else if low == "total" || low == "tot" {
                _show_total = true;
            } else {
                return Err(crate::errors::rc_err(198, format!("ci option is not implemented: {opt}")));
            }
        }
        let (vars_part, qualifiers) = split_qualifiers(main.trim())?;
        let tokens: Vec<&str> = vars_part.split_whitespace().collect();
        let (subcmd, var_raw) = if let Some(first) = tokens.first() {
            let low = first.to_ascii_lowercase();
            if low.starts_with("mean") {
                ("means", tokens[1..].join(" "))
            } else if low.starts_with("prop") {
                ("proportions", tokens[1..].join(" "))
            } else if low.starts_with("var") {
                ("variances", tokens[1..].join(" "))
            } else {
                ("means", vars_part.to_string())
            }
        } else {
            return Err(crate::errors::rc_err(198, "ci requires a subcommand or varlist"));
        };
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let exp_col = match &exposure_var {
            Some(ev) => Some(ds.column_index(ev)?),
            None => None,
        };
        let cols = if var_raw.trim().is_empty() {
            (0..ds.variables.len())
                .filter(|&i| {
                    !matches!(
                        ds.variables[i].storage_type,
                        VariableType::FixedString(_) | VariableType::LongString
                    )
                })
                .collect::<Vec<_>>()
        } else {
            expand_varlist_columns(ds, &var_raw)?
        };
        if cols.is_empty() {
            return Err(crate::errors::rc_err(102, "varlist required"));
        }
        let alpha = 1.0 - level / 100.0;
        let inv_beta = |prob: f64, a: f64, b: f64| -> f64 {
            let mut lo = 0.0_f64;
            let mut hi = 1.0_f64;
            for _ in 0..80 {
                let mid = 0.5 * (lo + hi);
                if crate::regression::reg_incomplete_beta(mid, a, b) < prob {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let inv_chi2 = |p: f64, df: f64| -> f64 {
            let target_sf = 1.0 - p;
            let mut lo = 0.0_f64;
            let mut hi = (df + 10.0 * df.sqrt()).max(20.0);
            while crate::regression::chi2_sf(hi, df) > target_sf && hi < 1e150 {
                hi *= 2.0;
            }
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if crate::regression::chi2_sf(mid, df) > target_sf {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let fmt_ci = |x: f64, vfmt: &str| -> String {
            if vfmt.ends_with('f') || vfmt.ends_with('F') {
                crate::expression::format_with_stata_fmt(x, vfmt)
            } else {
                coef_table::fmt_g(x, 9)
            }
        };
        let mut last_r = HashMap::new();
        let mut printed_star_note = false;
        let mut skipped_nonbinary = false;
        if !quiet {
            let method_hdr = if subcmd == "means" && is_poisson {
                Some("Poisson exact")
            } else if subcmd == "proportions" {
                match method.as_str() {
                    "wilson" => Some("Wilson"),
                    "agresti" => Some("Agresti-Coull"),
                    "jeffreys" => Some("Jeffreys"),
                    "wald" => Some("Wald"),
                    _ => Some("Binomial exact"),
                }
            } else if subcmd == "variances" && bonett {
                Some("Bonett")
            } else {
                None
            };
            let lbl = match subcmd {
                "proportions" => "Proportion",
                "variances" if show_sd => "Std. dev.",
                "variances" => "Variance",
                _ => "Mean",
            };
            let ci_hdr = format!("[{level:.0}% conf. interval]");
            if let Some(mh) = method_hdr {
                println!("{:>12}   {:>9} {:>11} {:>11}    {mh}", "", "", "", "");
            }
            println!(
                "{:>12}   {:>9} {:>11} {:>11}    {ci_hdr}",
                "Variable",
                if is_poisson && exp_col.is_some() { "Exposure" } else { "Obs" },
                lbl,
                if subcmd == "variances" { "" } else { "Std. err." }
            );
        }
        for col in cols {
            let vname = ds.variables[col].name.clone();
            let vfmt = ds.variables[col].format.clone();
            let vals: Vec<f64> = (0..ds.row_count())
                .filter(|&r| mask[r])
                .filter_map(|r| ds.rows[r][col].as_number())
                .filter(|x| x.is_finite())
                .collect();
            let n = vals.len() as f64;
            if n == 0.0 {
                continue;
            }
            let mean = vals.iter().sum::<f64>() / n;
            match subcmd {
                "proportions" => {
                    if vals.iter().any(|&x| x != 0.0 && x != 1.0) {
                        skipped_nonbinary = true;
                        continue;
                    }
                    let k: f64 = vals.iter().filter(|&&x| x == 1.0).count() as f64;
                    let p_hat = k / n;
                    let se = (p_hat * (1.0 - p_hat) / n).sqrt();
                    let z = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                    let (lb, ub) = match method.as_str() {
                        "wald" => ((p_hat - z * se).max(0.0), (p_hat + z * se).min(1.0)),
                        "wilson" => {
                            let z2 = z * z;
                            let denom = 1.0 + z2 / n;
                            let center = (p_hat + z2 / (2.0 * n)) / denom;
                            let half = z * ((p_hat * (1.0 - p_hat) + z2 / (4.0 * n)) / n).sqrt() / denom;
                            ((center - half).max(0.0), (center + half).min(1.0))
                        }
                        "agresti" => {
                            let z2 = z * z;
                            let nt = n + z2;
                            let pt = (k + z2 / 2.0) / nt;
                            let half = z * (pt * (1.0 - pt) / nt).sqrt();
                            ((pt - half).max(0.0), (pt + half).min(1.0))
                        }
                        "jeffreys" => {
                            let lb = if k <= 0.0 { 0.0 } else { inv_beta(alpha / 2.0, k + 0.5, n - k + 0.5) };
                            let ub = if k >= n { 1.0 } else { inv_beta(1.0 - alpha / 2.0, k + 0.5, n - k + 0.5) };
                            (lb, ub)
                        }
                        _ => {
                            let lb = if k <= 0.0 { 0.0 } else { inv_beta(alpha / 2.0, k, n - k + 1.0) };
                            let ub = if k >= n { 1.0 } else { inv_beta(1.0 - alpha / 2.0, k + 1.0, n - k) };
                            (lb, ub)
                        }
                    };
                    let star = if method == "exact" && (k == 0.0 || k == n) {
                        printed_star_note = true;
                        "*"
                    } else {
                        ""
                    };
                    last_r.clear();
                    last_r.insert("N".to_string(), Cell::Number(n));
                    last_r.insert("proportion".to_string(), Cell::Number(p_hat));
                    last_r.insert("mean".to_string(), Cell::Number(p_hat));
                    last_r.insert("se".to_string(), Cell::Number(se));
                    last_r.insert("lb".to_string(), Cell::Number(lb));
                    last_r.insert("ub".to_string(), Cell::Number(ub));
                    last_r.insert("level".to_string(), Cell::Number(level));
                    if !quiet {
                        println!(
                            "{vname:>12}   {n:>9.0} {:>11} {:>11}   {:>10}  {:>10}{star}",
                            coef_table::fmt_g(p_hat, 9),
                            coef_table::fmt_g(se, 9),
                            coef_table::fmt_g(lb, 9),
                            coef_table::fmt_g(ub, 9)
                        );
                    }
                }
                "variances" => {
                    if n <= 1.0 {
                        continue;
                    }
                    let var = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0);
                    let df = n - 1.0;
                    let (est, lb, ub) = if bonett {
                        let zq = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                        let c_fac = n / (n - zq);
                        let mut sorted = vals.clone();
                        sorted.sort_by(|a, b| a.total_cmp(b));
                        let trim_k = ((n / (2.0 * (n - 4.0).max(1.0).sqrt())).floor() as usize).min(sorted.len() / 2);
                        let trimmed = &sorted[trim_k..(sorted.len() - trim_k).max(trim_k + 1)];
                        let m_trim = trimmed.iter().sum::<f64>() / (trimmed.len() as f64);
                        let m4 = vals.iter().map(|&x| (x - m_trim).powi(4)).sum::<f64>();
                        let m2 = vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>();
                        let g4 = n * m4 / (m2 * m2);
                        let se_ln = c_fac * ((g4 - (n - 3.0) / n) / (n - 1.0)).max(0.0).sqrt();
                        let center = (c_fac * var).ln();
                        let lbv = (center - zq * se_ln).exp();
                        let ubv = (center + zq * se_ln).exp();
                        if show_sd { (var.sqrt(), lbv.sqrt(), ubv.sqrt()) } else { (var, lbv, ubv) }
                    } else {
                        let lbv = df * var / inv_chi2(1.0 - alpha / 2.0, df);
                        let ubv = df * var / inv_chi2(alpha / 2.0, df);
                        if show_sd { (var.sqrt(), lbv.sqrt(), ubv.sqrt()) } else { (var, lbv, ubv) }
                    };
                    last_r.clear();
                    last_r.insert("N".to_string(), Cell::Number(n));
                    last_r.insert("Var".to_string(), Cell::Number(var));
                    last_r.insert("lb".to_string(), Cell::Number(lb));
                    last_r.insert("ub".to_string(), Cell::Number(ub));
                    last_r.insert("level".to_string(), Cell::Number(level));
                    if !quiet {
                        println!(
                            "{vname:>12}   {n:>9.0} {:>11} {:>11}   {:>10}  {:>10}",
                            coef_table::fmt_g(est, 9),
                            "",
                            coef_table::fmt_g(lb, 9),
                            coef_table::fmt_g(ub, 9)
                        );
                    }
                }
                _ if is_poisson => {
                    let (k, exposure) = if let Some(ec) = exp_col {
                        let mut ks = 0.0;
                        let mut es = 0.0;
                        for r in 0..ds.row_count() {
                            if !mask[r] { continue; }
                            if let (Some(yv), Some(ev)) = (ds.rows[r][col].as_number(), ds.rows[r][ec].as_number()) {
                                ks += yv;
                                es += ev;
                            }
                        }
                        (ks, es)
                    } else {
                        (vals.iter().sum::<f64>(), n)
                    };
                    let rate = k / exposure;
                    let se = k.sqrt() / exposure;
                    let lb = if k <= 0.0 { 0.0 } else { inv_chi2(alpha / 2.0, 2.0 * k) / (2.0 * exposure) };
                    let ub = inv_chi2(1.0 - alpha / 2.0, 2.0 * (k + 1.0)) / (2.0 * exposure);
                    let star = if k <= 0.0 {
                        printed_star_note = true;
                        "*"
                    } else {
                        ""
                    };
                    last_r.clear();
                    last_r.insert("N".to_string(), Cell::Number(n));
                    last_r.insert("mean".to_string(), Cell::Number(rate));
                    last_r.insert("se".to_string(), Cell::Number(se));
                    last_r.insert("lb".to_string(), Cell::Number(lb));
                    last_r.insert("ub".to_string(), Cell::Number(ub));
                    last_r.insert("level".to_string(), Cell::Number(level));
                    if !quiet {
                        println!(
                            "{vname:>12}   {:>9} {:>11} {:>11}   {:>10}  {:>10}{star}",
                            coef_table::fmt_g(exposure, 9),
                            coef_table::fmt_g(rate, 9),
                            coef_table::fmt_g(se, 9),
                            coef_table::fmt_g(lb, 9),
                            coef_table::fmt_g(ub, 9)
                        );
                    }
                }
                _ => {
                    let var = if n > 1.0 {
                        vals.iter().map(|&x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0)
                    } else {
                        0.0
                    };
                    let se = (var / n).sqrt();
                    let (lb, ub) = if n > 1.0 {
                        let tcrit = crate::regression::t_inv_two_sided(alpha, n - 1.0);
                        (mean - tcrit * se, mean + tcrit * se)
                    } else {
                        (f64::NAN, f64::NAN)
                    };
                    last_r.clear();
                    last_r.insert("N".to_string(), Cell::Number(n));
                    last_r.insert("mean".to_string(), Cell::Number(mean));
                    last_r.insert("se".to_string(), Cell::Number(se));
                    if lb.is_finite() {
                        last_r.insert("lb".to_string(), Cell::Number(lb));
                        last_r.insert("ub".to_string(), Cell::Number(ub));
                    }
                    last_r.insert("level".to_string(), Cell::Number(level));
                    if !quiet {
                        println!(
                            "{vname:>12}   {n:>9.0} {:>11} {:>11}   {:>10}  {:>10}",
                            fmt_ci(mean, &vfmt),
                            fmt_ci(se, &vfmt),
                            fmt_ci(lb, &vfmt),
                            fmt_ci(ub, &vfmt)
                        );
                    }
                }
            }
        }
        if !quiet && printed_star_note {
            println!("(*) one-sided, {:.1}% confidence interval", 100.0 - 100.0 * alpha / 2.0);
        }
        if !quiet && skipped_nonbinary {
            println!("Note: The results are produced only for binary (0/1) variables.");
        }
        self.r_results = last_r;
        Ok(())
    }

    /// `[R] ztest` immediate `ztesti` (4-arg one-sample & 6-arg two-sample normal z-test).
    pub(super) fn exec_ztesti(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else {
                return Err(crate::errors::rc_err(198, format!("ztesti option is not implemented: {opt}")));
            }
        }
        let env = self.scalar_env();
        let mut nums = Vec::new();
        for tok in main.split_whitespace() {
            match evaluate(tok, &env)? {
                Cell::Number(v) if v.is_finite() => nums.push(v),
                _ => return Err(crate::errors::rc_err(198, format!("ztesti invalid numeric argument '{tok}'"))),
            }
        }
        let alpha = 1.0 - level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let lvl_txt = coef_table::fmt_level(level);
        if nums.len() == 4 {
            let (n, mean, sd, mu0) = (nums[0], nums[1], nums[2], nums[3]);
            if n <= 0.0 || sd <= 0.0 {
                return Err(crate::errors::rc_err(198, "ztesti requires N > 0 and sd > 0"));
            }
            let se = sd / n.sqrt();
            let z = (mean - mu0) / se;
            let p_l = crate::regression::normal_cdf(z);
            let p_u = 1.0 - p_l;
            let p = 2.0 * p_l.min(p_u);
            let lb = mean - zcrit * se;
            let ub = mean + zcrit * se;
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("N_1".to_string(), Cell::Number(n));
            self.r_results.insert("mu".to_string(), Cell::Number(mean));
            self.r_results.insert("mu_1".to_string(), Cell::Number(mean));
            self.r_results.insert("sd".to_string(), Cell::Number(sd));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            self.r_results.insert("z".to_string(), Cell::Number(z));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                let mu0_txt = coef_table::fmt_g(mu0, 9);
                println!("One-sample z test");
                println!();
                println!("             Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
                println!("---------------------------------------------------------------------------");
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "x",
                    n,
                    coef_table::fmt_g(mean, 9),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(sd, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                );
                println!("---------------------------------------------------------------------------");
                println!("    mean = mean(x)                                              z = {z:>8.4}");
                println!("H0: mean = {mu0_txt}");
                println!();
                println!("    Ha: mean < {mu0_txt}            Ha: mean != {mu0_txt}            Ha: mean > {mu0_txt}");
                println!("Pr(Z < z) = {p_l:.4}         Pr(|Z| > |z|) = {p:.4}         Pr(Z > z) = {p_u:.4}");
            }
            Ok(())
        } else if nums.len() == 6 {
            let (n1, m1, sd1, n2, m2, sd2) = (nums[0], nums[1], nums[2], nums[3], nums[4], nums[5]);
            if n1 <= 0.0 || n2 <= 0.0 || sd1 <= 0.0 || sd2 <= 0.0 {
                return Err(crate::errors::rc_err(198, "ztesti requires positive N and sd"));
            }
            let se1 = sd1 / n1.sqrt();
            let se2 = sd2 / n2.sqrt();
            let se_diff = (se1 * se1 + se2 * se2).sqrt();
            let diff = m1 - m2;
            let z = diff / se_diff;
            let p_l = crate::regression::normal_cdf(z);
            let p_u = 1.0 - p_l;
            let p = 2.0 * p_l.min(p_u);
            let lb1 = m1 - zcrit * se1;
            let ub1 = m1 + zcrit * se1;
            let lb2 = m2 - zcrit * se2;
            let ub2 = m2 + zcrit * se2;
            let lb_diff = diff - zcrit * se_diff;
            let ub_diff = diff + zcrit * se_diff;
            self.r_results.clear();
            self.r_results.insert("N_1".to_string(), Cell::Number(n1));
            self.r_results.insert("N_2".to_string(), Cell::Number(n2));
            self.r_results.insert("mu_1".to_string(), Cell::Number(m1));
            self.r_results.insert("mu_2".to_string(), Cell::Number(m2));
            self.r_results.insert("mu_diff".to_string(), Cell::Number(diff));
            self.r_results.insert("sd_1".to_string(), Cell::Number(sd1));
            self.r_results.insert("sd_2".to_string(), Cell::Number(sd2));
            self.r_results.insert("se1".to_string(), Cell::Number(se1));
            self.r_results.insert("se2".to_string(), Cell::Number(se2));
            self.r_results.insert("se_diff".to_string(), Cell::Number(se_diff));
            self.r_results.insert("se".to_string(), Cell::Number(se_diff));
            self.r_results.insert("lb1".to_string(), Cell::Number(lb1));
            self.r_results.insert("ub1".to_string(), Cell::Number(ub1));
            self.r_results.insert("lb2".to_string(), Cell::Number(lb2));
            self.r_results.insert("ub2".to_string(), Cell::Number(ub2));
            self.r_results.insert("lb_diff".to_string(), Cell::Number(lb_diff));
            self.r_results.insert("ub_diff".to_string(), Cell::Number(ub_diff));
            self.r_results.insert("z".to_string(), Cell::Number(z));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                println!("Two-sample z test");
                println!();
                println!("             Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]");
                println!("---------------------------------------------------------------------------");
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "x",
                    n1,
                    coef_table::fmt_g(m1, 9),
                    coef_table::fmt_g(se1, 9),
                    coef_table::fmt_g(sd1, 9),
                    coef_table::fmt_g(lb1, 9),
                    coef_table::fmt_g(ub1, 9),
                );
                println!(
                    "{:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}",
                    "y",
                    n2,
                    coef_table::fmt_g(m2, 9),
                    coef_table::fmt_g(se2, 9),
                    coef_table::fmt_g(sd2, 9),
                    coef_table::fmt_g(lb2, 9),
                    coef_table::fmt_g(ub2, 9),
                );
                println!("---------------------------------------------------------------------------");
                println!(
                    "{:>8}          {:>10}  {:>10}              {:>10}  {:>10}",
                    "diff",
                    coef_table::fmt_g(diff, 9),
                    coef_table::fmt_g(se_diff, 9),
                    coef_table::fmt_g(lb_diff, 9),
                    coef_table::fmt_g(ub_diff, 9),
                );
                println!("---------------------------------------------------------------------------");
                println!("    diff = mean(x) - mean(y)                                    z = {z:>8.4}");
                println!("H0: diff = 0");
                println!();
                println!("    Ha: diff < 0                Ha: diff != 0                Ha: diff > 0");
                println!("Pr(Z < z) = {p_l:.4}          Pr(|Z| > |z|) = {p:.4}          Pr(Z > z) = {p_u:.4}");
            }
            Ok(())
        } else {
            Err(crate::errors::rc_err(198, "ztesti requires 4 or 6 numeric arguments"))
        }
    }

    /// `[R] ztest` (one-sample, two-sample `by()` / `unpaired`, paired `corr()` / `sddiff()`, and cluster-adjusted).
    pub(super) fn exec_ztest(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        let mut sd_opt: Option<f64> = None;
        let mut sd1_opt: Option<f64> = None;
        let mut sd2_opt: Option<f64> = None;
        let mut sddiff_opt: Option<f64> = None;
        let mut corr_opt: Option<f64> = None;
        let mut by_var: Option<String> = None;
        let mut unpaired = false;
        let mut cluster_var: Option<String> = None;
        let mut rho_opt: Option<f64> = None;
        let mut rho1_opt: Option<f64> = None;
        let mut rho2_opt: Option<f64> = None;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else if let Some(inner) = parse_paren_option(&opt, &["sd"]) {
                let v: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid sd({inner})")))?;
                if v <= 0.0 {
                    return Err(crate::errors::rc_err(198, "sd() must be positive"));
                }
                sd_opt = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["sd1"]) {
                let v: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid sd1({inner})")))?;
                if v <= 0.0 {
                    return Err(crate::errors::rc_err(198, "sd1() must be positive"));
                }
                sd1_opt = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["sd2"]) {
                let v: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid sd2({inner})")))?;
                if v <= 0.0 {
                    return Err(crate::errors::rc_err(198, "sd2() must be positive"));
                }
                sd2_opt = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["sddiff"]) {
                let v: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid sddiff({inner})")))?;
                if v <= 0.0 {
                    return Err(crate::errors::rc_err(198, "sddiff() must be positive"));
                }
                sddiff_opt = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["corr"]) {
                let v: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid corr({inner})")))?;
                if !(-1.0..=1.0).contains(&v) {
                    return Err(crate::errors::rc_err(198, "corr() must be between -1 and 1"));
                }
                corr_opt = Some(v);
            } else if let Some(inner) = parse_paren_option(&opt, &["by"]) {
                by_var = Some(inner.trim().to_string());
            } else if opt.eq_ignore_ascii_case("unpaired") {
                unpaired = true;
            } else if let Some(inner) = parse_paren_option(&opt, &["cluster", "cl"]) {
                cluster_var = Some(inner.trim().to_string());
            } else if let Some(inner) = parse_paren_option(&opt, &["rho"]) {
                let rv: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid rho({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho() must be between -1 and 1"));
                }
                rho_opt = Some(rv);
            } else if let Some(inner) = parse_paren_option(&opt, &["rho1"]) {
                let rv: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid rho1({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho1() must be between -1 and 1"));
                }
                rho1_opt = Some(rv);
            } else if let Some(inner) = parse_paren_option(&opt, &["rho2"]) {
                let rv: f64 = inner.trim().parse().map_err(|_| crate::errors::rc_err(198, format!("invalid rho2({inner})")))?;
                if !(-1.0..=1.0).contains(&rv) {
                    return Err(crate::errors::rc_err(198, "rho2() must be between -1 and 1"));
                }
                rho2_opt = Some(rv);
            } else {
                return Err(crate::errors::rc_err(198, format!("ztest option is not implemented: {opt}")));
            }
        }
        if sd_opt.is_some() && (sd1_opt.is_some() || sd2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "sd() may not be combined with sd1() or sd2()"));
        }
        if sd1_opt.is_some() != sd2_opt.is_some() {
            return Err(crate::errors::rc_err(198, "sd1() and sd2() must be specified together"));
        }
        if sddiff_opt.is_some() && (corr_opt.is_some() || sd_opt.is_some() || sd1_opt.is_some() || sd2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "sddiff() may not be combined with corr(), sd(), sd1(), or sd2()"));
        }
        if cluster_var.is_none() && (rho_opt.is_some() || rho1_opt.is_some() || rho2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "rho()/rho1()/rho2() require cluster()"));
        }
        if rho_opt.is_some() && (rho1_opt.is_some() || rho2_opt.is_some()) {
            return Err(crate::errors::rc_err(198, "rho() may not be combined with rho1() or rho2()"));
        }
        if rho1_opt.is_some() != rho2_opt.is_some() {
            return Err(crate::errors::rc_err(198, "rho1() and rho2() must be specified together"));
        }

        let (expr_part, qualifiers) = split_qualifiers(main.trim())?;
        let alpha = 1.0 - level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let lvl_txt = coef_table::fmt_level(level);

        let build_two_sample_z = |col_hdr: &str,
                                  lbl1: &str,
                                  lbl2: &str,
                                  n1: f64,
                                  n2: f64,
                                  m1: f64,
                                  m2: f64,
                                  sd1: f64,
                                  sd2: f64,
                                  se1: f64,
                                  se2: f64,
                                  se_diff: f64,
                                  common_sd: Option<f64>,
                                  cl_hdr: Option<String>|
         -> (HashMap<String, Cell>, String) {
            let diff = m1 - m2;
            let z = diff / se_diff;
            let p_l = crate::regression::normal_cdf(z);
            let p_u = 1.0 - p_l;
            let p = 2.0 * p_l.min(p_u);
            let lb1 = m1 - zcrit * se1;
            let ub1 = m1 + zcrit * se1;
            let lb2 = m2 - zcrit * se2;
            let ub2 = m2 + zcrit * se2;
            let lb_diff = diff - zcrit * se_diff;
            let ub_diff = diff + zcrit * se_diff;
            let mut r_map = HashMap::new();
            r_map.insert("N_1".to_string(), Cell::Number(n1));
            r_map.insert("N_2".to_string(), Cell::Number(n2));
            r_map.insert("mu_1".to_string(), Cell::Number(m1));
            r_map.insert("mu_2".to_string(), Cell::Number(m2));
            r_map.insert("mu_diff".to_string(), Cell::Number(diff));
            if let Some(cs) = common_sd {
                r_map.insert("sd".to_string(), Cell::Number(cs));
            }
            r_map.insert("sd_1".to_string(), Cell::Number(sd1));
            r_map.insert("sd_2".to_string(), Cell::Number(sd2));
            r_map.insert("se1".to_string(), Cell::Number(se1));
            r_map.insert("se2".to_string(), Cell::Number(se2));
            r_map.insert("se_diff".to_string(), Cell::Number(se_diff));
            r_map.insert("se".to_string(), Cell::Number(se_diff));
            r_map.insert("lb1".to_string(), Cell::Number(lb1));
            r_map.insert("ub1".to_string(), Cell::Number(ub1));
            r_map.insert("lb2".to_string(), Cell::Number(lb2));
            r_map.insert("ub2".to_string(), Cell::Number(ub2));
            r_map.insert("lb_diff".to_string(), Cell::Number(lb_diff));
            r_map.insert("ub_diff".to_string(), Cell::Number(ub_diff));
            r_map.insert("z".to_string(), Cell::Number(z));
            r_map.insert("p".to_string(), Cell::Number(p));
            r_map.insert("p_l".to_string(), Cell::Number(p_l));
            r_map.insert("p_u".to_string(), Cell::Number(p_u));
            r_map.insert("level".to_string(), Cell::Number(level));

            let header = cl_hdr.unwrap_or_else(|| "Two-sample z test".to_string());
            let tbl = format!(
                "{header}\n\
                 \n\
                 {col_hdr:>8}     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]\n\
                 ---------------------------------------------------------------------------\n\
                 {lbl1:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                 {lbl2:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                 ---------------------------------------------------------------------------\n\
                 {:>8}          {:>10}  {:>10}              {:>10}  {:>10}\n\
                 ---------------------------------------------------------------------------\n\
                     diff = mean({lbl1}) - mean({lbl2})                            z = {z:>8.4}\n\
                 H0: diff = 0\n\
                 \n\
                     Ha: diff < 0                Ha: diff != 0                Ha: diff > 0\n\
                 Pr(Z < z) = {p_l:.4}          Pr(|Z| > |z|) = {p:.4}          Pr(Z > z) = {p_u:.4}",
                n1,
                coef_table::fmt_g(m1, 9),
                coef_table::fmt_g(se1, 9),
                coef_table::fmt_g(sd1, 9),
                coef_table::fmt_g(lb1, 9),
                coef_table::fmt_g(ub1, 9),
                n2,
                coef_table::fmt_g(m2, 9),
                coef_table::fmt_g(se2, 9),
                coef_table::fmt_g(sd2, 9),
                coef_table::fmt_g(lb2, 9),
                coef_table::fmt_g(ub2, 9),
                "diff",
                coef_table::fmt_g(diff, 9),
                coef_table::fmt_g(se_diff, 9),
                coef_table::fmt_g(lb_diff, 9),
                coef_table::fmt_g(ub_diff, 9),
            );
            (r_map, tbl)
        };

        let (r_map, output) = {
            let ds = self.dataset.as_ref().ok_or_else(|| "no data in memory".to_string())?;
            let mask = self.selected_mask(ds, &qualifiers)?;

            if let Some(gname_raw) = by_var {
                if sddiff_opt.is_some() || corr_opt.is_some() {
                    return Err(crate::errors::rc_err(198, "sddiff()/corr() may not be combined with by()"));
                }
                let vcol = ds.column_index(expr_part.trim())?;
                let gcol = ds.column_index(&gname_raw)?;
                let gname = ds.variables[gcol].name.clone();
                let cl_col = match &cluster_var {
                    Some(cv) => {
                        if rho_opt.is_none() && rho1_opt.is_none() {
                            return Err(crate::errors::rc_err(
                                198,
                                "cluster() requires rho() or both rho1() and rho2()",
                            ));
                        }
                        Some(ds.column_index(cv)?)
                    }
                    None => None,
                };
                let mut groups: std::collections::BTreeMap<String, (String, Vec<f64>, HashMap<String, usize>)> =
                    std::collections::BTreeMap::new();
                for (r, &selected) in mask.iter().enumerate().take(ds.row_count()) {
                    if !selected {
                        continue;
                    }
                    let Some(val) = ds.rows[r][vcol].as_number() else {
                        continue;
                    };
                    if ds.rows[r][gcol].is_missing() {
                        continue;
                    }
                    let cl_key = if let Some(cc) = cl_col {
                        if ds.rows[r][cc].is_missing() {
                            continue;
                        }
                        Some(format_cell_for_display(&ds.rows[r][cc]))
                    } else {
                        None
                    };
                    let (key, lbl) = match &ds.rows[r][gcol] {
                        Cell::Number(gv) => {
                            let disp = coef_table::fmt_g(*gv, 9);
                            let l = coef_table::lookup_value_label(Some(ds), &gname, &disp)
                                .unwrap_or(disp);
                            (format!("{gv:020.6}"), l)
                        }
                        Cell::String(s) => (s.clone(), s.clone()),
                        _ => continue,
                    };
                    let entry = groups
                        .entry(key)
                        .or_insert_with(|| (lbl, Vec::new(), HashMap::new()));
                    entry.1.push(val);
                    if let Some(ck) = cl_key {
                        *entry.2.entry(ck).or_insert(0) += 1;
                    }
                }
                if groups.len() != 2 {
                    return Err(crate::errors::rc_err(420, "ztest by() requires exactly 2 groups"));
                }
                let mut it = groups.into_values();
                let (lbl1, g1, cl1) = it.next().unwrap();
                let (lbl2, g2, cl2) = it.next().unwrap();
                let (n1, n2) = (g1.len() as f64, g2.len() as f64);
                let m1 = g1.iter().sum::<f64>() / n1;
                let m2 = g2.iter().sum::<f64>() / n2;
                let (sd1, sd2, common_sd) = if let (Some(s1), Some(s2)) = (sd1_opt, sd2_opt) {
                    (s1, s2, None)
                } else {
                    let s = sd_opt.unwrap_or(1.0);
                    (s, s, Some(s))
                };
                if let Some(cc) = cl_col {
                    let cl_name = ds.variables[cc].name.clone();
                    let rho1 = rho_opt.or(rho1_opt).unwrap();
                    let rho2 = rho_opt.or(rho2_opt).unwrap();
                    let (k1, m1_cl, cv1, c_adj1) = Self::cluster_adj_stats(&cl1, rho1)?;
                    let (k2, m2_cl, cv2, c_adj2) = Self::cluster_adj_stats(&cl2, rho2)?;
                    let se1 = c_adj1 * sd1 / n1.sqrt();
                    let se2 = c_adj2 * sd2 / n2.sqrt();
                    let se_diff = (se1 * se1 + se2 * se2).sqrt();
                    let sz1_line = if cv1 < 1e-12 {
                        format!("  Cluster size       = {:>10}", coef_table::fmt_g(m1_cl, 9))
                    } else {
                        format!("  Avg. cluster size  = {:>10.2}", m1_cl)
                    };
                    let sz2_line = if cv2 < 1e-12 {
                        format!("Cluster size       = {:>10}", coef_table::fmt_g(m2_cl, 9))
                    } else {
                        format!("Avg. cluster size  = {:>10.2}", m2_cl)
                    };
                    let cv_row = if cv1 < 1e-12 && cv2 < 1e-12 {
                        String::new()
                    } else {
                        let c1_txt = if cv1 < 1e-12 {
                            "                                ".to_string()
                        } else {
                            format!("  CV cluster size    = {:>10.4}", cv1)
                        };
                        let c2_txt = if cv2 < 1e-12 {
                            String::new()
                        } else {
                            format!("CV cluster size    = {:>10.4}", cv2)
                        };
                        format!("{c1_txt:<45}{c2_txt}\n")
                    };
                    let cl_hdr = format!(
                        "Two-sample z test\n\
                         Cluster variable: {cl_name}\n\
                         Group: {lbl1:<38}Group: {lbl2}\n\
                         {}            Number of clusters = {:>10}\n\
                         {sz1_line}            {sz2_line}\n\
                         {cv_row}\
                         {}            Intraclass corr.   = {:>10.4}",
                        format_args!("  Number of clusters = {:>10}", k1),
                        k2,
                        format_args!("  Intraclass corr.   = {:>10.4}", rho1),
                        rho2,
                    );
                    let (mut r_map, tbl) = build_two_sample_z(
                        "Group",
                        &lbl1,
                        &lbl2,
                        n1,
                        n2,
                        m1,
                        m2,
                        sd1,
                        sd2,
                        se1,
                        se2,
                        se_diff,
                        common_sd,
                        Some(cl_hdr),
                    );
                    r_map.insert("K_1".to_string(), Cell::Number(k1 as f64));
                    r_map.insert("K_2".to_string(), Cell::Number(k2 as f64));
                    r_map.insert("M_1".to_string(), Cell::Number(m1_cl));
                    r_map.insert("M_2".to_string(), Cell::Number(m2_cl));
                    r_map.insert("rho1".to_string(), Cell::Number(rho1));
                    r_map.insert("rho2".to_string(), Cell::Number(rho2));
                    if let Some(rv) = rho_opt {
                        r_map.insert("rho".to_string(), Cell::Number(rv));
                    }
                    r_map.insert("CV_cluster1".to_string(), Cell::Number(cv1));
                    r_map.insert("CV_cluster2".to_string(), Cell::Number(cv2));
                    (r_map, tbl)
                } else {
                    let se1 = sd1 / n1.sqrt();
                    let se2 = sd2 / n2.sqrt();
                    let se_diff = (se1 * se1 + se2 * se2).sqrt();
                    build_two_sample_z(
                        "Group", &lbl1, &lbl2, n1, n2, m1, m2, sd1, sd2, se1, se2, se_diff,
                        common_sd, None,
                    )
                }
            } else {
                let (lhs, rhs) = if let Some((l, r)) = expr_part.split_once("==") {
                    (l.trim(), r.trim())
                } else if let Some((l, r)) = expr_part.split_once('=') {
                    (l.trim(), r.trim())
                } else {
                    return Err(crate::errors::rc_err(198, "ztest requires var == # or var1 == var2"));
                };
                let col1 = ds.column_index(lhs)?;
                let var1 = ds.variables[col1].name.clone();
                if let Some(col2) = rhs.parse::<f64>().err().and_then(|_| ds.column_index(rhs).ok()) {
                    if cluster_var.is_some() {
                        return Err(crate::errors::rc_err(
                            198,
                            "cluster() is not allowed with two-variable ztest",
                        ));
                    }
                    let var2 = ds.variables[col2].name.clone();
                    if unpaired {
                        if sddiff_opt.is_some() || corr_opt.is_some() {
                            return Err(crate::errors::rc_err(
                                198,
                                "sddiff()/corr() may not be combined with unpaired",
                            ));
                        }
                        let g1: Vec<f64> = (0..ds.row_count())
                            .filter(|&r| mask[r])
                            .filter_map(|r| ds.rows[r][col1].as_number())
                            .collect();
                        let g2: Vec<f64> = (0..ds.row_count())
                            .filter(|&r| mask[r])
                            .filter_map(|r| ds.rows[r][col2].as_number())
                            .collect();
                        let (n1, n2) = (g1.len() as f64, g2.len() as f64);
                        if n1 == 0.0 || n2 == 0.0 {
                            return Err(crate::errors::rc_err(2000, "no observations"));
                        }
                        let m1 = g1.iter().sum::<f64>() / n1;
                        let m2 = g2.iter().sum::<f64>() / n2;
                        let (sd1, sd2, common_sd) = if let (Some(s1), Some(s2)) = (sd1_opt, sd2_opt) {
                            (s1, s2, None)
                        } else {
                            let s = sd_opt.unwrap_or(1.0);
                            (s, s, Some(s))
                        };
                        let se1 = sd1 / n1.sqrt();
                        let se2 = sd2 / n2.sqrt();
                        let se_diff = (se1 * se1 + se2 * se2).sqrt();
                        build_two_sample_z(
                            "Variable", &var1, &var2, n1, n2, m1, m2, sd1, sd2, se1, se2, se_diff,
                            common_sd, None,
                        )
                    } else {
                        let pairs: Vec<(f64, f64)> = (0..ds.row_count())
                            .filter(|&r| mask[r])
                            .filter_map(|r| match (ds.rows[r][col1].as_number(), ds.rows[r][col2].as_number()) {
                                (Some(a), Some(b)) => Some((a, b)),
                                _ => None,
                            })
                            .collect();
                        let n = pairs.len() as f64;
                        if n == 0.0 {
                            return Err(crate::errors::rc_err(2000, "no observations"));
                        }
                        let m1 = pairs.iter().map(|&(a, _)| a).sum::<f64>() / n;
                        let m2 = pairs.iter().map(|&(_, b)| b).sum::<f64>() / n;
                        let mean_d = m1 - m2;

                        let mut r_map = HashMap::new();
                        if let Some(rho_pair) = corr_opt {
                            let (sd1, sd2, common_sd) = if let (Some(s1), Some(s2)) = (sd1_opt, sd2_opt) {
                                (s1, s2, None)
                            } else {
                                let s = sd_opt.unwrap_or(1.0);
                                (s, s, Some(s))
                            };
                            let var_d = sd1 * sd1 + sd2 * sd2 - 2.0 * rho_pair * sd1 * sd2;
                            if var_d <= 0.0 {
                                return Err(crate::errors::rc_err(198, "implied sddiff must be positive"));
                            }
                            let sd_diff = var_d.sqrt();
                            let se1 = sd1 / n.sqrt();
                            let se2 = sd2 / n.sqrt();
                            let se_diff = sd_diff / n.sqrt();
                            let z = mean_d / se_diff;
                            let p_l = crate::regression::normal_cdf(z);
                            let p_u = 1.0 - p_l;
                            let p = 2.0 * p_l.min(p_u);
                            let lb1 = m1 - zcrit * se1;
                            let ub1 = m1 + zcrit * se1;
                            let lb2 = m2 - zcrit * se2;
                            let ub2 = m2 + zcrit * se2;
                            let lb_d = mean_d - zcrit * se_diff;
                            let ub_d = mean_d + zcrit * se_diff;
                            r_map.insert("N_1".to_string(), Cell::Number(n));
                            r_map.insert("N_2".to_string(), Cell::Number(n));
                            r_map.insert("mu_1".to_string(), Cell::Number(m1));
                            r_map.insert("mu_2".to_string(), Cell::Number(m2));
                            r_map.insert("mu_diff".to_string(), Cell::Number(mean_d));
                            r_map.insert("corr".to_string(), Cell::Number(rho_pair));
                            if let Some(cs) = common_sd {
                                r_map.insert("sd".to_string(), Cell::Number(cs));
                            }
                            r_map.insert("sd_1".to_string(), Cell::Number(sd1));
                            r_map.insert("sd_2".to_string(), Cell::Number(sd2));
                            r_map.insert("sd_diff".to_string(), Cell::Number(sd_diff));
                            r_map.insert("se1".to_string(), Cell::Number(se1));
                            r_map.insert("se2".to_string(), Cell::Number(se2));
                            r_map.insert("se_diff".to_string(), Cell::Number(se_diff));
                            r_map.insert("se".to_string(), Cell::Number(se_diff));
                            r_map.insert("lb1".to_string(), Cell::Number(lb1));
                            r_map.insert("ub1".to_string(), Cell::Number(ub1));
                            r_map.insert("lb2".to_string(), Cell::Number(lb2));
                            r_map.insert("ub2".to_string(), Cell::Number(ub2));
                            r_map.insert("lb_diff".to_string(), Cell::Number(lb_d));
                            r_map.insert("ub_diff".to_string(), Cell::Number(ub_d));
                            r_map.insert("z".to_string(), Cell::Number(z));
                            r_map.insert("p".to_string(), Cell::Number(p));
                            r_map.insert("p_l".to_string(), Cell::Number(p_l));
                            r_map.insert("p_u".to_string(), Cell::Number(p_u));
                            r_map.insert("level".to_string(), Cell::Number(level));
                            let tbl = format!(
                                "Paired z test\n\
                                 \n\
                                 Variable     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]\n\
                                 ---------------------------------------------------------------------------\n\
                                 {var1:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                                 {var2:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                                 ---------------------------------------------------------------------------\n\
                                 {:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                                 ---------------------------------------------------------------------------\n\
                                  mean(diff) = mean({var1} - {var2})                            z = {z:>8.4}\n\
                                 H0: mean(diff) = 0\n\
                                 \n\
                                 Ha: mean(diff) < 0          Ha: mean(diff) != 0          Ha: mean(diff) > 0\n\
                                 Pr(Z < z) = {p_l:.4}        Pr(|Z| > |z|) = {p:.4}        Pr(Z > z) = {p_u:.4}",
                                n,
                                coef_table::fmt_g(m1, 9),
                                coef_table::fmt_g(se1, 9),
                                coef_table::fmt_g(sd1, 9),
                                coef_table::fmt_g(lb1, 9),
                                coef_table::fmt_g(ub1, 9),
                                n,
                                coef_table::fmt_g(m2, 9),
                                coef_table::fmt_g(se2, 9),
                                coef_table::fmt_g(sd2, 9),
                                coef_table::fmt_g(lb2, 9),
                                coef_table::fmt_g(ub2, 9),
                                "diff",
                                n,
                                coef_table::fmt_g(mean_d, 9),
                                coef_table::fmt_g(se_diff, 9),
                                coef_table::fmt_g(sd_diff, 9),
                                coef_table::fmt_g(lb_d, 9),
                                coef_table::fmt_g(ub_d, 9),
                            );
                            (r_map, tbl)
                        } else if let Some(sd_diff) = sddiff_opt {
                            let se_diff = sd_diff / n.sqrt();
                            let z = mean_d / se_diff;
                            let p_l = crate::regression::normal_cdf(z);
                            let p_u = 1.0 - p_l;
                            let p = 2.0 * p_l.min(p_u);
                            let lb_d = mean_d - zcrit * se_diff;
                            let ub_d = mean_d + zcrit * se_diff;
                            r_map.insert("N_1".to_string(), Cell::Number(n));
                            r_map.insert("N_2".to_string(), Cell::Number(n));
                            r_map.insert("mu_1".to_string(), Cell::Number(m1));
                            r_map.insert("mu_2".to_string(), Cell::Number(m2));
                            r_map.insert("mu_diff".to_string(), Cell::Number(mean_d));
                            r_map.insert("sd_diff".to_string(), Cell::Number(sd_diff));
                            r_map.insert("se_diff".to_string(), Cell::Number(se_diff));
                            r_map.insert("se".to_string(), Cell::Number(se_diff));
                            r_map.insert("lb_diff".to_string(), Cell::Number(lb_d));
                            r_map.insert("ub_diff".to_string(), Cell::Number(ub_d));
                            r_map.insert("z".to_string(), Cell::Number(z));
                            r_map.insert("p".to_string(), Cell::Number(p));
                            r_map.insert("p_l".to_string(), Cell::Number(p_l));
                            r_map.insert("p_u".to_string(), Cell::Number(p_u));
                            r_map.insert("level".to_string(), Cell::Number(level));
                            let tbl = format!(
                                "Paired z test\n\
                                 \n\
                                 Variable     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]\n\
                                 ---------------------------------------------------------------------------\n\
                                 {:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                                 ---------------------------------------------------------------------------\n\
                                  mean(diff) = mean({var1} - {var2})                            z = {z:>8.4}\n\
                                 H0: mean(diff) = 0\n\
                                 \n\
                                 Ha: mean(diff) < 0          Ha: mean(diff) != 0          Ha: mean(diff) > 0\n\
                                 Pr(Z < z) = {p_l:.4}        Pr(|Z| > |z|) = {p:.4}        Pr(Z > z) = {p_u:.4}",
                                "diff",
                                n,
                                coef_table::fmt_g(mean_d, 9),
                                coef_table::fmt_g(se_diff, 9),
                                coef_table::fmt_g(sd_diff, 9),
                                coef_table::fmt_g(lb_d, 9),
                                coef_table::fmt_g(ub_d, 9),
                            );
                            (r_map, tbl)
                        } else {
                            return Err(crate::errors::rc_err(
                                198,
                                "paired ztest requires either sddiff() or corr()",
                            ));
                        }
                    }
                } else {
                    if rho1_opt.is_some() || rho2_opt.is_some() {
                        return Err(crate::errors::rc_err(
                            198,
                            "rho1() and rho2() are only allowed with two-sample ztest, by()",
                        ));
                    }
                    if sddiff_opt.is_some() || corr_opt.is_some() {
                        return Err(crate::errors::rc_err(
                            198,
                            "sddiff()/corr() are only allowed with paired ztest",
                        ));
                    }
                    let env = self.scalar_env();
                    let mu0 = match evaluate(rhs, &env)? {
                        Cell::Number(v) if v.is_finite() => v,
                        _ => return Err(crate::errors::rc_err(198, format!("ztest invalid hypothesized mean '{rhs}'"))),
                    };
                    let cl_col = match &cluster_var {
                        Some(cv) => {
                            if rho_opt.is_none() {
                                return Err(crate::errors::rc_err(198, "cluster() requires rho()"));
                            }
                            Some(ds.column_index(cv)?)
                        }
                        None => None,
                    };
                    let mut vals = Vec::new();
                    let mut cl_counts: HashMap<String, usize> = HashMap::new();
                    for r in 0..ds.row_count() {
                        if !mask[r] {
                            continue;
                        }
                        let Some(v) = ds.rows[r][col1].as_number() else {
                            continue;
                        };
                        if let Some(cc) = cl_col {
                            if ds.rows[r][cc].is_missing() {
                                continue;
                            }
                            *cl_counts
                                .entry(format_cell_for_display(&ds.rows[r][cc]))
                                .or_insert(0) += 1;
                        }
                        vals.push(v);
                    }
                    let n = vals.len() as f64;
                    if n == 0.0 {
                        return Err(crate::errors::rc_err(2000, "no observations"));
                    }
                    let mean = vals.iter().sum::<f64>() / n;
                    let sd = sd_opt.unwrap_or(1.0);
                    let mut se = sd / n.sqrt();
                    let mut r_map = HashMap::new();
                    let cl_hdr = if let Some(cc) = cl_col {
                        let cl_name = ds.variables[cc].name.clone();
                        let rho = rho_opt.unwrap();
                        let (k, m_avg, cv, c_adj) = Self::cluster_adj_stats(&cl_counts, rho)?;
                        se *= c_adj;
                        r_map.insert("K".to_string(), Cell::Number(k as f64));
                        r_map.insert("M".to_string(), Cell::Number(m_avg));
                        r_map.insert("rho".to_string(), Cell::Number(rho));
                        r_map.insert("CV_cluster".to_string(), Cell::Number(cv));
                        if cv < 1e-12 {
                            format!(
                                "One-sample z test                                     Number of clusters = {:>10}\n\
                                 Cluster variable: {cl_name:<36}Cluster size       = {:>10}\n\
                                                                                       Intraclass corr.   = {:>10.4}",
                                k,
                                coef_table::fmt_g(m_avg, 9),
                                rho,
                            )
                        } else {
                            format!(
                                "One-sample z test                                     Number of clusters = {:>10}\n\
                                 Cluster variable: {cl_name:<36}Avg. cluster size  = {:>10.2}\n\
                                                                                       CV cluster size    = {:>10.4}\n\
                                                                                       Intraclass corr.   = {:>10.4}",
                                k, m_avg, cv, rho,
                            )
                        }
                    } else {
                        "One-sample z test".to_string()
                    };
                    let z = (mean - mu0) / se;
                    let p_l = crate::regression::normal_cdf(z);
                    let p_u = 1.0 - p_l;
                    let p = 2.0 * p_l.min(p_u);
                    let lb = mean - zcrit * se;
                    let ub = mean + zcrit * se;
                    r_map.insert("N".to_string(), Cell::Number(n));
                    r_map.insert("N_1".to_string(), Cell::Number(n));
                    r_map.insert("mu".to_string(), Cell::Number(mean));
                    r_map.insert("mu_1".to_string(), Cell::Number(mean));
                    r_map.insert("sd".to_string(), Cell::Number(sd));
                    r_map.insert("se".to_string(), Cell::Number(se));
                    r_map.insert("lb".to_string(), Cell::Number(lb));
                    r_map.insert("ub".to_string(), Cell::Number(ub));
                    r_map.insert("z".to_string(), Cell::Number(z));
                    r_map.insert("p".to_string(), Cell::Number(p));
                    r_map.insert("p_l".to_string(), Cell::Number(p_l));
                    r_map.insert("p_u".to_string(), Cell::Number(p_u));
                    r_map.insert("level".to_string(), Cell::Number(level));
                    let mu0_txt = coef_table::fmt_g(mu0, 9);
                    let tbl = format!(
                        "{cl_hdr}\n\
                         \n\
                         Variable     Obs        Mean   Std. err.   Std. dev.   [{lvl_txt}% conf. interval]\n\
                         ---------------------------------------------------------------------------\n\
                         {var1:>8}   {:>5.0}  {:>10}  {:>10}  {:>10}  {:>10}  {:>10}\n\
                         ---------------------------------------------------------------------------\n\
                             mean = mean({var1})                                          z = {z:>8.4}\n\
                         H0: mean = {mu0_txt}\n\
                         \n\
                             Ha: mean < {mu0_txt}            Ha: mean != {mu0_txt}            Ha: mean > {mu0_txt}\n\
                         Pr(Z < z) = {p_l:.4}         Pr(|Z| > |z|) = {p:.4}         Pr(Z > z) = {p_u:.4}",
                        n,
                        coef_table::fmt_g(mean, 9),
                        coef_table::fmt_g(se, 9),
                        coef_table::fmt_g(sd, 9),
                        coef_table::fmt_g(lb, 9),
                        coef_table::fmt_g(ub, 9),
                    );
                    (r_map, tbl)
                }
            }
        };

        self.r_results = r_map;
        if !quiet {
            println!("{output}");
        }
        Ok(())
    }

    /// `[R] prtest` immediate `prtesti` (3-arg one-sample & 4-arg two-sample proportion z-test).
    pub(super) fn exec_prtesti(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        let mut count_mode = false;
        for opt in split_option_tokens(options) {
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else if matches!(opt.to_ascii_lowercase().as_str(), "count" | "c" | "co" | "cou" | "coun") {
                count_mode = true;
            } else {
                return Err(crate::errors::rc_err(198, format!("prtesti option is not implemented: {opt}")));
            }
        }
        let env = self.scalar_env();
        let mut nums = Vec::new();
        for tok in main.split_whitespace() {
            match evaluate(tok, &env)? {
                Cell::Number(v) if v.is_finite() => nums.push(v),
                _ => return Err(crate::errors::rc_err(198, format!("prtesti invalid numeric argument '{tok}'"))),
            }
        }
        let alpha = 1.0 - level / 100.0;
        let zcrit = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
        let lvl_txt = coef_table::fmt_level(level);
        if nums.len() == 3 {
            let (n, p_raw, p0) = (nums[0], nums[1], nums[2]);
            let p_hat = if count_mode { p_raw / n } else { p_raw };
            if n <= 0.0 || !(0.0..=1.0).contains(&p_hat) || !(0.0 < p0 && p0 < 1.0) {
                return Err(crate::errors::rc_err(198, "prtesti invalid proportion or sample size"));
            }
            let se0 = (p0 * (1.0 - p0) / n).sqrt();
            let se_ci = (p_hat * (1.0 - p_hat) / n).sqrt();
            let z = (p_hat - p0) / se0;
            let p_l = crate::regression::normal_cdf(z);
            let p_u = 1.0 - p_l;
            let p = 2.0 * p_l.min(p_u);
            let lb = p_hat - zcrit * se_ci;
            let ub = p_hat + zcrit * se_ci;
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("N_1".to_string(), Cell::Number(n));
            self.r_results.insert("P".to_string(), Cell::Number(p_hat));
            self.r_results.insert("P_1".to_string(), Cell::Number(p_hat));
            self.r_results.insert("se".to_string(), Cell::Number(se_ci));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            self.r_results.insert("z".to_string(), Cell::Number(z));
            self.r_results.insert("p".to_string(), Cell::Number(p));
            self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
            self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                let p0_txt = format!("{p0}");
                println!(
                    "One-sample test of proportion                  x: Number of obs = {:>7}",
                    n as usize
                );
                println!();
                println!("                  Mean   Std. err.                      [{lvl_txt}% conf. interval]");
                println!("-----------------------------------------------------------------------------");
                println!(
                    "{:>12}   {:>7}  {:>10}                      {:>10}  {:>10}",
                    "x",
                    coef_table::fmt_g(p_hat, 9),
                    coef_table::fmt_g(se_ci, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9),
                );
                println!("-----------------------------------------------------------------------------");
                println!("    p = proportion(x)                                            z = {z:>8.4}");
                println!("H0: p = {p0_txt}");
                println!();
                println!("    Ha: p < {p0_txt}               Ha: p != {p0_txt}               Ha: p > {p0_txt}");
                println!("Pr(Z < z) = {p_l:.4}         Pr(|Z| > |z|) = {p:.4}         Pr(Z > z) = {p_u:.4}");
            }
            Ok(())
        } else if nums.len() == 4 {
            let (n1, p1_raw, n2, p2_raw) = (nums[0], nums[1], nums[2], nums[3]);
            let p1 = if count_mode { p1_raw / n1 } else { p1_raw };
            let p2 = if count_mode { p2_raw / n2 } else { p2_raw };
            if n1 <= 0.0 || n2 <= 0.0 || !(0.0..=1.0).contains(&p1) || !(0.0..=1.0).contains(&p2) {
                return Err(crate::errors::rc_err(198, "prtesti invalid proportion or sample size"));
            }
            let diff = p1 - p2;
            let p_pool = (n1 * p1 + n2 * p2) / (n1 + n2);
            let se1 = (p1 * (1.0 - p1) / n1).sqrt();
            let se2 = (p2 * (1.0 - p2) / n2).sqrt();
            let se0 = (p_pool * (1.0 - p_pool) * (1.0 / n1 + 1.0 / n2)).sqrt();
            let se_ci = (se1 * se1 + se2 * se2).sqrt();
            let z = if se0 > 0.0 { diff / se0 } else { f64::NAN };
            let p_l = if z.is_finite() { crate::regression::normal_cdf(z) } else { f64::NAN };
            let p_u = if p_l.is_finite() { 1.0 - p_l } else { f64::NAN };
            let p = if p_l.is_finite() { 2.0 * p_l.min(p_u) } else { f64::NAN };
            let lb1 = p1 - zcrit * se1;
            let ub1 = p1 + zcrit * se1;
            let lb2 = p2 - zcrit * se2;
            let ub2 = p2 + zcrit * se2;
            let lb_diff = diff - zcrit * se_ci;
            let ub_diff = diff + zcrit * se_ci;
            self.r_results.clear();
            self.r_results.insert("N_1".to_string(), Cell::Number(n1));
            self.r_results.insert("N_2".to_string(), Cell::Number(n2));
            self.r_results.insert("P_1".to_string(), Cell::Number(p1));
            self.r_results.insert("P_2".to_string(), Cell::Number(p2));
            self.r_results.insert("P_diff".to_string(), Cell::Number(diff));
            self.r_results.insert("se1".to_string(), Cell::Number(se1));
            self.r_results.insert("se2".to_string(), Cell::Number(se2));
            self.r_results.insert("se_diff".to_string(), Cell::Number(se_ci));
            self.r_results.insert("se_diff0".to_string(), Cell::Number(se0));
            self.r_results.insert("lb1".to_string(), Cell::Number(lb1));
            self.r_results.insert("ub1".to_string(), Cell::Number(ub1));
            self.r_results.insert("lb2".to_string(), Cell::Number(lb2));
            self.r_results.insert("ub2".to_string(), Cell::Number(ub2));
            self.r_results.insert("lb_diff".to_string(), Cell::Number(lb_diff));
            self.r_results.insert("ub_diff".to_string(), Cell::Number(ub_diff));
            if z.is_finite() {
                self.r_results.insert("z".to_string(), Cell::Number(z));
                self.r_results.insert("p".to_string(), Cell::Number(p));
                self.r_results.insert("p_l".to_string(), Cell::Number(p_l));
                self.r_results.insert("p_u".to_string(), Cell::Number(p_u));
            }
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                println!(
                    "Two-sample test of proportions                  x: Number of obs = {:>7}",
                    n1 as usize
                );
                println!(
                    "                                                y: Number of obs = {:>7}",
                    n2 as usize
                );
                println!("------------------------------------------------------------------------------");
                println!("                  Mean   Std. err.      z    P>|z|     [{lvl_txt}% conf. interval]");
                println!("------------------------------------------------------------------------------");
                println!(
                    "{:>12}   {:>10}  {:>10}                      {:>10}  {:>10}",
                    "x",
                    coef_table::fmt_g(p1, 9),
                    coef_table::fmt_g(se1, 9),
                    coef_table::fmt_g(lb1, 9),
                    coef_table::fmt_g(ub1, 9),
                );
                println!(
                    "{:>12}   {:>10}  {:>10}                      {:>10}  {:>10}",
                    "y",
                    coef_table::fmt_g(p2, 9),
                    coef_table::fmt_g(se2, 9),
                    coef_table::fmt_g(lb2, 9),
                    coef_table::fmt_g(ub2, 9),
                );
                println!("------------------------------------------------------------------------------");
                println!(
                    "{:>12}   {:>10}  {:>10}                      {:>10}  {:>10}",
                    "diff",
                    coef_table::fmt_g(diff, 9),
                    coef_table::fmt_g(se_ci, 9),
                    coef_table::fmt_g(lb_diff, 9),
                    coef_table::fmt_g(ub_diff, 9),
                );
                println!(
                    "       under H0:          {:>10}   {z:>6.2}   {p:>6.3}",
                    coef_table::fmt_g(se0, 9),
                );
                println!("------------------------------------------------------------------------------");
                println!("        diff = prop(x) - prop(y)                                 z = {z:>8.4}");
                println!("  H0: diff = 0");
                println!();
                println!("    Ha: diff < 0                Ha: diff != 0                Ha: diff > 0");
                println!("  Pr(Z < z) = {p_l:.4}          Pr(|Z| > |z|) = {p:.4}          Pr(Z > z) = {p_u:.4}");
            }
            Ok(())
        } else {
            Err(crate::errors::rc_err(198, "prtesti requires 3 or 4 numeric arguments"))
        }
    }

    /// `[R] ci` immediate `cii` (proportions 2-arg exact Clopper-Pearson & means 3-arg t-CI).
    pub(super) fn exec_cii(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, options) = split_comma(rest);
        let mut level = self.default_level;
        let mut method = "exact".to_string();
        let mut is_poisson = false;
        let mut show_sd = false;
        let mut bonett = false;
        for opt in split_option_tokens(options) {
            let low = opt.to_ascii_lowercase();
            if let Some(inner) = parse_paren_option(&opt, &["level", "l"]) {
                let lv: f64 = inner
                    .trim()
                    .parse()
                    .map_err(|_| crate::errors::rc_err(198, format!("invalid level({inner})")))?;
                if !(10.0..=99.99).contains(&lv) {
                    return Err(crate::errors::rc_err(198, "level() must be between 10 and 99.99"));
                }
                level = lv;
            } else if matches!(low.as_str(), "exact" | "wald" | "wilson" | "agresti" | "jeffreys" | "binomial") {
                method = low;
            } else if matches!(low.as_str(), "poisson" | "poiss" | "pois") {
                is_poisson = true;
            } else if low == "sd" {
                show_sd = true;
            } else if low == "bonett" || low == "bonet" || low == "bon" {
                bonett = true;
            } else {
                return Err(crate::errors::rc_err(198, format!("cii option is not implemented: {opt}")));
            }
        }
        let tokens: Vec<&str> = main.split_whitespace().collect();
        let (sub, num_toks) = if let Some(first) = tokens.first() {
            let low = first.to_ascii_lowercase();
            if low.starts_with("prop") || low.starts_with("mean") || low.starts_with("var") {
                (Some(low), &tokens[1..])
            } else {
                (None, &tokens[..])
            }
        } else {
            return Err(crate::errors::rc_err(198, "cii requires numeric arguments"));
        };
        let env = self.scalar_env();
        let mut nums = Vec::with_capacity(num_toks.len());
        for tok in num_toks {
            match evaluate(tok, &env)? {
                Cell::Number(v) if v.is_finite() => nums.push(v),
                _ => return Err(crate::errors::rc_err(198, format!("cii invalid numeric argument '{tok}'"))),
            }
        }
        let alpha = 1.0 - level / 100.0;
        let inv_chi2 = |p: f64, df: f64| -> f64 {
            let target_sf = 1.0 - p;
            let mut lo = 0.0_f64;
            let mut hi = (df + 10.0 * df.sqrt()).max(20.0);
            while crate::regression::chi2_sf(hi, df) > target_sf && hi < 1e150 {
                hi *= 2.0;
            }
            for _ in 0..100 {
                let mid = 0.5 * (lo + hi);
                if crate::regression::chi2_sf(mid, df) > target_sf {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            0.5 * (lo + hi)
        };
        let is_var = sub.as_deref().is_some_and(|s| s.starts_with("var"));
        let is_prop = sub.as_deref().is_some_and(|s| s.starts_with("prop"))
            || (sub.is_none() && nums.len() == 2 && !is_poisson);
        if is_poisson && nums.len() == 2 {
            let (exposure, k) = (nums[0], nums[1]);
            let rate = k / exposure;
            let se = k.sqrt() / exposure;
            let lb = if k <= 0.0 { 0.0 } else { inv_chi2(alpha / 2.0, 2.0 * k) / (2.0 * exposure) };
            let ub = inv_chi2(1.0 - alpha / 2.0, 2.0 * (k + 1.0)) / (2.0 * exposure);
            if !quiet {
                println!("{:>12}   {:>9} {:>11} {:>11}    Poisson exact", "", "", "", "");
                println!(
                    "{:>12}   {:>9} {:>11} {:>11}   {:>10}  {:>10}",
                    "",
                    coef_table::fmt_g(exposure, 9),
                    coef_table::fmt_g(rate, 9),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9)
                );
            }
            self.r_results.clear();
            self.r_results.insert("mean".to_string(), Cell::Number(rate));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            Ok(())
        } else if is_var && (nums.len() == 2 || (bonett && nums.len() == 3)) {
            let n = nums[0];
            let est_in = nums[1];
            let var = if show_sd { est_in * est_in } else { est_in };
            let (est, lb, ub) = if bonett && nums.len() == 3 {
                let kurt = nums[2];
                let zq = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                let c_fac = n / (n - zq);
                let se_ln = c_fac * ((kurt - (n - 3.0) / n) / (n - 1.0)).max(0.0).sqrt();
                let center = (c_fac * var).ln();
                let lbv = (center - zq * se_ln).exp();
                let ubv = (center + zq * se_ln).exp();
                if show_sd { (est_in, lbv.sqrt(), ubv.sqrt()) } else { (var, lbv, ubv) }
            } else {
                let df = n - 1.0;
                let lbv = df * var / inv_chi2(1.0 - alpha / 2.0, df);
                let ubv = df * var / inv_chi2(alpha / 2.0, df);
                if show_sd { (est_in, lbv.sqrt(), ubv.sqrt()) } else { (var, lbv, ubv) }
            };
            if !quiet {
                if bonett {
                    println!("{:>12}   {:>9} {:>11} {:>11}    Bonett", "", "", "", "");
                }
                println!(
                    "{:>12}   {:>9.0} {:>11} {:>11}   {:>10}  {:>10}",
                    "",
                    n,
                    coef_table::fmt_g(est, 9),
                    "",
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9)
                );
            }
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("Var".to_string(), Cell::Number(var));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            Ok(())
        } else if is_prop && nums.len() == 2 {
            let n = nums[0];
            let k_raw = nums[1];
            if n <= 0.0 {
                return Err(crate::errors::rc_err(198, "cii requires positive N"));
            }
            let k = if k_raw > 0.0 && k_raw < 1.0 {
                (k_raw * n).round()
            } else {
                k_raw.round()
            };
            if k < 0.0 || k > n {
                return Err(crate::errors::rc_err(198, "cii count out of range"));
            }
            let p_hat = k / n;
            let se = (p_hat * (1.0 - p_hat) / n).sqrt();
            let (lb, ub) = if method == "wald" {
                let z = crate::regression::normal_inv_cdf(1.0 - alpha / 2.0);
                ((p_hat - z * se).max(0.0), (p_hat + z * se).min(1.0))
            } else {
                let inv_beta = |prob: f64, a: f64, b: f64| -> f64 {
                    let mut lo = 0.0_f64;
                    let mut hi = 1.0_f64;
                    for _ in 0..80 {
                        let mid = 0.5 * (lo + hi);
                        if crate::regression::reg_incomplete_beta(mid, a, b) < prob {
                            lo = mid;
                        } else {
                            hi = mid;
                        }
                    }
                    0.5 * (lo + hi)
                };
                let lb = if k <= 0.0 { 0.0 } else { inv_beta(alpha / 2.0, k, n - k + 1.0) };
                let ub = if k >= n { 1.0 } else { inv_beta(1.0 - alpha / 2.0, k + 1.0, n - k) };
                (lb, ub)
            };
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("proportion".to_string(), Cell::Number(p_hat));
            self.r_results.insert("mean".to_string(), Cell::Number(p_hat));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                println!(
                    "{:>12}   {:>9.0} {:>11} {:>11}   {:>10}  {:>10}",
                    "",
                    n,
                    coef_table::fmt_g(p_hat, 9),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9)
                );
            }
            Ok(())
        } else if nums.len() == 3 {
            let (n, mean, sd) = (nums[0], nums[1], nums[2]);
            if n <= 1.0 || sd < 0.0 {
                return Err(crate::errors::rc_err(198, "cii requires N > 1 and sd >= 0"));
            }
            let se = sd / n.sqrt();
            let tcrit = crate::regression::t_inv_two_sided(alpha, n - 1.0);
            let lb = mean - tcrit * se;
            let ub = mean + tcrit * se;
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n));
            self.r_results.insert("mean".to_string(), Cell::Number(mean));
            self.r_results.insert("se".to_string(), Cell::Number(se));
            self.r_results.insert("lb".to_string(), Cell::Number(lb));
            self.r_results.insert("ub".to_string(), Cell::Number(ub));
            self.r_results.insert("level".to_string(), Cell::Number(level));
            if !quiet {
                println!(
                    "{:>12}   {:>9.0} {:>11} {:>11}   {:>10}  {:>10}",
                    "",
                    n,
                    coef_table::fmt_g(mean, 9),
                    coef_table::fmt_g(se, 9),
                    coef_table::fmt_g(lb, 9),
                    coef_table::fmt_g(ub, 9)
                );
            }
            Ok(())
        } else {
            Err(crate::errors::rc_err(198, "cii requires 2 (proportions/poisson/variances) or 3 (means/bonett) numeric arguments"))
        }
    }

    pub(super) fn exec_inspect(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let (main, _options) = split_comma(rest);
        let (vars_raw, qualifiers) = split_qualifiers(main)?;
        let ds = self
            .dataset
            .as_ref()
            .ok_or_else(|| "no data in memory".to_string())?;
        let mask = self.selected_mask(ds, &qualifiers)?;
        let cols: Vec<usize> = if vars_raw.trim().is_empty() {
            (0..ds.variables.len()).collect()
        } else {
            expand_varlist_columns(ds, vars_raw.trim())?
        };
        let dash_or = |n: usize| -> String {
            if n == 0 {
                "-".to_string()
            } else {
                n.to_string()
            }
        };
        let mut last_r: Option<[usize; 8]> = None;
        for &c in &cols {
            let mut n_obs = 0usize;
            let mut n_neg = 0usize;
            let mut n_zero = 0usize;
            let mut n_pos = 0usize;
            let mut n_negint = 0usize;
            let mut n_posint = 0usize;
            let mut n_miss = 0usize;
            let mut min_v = f64::INFINITY;
            let mut max_v = f64::NEG_INFINITY;
            let mut uniq: std::collections::BTreeSet<u64> = std::collections::BTreeSet::new();
            let mut undoc_uniq: std::collections::BTreeSet<u64> = std::collections::BTreeSet::new();
            let vmeta = &ds.variables[c];
            let vl_opt = if !vmeta.value_label.is_empty() {
                ds.value_labels
                    .iter()
                    .find(|s| s.name() == vmeta.value_label)
            } else {
                None
            };
            for (r, row) in ds.rows.iter().enumerate() {
                if !mask[r] {
                    continue;
                }
                match &row[c] {
                    Cell::Number(v) => {
                        n_obs += 1;
                        if *v < min_v {
                            min_v = *v;
                        }
                        if *v > max_v {
                            max_v = *v;
                        }
                        let key = if *v == 0.0 {
                            0.0_f64.to_bits()
                        } else {
                            v.to_bits()
                        };
                        uniq.insert(key);
                        if let Some(vl) = vl_opt {
                            let documented = v.fract() == 0.0
                                && vl.entries().iter().any(|e| e.value() == *v as i32);
                            if !documented {
                                undoc_uniq.insert(key);
                            }
                        }
                        if *v < 0.0 {
                            n_neg += 1;
                            if v.fract() == 0.0 {
                                n_negint += 1;
                            }
                        } else if *v > 0.0 {
                            n_pos += 1;
                            if v.fract() == 0.0 {
                                n_posint += 1;
                            }
                        } else {
                            n_zero += 1;
                        }
                    }
                    Cell::Missing | Cell::ExtendedMissing(_) => {
                        n_miss += 1;
                    }
                    Cell::String(_) => {
                        n_obs += 1;
                    }
                }
            }
            let n_int = n_negint + n_zero + n_posint;
            let n_nonint = n_obs.saturating_sub(n_int);
            let n_pos_nonint = n_pos.saturating_sub(n_posint);
            let n_neg_nonint = n_neg.saturating_sub(n_negint);
            let n_total = n_obs + n_miss;
            let n_undoc = undoc_uniq.len();
            if !quiet {
                println!(
                    "{}:  {:<32}  Number of observations",
                    vmeta.name, vmeta.label
                );
                println!("                                          -------------------------------------");
                println!("                                          Total      Integers   Nonintegers");
                if n_neg > 0 {
                    println!(
                        "  Negative                                {:>5}       {:>5}         {:>5}",
                        dash_or(n_neg),
                        dash_or(n_negint),
                        dash_or(n_neg_nonint)
                    );
                }
                if n_zero > 0 {
                    println!(
                        "  Zero                                    {:>5}       {:>5}             -",
                        dash_or(n_zero),
                        dash_or(n_zero)
                    );
                }
                println!(
                    "  Positive                                {:>5}       {:>5}         {:>5}",
                    dash_or(n_pos),
                    dash_or(n_posint),
                    dash_or(n_pos_nonint)
                );
                println!("                                          -----       -----         -----");
                println!(
                    "  Total                                   {:>5}       {:>5}         {:>5}",
                    dash_or(n_obs),
                    dash_or(n_int),
                    dash_or(n_nonint)
                );
                println!(
                    "  Missing                                 {:>5}",
                    dash_or(n_miss)
                );
                println!("                                          -----");
                if n_obs > 0 {
                    println!(
                        "  {}         {}        {}",
                        coef_table::fmt_g(min_v, 7),
                        coef_table::fmt_g(max_v, 7),
                        n_total
                    );
                } else {
                    println!("  {:>5}", n_total);
                }
                if uniq.len() <= 99 {
                    println!("  ({} unique values)", uniq.len());
                } else {
                    println!("  (More than 99 unique values)");
                }
                if vl_opt.is_some() {
                    if n_undoc == 0 {
                        println!(
                            "  {} is labeled and all values are documented in the label.",
                            vmeta.name
                        );
                    } else if n_undoc == 1 {
                        println!(
                            "  {} is labeled but 1 value is NOT documented in the label.",
                            vmeta.name
                        );
                    } else {
                        println!(
                            "  {} is labeled but {} values are NOT documented in the label.",
                            vmeta.name, n_undoc
                        );
                    }
                }
            }
            last_r = Some([n_obs, n_neg, n_zero, n_pos, n_negint, n_posint, uniq.len(), n_undoc]);
        }
        if let Some([n_obs, n_neg, n_zero, n_pos, n_negint, n_posint, n_uniq, n_undoc]) = last_r {
            self.r_results.clear();
            self.r_results.insert("N".to_string(), Cell::Number(n_obs as f64));
            self.r_results.insert("N_neg".to_string(), Cell::Number(n_neg as f64));
            self.r_results.insert("N_0".to_string(), Cell::Number(n_zero as f64));
            self.r_results.insert("N_pos".to_string(), Cell::Number(n_pos as f64));
            self.r_results.insert("N_negint".to_string(), Cell::Number(n_negint as f64));
            self.r_results.insert("N_posint".to_string(), Cell::Number(n_posint as f64));
            self.r_results.insert("N_unique".to_string(), Cell::Number(n_uniq as f64));
            self.r_results.insert("N_undoc".to_string(), Cell::Number(n_undoc as f64));
        }
        Ok(())
    }
}
