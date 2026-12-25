use super::*;


pub(super) fn expand_wildcard_tokens(dataset: &Dataset, tokens: &[String]) -> Result<Vec<String>, String> {
    let mut out = Vec::new();
    for tok in tokens {
        if tok.contains('*') && !tok.contains('#') && !tok.contains('.') {
            let prefix = tok.trim_end_matches('*');
            for v in &dataset.variables {
                if v.name.starts_with(prefix) {
                    out.push(v.name.clone());
                }
            }
        } else {
            out.push(tok.clone());
        }
    }
    Ok(out)
}

pub(super) fn collect_referenced_columns(
    dataset: &Dataset,
    rhs_tokens: &[String],
) -> Result<Vec<usize>, String> {
    let expanded = expand_wildcard_tokens(dataset, rhs_tokens)?;
    let mut cols = Vec::new();
    for token in &expanded {
        for part in token.split('#').filter(|s| !s.is_empty()) {
            let var_name = strip_factor_prefix(part).2;
            let idx = dataset.column_index(var_name)?;
            if !cols.contains(&idx) {
                cols.push(idx);
            }
        }
    }
    Ok(cols)
}

pub(super) fn strip_factor_prefix(part: &str) -> (bool, Option<f64>, &str) {
    if let Some(rest) = part.strip_prefix("i.").or_else(|| part.strip_prefix("I.")) {
        (true, None, rest)
    } else if let Some(rest) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
        (false, None, rest)
    } else if let Some(rest) = part
        .strip_prefix("ib")
        .or_else(|| part.strip_prefix("IB"))
        .or_else(|| part.strip_prefix("iB"))
        .or_else(|| part.strip_prefix("Ib"))
    {
        if let Some(dot) = rest.find('.') {
            let base = rest[..dot].parse::<f64>().ok();
            return (true, base, &rest[dot + 1..]);
        }
        (false, None, part)
    } else if let Some((prefix, rest)) = part.split_once('.') {
        if !prefix.is_empty() && !rest.is_empty() && !rest.contains('.') {
            let pl = prefix.to_ascii_lowercase();
            let stripped = pl
                .trim_end_matches("bn")
                .trim_end_matches('b')
                .trim_end_matches('o');
            if pl == "o" || stripped.parse::<f64>().is_ok() {
                return (true, None, rest);
            }
        }
        (false, None, part)
    } else {
        (false, None, part)
    }
}

pub(super) fn expand_single_factor(
    dataset: &Dataset,
    part: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    // Support explicit single-level factor syntax: `2.race`, `0b.foreign`, `1bn.urban`, `o.x`
    if let Some((lvl_str, var_str)) = part.split_once('.') {
        if !lvl_str.is_empty() && !var_str.is_empty() && !var_str.contains('.') {
            let ll = lvl_str.to_ascii_lowercase();
            if ll == "o" || ll.ends_with('o') || (ll.ends_with('b') && !ll.ends_with("bn")) {
                // Omitted or base level indicator (`0b.x`, `o.x`): omit from design matrix
                let _ = dataset.column_index(var_str)?;
                return Ok(Vec::new());
            }
            let num_part = ll.strip_suffix("bn").unwrap_or(ll.as_str());
            if let Ok(level) = num_part.parse::<f64>() {
                let col = dataset.column_index(var_str)?;
                let canon = dataset.variables[col].name.clone();
                let label = if level.fract() == 0.0 {
                    format!("{level:.0}.{canon}")
                } else {
                    format!("{level}.{canon}")
                };
                return Ok(vec![(label, DesignTerm::Indicator { col, level })]);
            }
        }
    }
    let (is_factor, base_opt, var_name) = strip_factor_prefix(part);
    let col = dataset.column_index(var_name)?;
    let canon = dataset.variables[col].name.clone();
    if !is_factor {
        return Ok(vec![(canon, DesignTerm::Continuous(col))]);
    }
    let mut level_bits: BTreeSet<u64> = BTreeSet::new();
    let mut levels: Vec<f64> = Vec::new();
    for &row_idx in est_rows {
        if let Some(val) = dataset.rows[row_idx][col].as_number() {
            let norm = if val == 0.0 { 0.0 } else { val };
            if level_bits.insert(norm.to_bits()) {
                levels.push(norm);
            }
        }
    }
    levels.sort_by(|a, b| a.total_cmp(b));
    let omit_level = base_opt.or_else(|| levels.first().copied());
    let mut out = Vec::new();
    for level in levels {
        if omit_level.is_some_and(|b| (level - b).abs() == 0.0) {
            continue;
        }
        let label = if level.fract() == 0.0 {
            format!("{level:.0}.{canon}")
        } else {
            format!("{level}.{canon}")
        };
        out.push((label, DesignTerm::Indicator { col, level }));
    }
    Ok(out)
}

pub(super) fn expand_rhs_token(
    dataset: &Dataset,
    token: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    if token.contains('*') && !token.contains('#') && !token.contains('.') {
        let mut out = Vec::new();
        for name in expand_wildcard_tokens(dataset, &[token.to_string()])? {
            out.extend(expand_single_factor(dataset, &name, est_rows)?);
        }
        return Ok(out);
    }
    // In Stata [U] 11.4.3, unprefixed variables in # / ## interactions default to i. (factor).
    let as_interaction_part = |part: &str| -> String {
        if part.contains('.') {
            part.to_string()
        } else {
            format!("i.{part}")
        }
    };
    if token.contains("##") {
        let parts: Vec<&str> = token.split("##").collect();
        if parts.len() != 2 {
            return Err(format!("only two-way ## interactions are supported: {token}"));
        }
        let left = expand_single_factor(dataset, &as_interaction_part(parts[0]), est_rows)?;
        let right = expand_single_factor(dataset, &as_interaction_part(parts[1]), est_rows)?;
        let mut out = Vec::new();
        out.extend(left.clone());
        out.extend(right.clone());
        for (ln, lt) in &left {
            for (rn, rt) in &right {
                out.push((
                    format_interaction_name(&[(ln.as_str(), lt), (rn.as_str(), rt)]),
                    DesignTerm::Product(vec![lt.clone(), rt.clone()]),
                ));
            }
        }
        return Ok(out);
    }
    if token.contains('#') {
        let parts: Vec<&str> = token.split('#').collect();
        let mut acc: Vec<Vec<(String, DesignTerm)>> = vec![Vec::new()];
        for part in parts {
            let expanded = expand_single_factor(dataset, &as_interaction_part(part), est_rows)?;
            let mut next = Vec::new();
            for acc_pairs in &acc {
                for (en, et) in &expanded {
                    let mut combined = acc_pairs.clone();
                    combined.push((en.clone(), et.clone()));
                    next.push(combined);
                }
            }
            acc = next;
        }
        return Ok(acc
            .into_iter()
            .map(|pairs| {
                let refs: Vec<(&str, &DesignTerm)> =
                    pairs.iter().map(|(n, t)| (n.as_str(), t)).collect();
                let name = format_interaction_name(&refs);
                let terms: Vec<DesignTerm> = pairs.into_iter().map(|(_, t)| t).collect();
                (name, DesignTerm::Product(terms))
            })
            .collect());
    }
    expand_single_factor(dataset, token, est_rows)
}

pub(super) fn format_interaction_name(parts: &[(&str, &DesignTerm)]) -> String {
    // Stata canonical interaction stripe order: factor indicators before continuous terms,
    // with `c.` prefix on continuous terms inside interactions (e.g. `1.cpoor#c.schooling`, `c.age#c.age`).
    let mut factors = Vec::new();
    let mut continuous = Vec::new();
    for (name, term) in parts {
        match term {
            DesignTerm::Continuous(_) => {
                if name.starts_with("c.") || name.starts_with("C.") {
                    continuous.push((*name).to_string());
                } else {
                    continuous.push(format!("c.{name}"));
                }
            }
            _ => factors.push((*name).to_string()),
        }
    }
    factors.extend(continuous);
    factors.join("#")
}

pub fn expand_rhs_design(
    dataset: &Dataset,
    rhs_tokens: &[String],
    est_rows: &[usize],
) -> Result<(Vec<String>, Vec<DesignTerm>), String> {
    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = expand_rhs_token(dataset, token, est_rows)?;
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    Ok((term_names, terms))
}
