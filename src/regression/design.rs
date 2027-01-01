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
        } else if let Some((a, b)) = tok.split_once('-') {
            if !a.is_empty()
                && !b.is_empty()
                && !tok.contains('#')
                && !tok.contains('.')
                && dataset.variable_index(a).is_some()
                && dataset.variable_index(b).is_some()
            {
                let i1 = dataset.variable_index(a).unwrap();
                let i2 = dataset.variable_index(b).unwrap();
                let (lo, hi) = if i1 <= i2 { (i1, i2) } else { (i2, i1) };
                for v in &dataset.variables[lo..=hi] {
                    out.push(v.name.clone());
                }
                continue;
            }
            out.push(tok.clone());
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

#[derive(Debug, Clone, Copy, PartialEq)]
pub(super) enum FactorBase {
    DefaultFirst,
    None,
    Last,
    Freq,
    Specific(f64),
}

pub(super) fn strip_factor_prefix(part: &str) -> (bool, FactorBase, &str) {
    if let Some(rest) = part.strip_prefix("i.").or_else(|| part.strip_prefix("I.")) {
        (true, FactorBase::DefaultFirst, rest)
    } else if let Some(rest) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
        (false, FactorBase::DefaultFirst, rest)
    } else if let Some(rest) = part
        .strip_prefix("bn.")
        .or_else(|| part.strip_prefix("BN."))
        .or_else(|| part.strip_prefix("Bn."))
        .or_else(|| part.strip_prefix("bN."))
    {
        (true, FactorBase::None, rest)
    } else if let Some(rest) = part
        .strip_prefix("ib")
        .or_else(|| part.strip_prefix("IB"))
        .or_else(|| part.strip_prefix("iB"))
        .or_else(|| part.strip_prefix("Ib"))
    {
        if let Some(dot) = rest.find('.') {
            let spec = rest[..dot].trim();
            let spec_unwrapped = spec
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .unwrap_or(spec)
                .trim()
                .to_ascii_lowercase();
            let base = match spec_unwrapped.as_str() {
                "n" | "none" => FactorBase::None,
                "first" | "" => FactorBase::DefaultFirst,
                "last" => FactorBase::Last,
                "freq" => FactorBase::Freq,
                other => match other.parse::<f64>() {
                    Ok(v) => FactorBase::Specific(v),
                    Err(_) => FactorBase::DefaultFirst,
                },
            };
            return (true, base, &rest[dot + 1..]);
        }
        (false, FactorBase::DefaultFirst, part)
    } else if let Some(rest) = part
        .strip_prefix('b')
        .or_else(|| part.strip_prefix('B'))
    {
        if let Some(dot) = rest.find('.') {
            let spec = rest[..dot].trim();
            let spec_unwrapped = spec
                .strip_prefix('(')
                .and_then(|s| s.strip_suffix(')'))
                .unwrap_or(spec)
                .trim()
                .to_ascii_lowercase();
            let base = match spec_unwrapped.as_str() {
                "n" | "none" => Some(FactorBase::None),
                "first" => Some(FactorBase::DefaultFirst),
                "last" => Some(FactorBase::Last),
                "freq" => Some(FactorBase::Freq),
                other => other.parse::<f64>().ok().map(FactorBase::Specific),
            };
            if let Some(base) = base {
                return (true, base, &rest[dot + 1..]);
            }
        }
        (false, FactorBase::DefaultFirst, part)
    } else if let Some((prefix, rest)) = part.split_once('.') {
        if !prefix.is_empty() && !rest.is_empty() && !rest.contains('.') {
            let pl = prefix.to_ascii_lowercase();
            let stripped = pl
                .trim_end_matches("bn")
                .trim_end_matches('b')
                .trim_end_matches('o');
            if pl == "o" || stripped.parse::<f64>().is_ok() {
                return (true, FactorBase::DefaultFirst, rest);
            }
        }
        (false, FactorBase::DefaultFirst, part)
    } else {
        (false, FactorBase::DefaultFirst, part)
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
            // Support level-list syntax: `i(2,3).rep78`, `i(2 3)bn.rep78`, `i(1/3).x`
            if let Some(after_i) = ll.strip_prefix("i(").or_else(|| ll.strip_prefix("ibn(")) {
                if let Some(close) = after_i.find(')') {
                    let list_str = after_i[..close].replace(',', " ");
                    let col = dataset.column_index(var_str)?;
                    let canon = dataset.variables[col].name.clone();
                    let mut out = Vec::new();
                    for tok in list_str.split_whitespace() {
                        if let Some((a, b)) = tok.split_once('/') {
                            if let (Ok(lo), Ok(hi)) = (a.parse::<i64>(), b.parse::<i64>()) {
                                for v in lo..=hi {
                                    out.push((
                                        format!("{v}.{canon}"),
                                        DesignTerm::Indicator { col, level: v as f64 },
                                    ));
                                }
                            }
                        } else if let Ok(v) = tok.parse::<f64>() {
                            let label = if v.fract() == 0.0 {
                                format!("{v:.0}.{canon}")
                            } else {
                                format!("{v}.{canon}")
                            };
                            out.push((label, DesignTerm::Indicator { col, level: v }));
                        }
                    }
                    return Ok(out);
                }
            }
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
    let (is_factor, raw_base_spec, var_name) = strip_factor_prefix(part);
    let col = dataset.column_index(var_name)?;
    let canon = dataset.variables[col].name.clone();
    if !is_factor {
        return Ok(vec![(canon, DesignTerm::Continuous(col))]);
    }
    let base_spec = if raw_base_spec == FactorBase::DefaultFirst {
        lookup_fvset_base(dataset, &canon).unwrap_or(FactorBase::DefaultFirst)
    } else {
        raw_base_spec
    };
    let mut level_counts: BTreeMap<u64, (f64, usize)> = BTreeMap::new();
    for &row_idx in est_rows {
        if let Some(val) = dataset.rows[row_idx][col].as_number() {
            let norm = if val == 0.0 { 0.0 } else { val };
            level_counts
                .entry(norm.to_bits())
                .and_modify(|e| e.1 += 1)
                .or_insert((norm, 1));
        }
    }
    let mut levels: Vec<f64> = level_counts.values().map(|(v, _)| *v).collect();
    levels.sort_by(|a, b| a.total_cmp(b));
    let omit_level = match base_spec {
        FactorBase::None => None,
        FactorBase::DefaultFirst => levels.first().copied(),
        FactorBase::Last => levels.last().copied(),
        FactorBase::Specific(v) => Some(v),
        FactorBase::Freq => levels
            .iter()
            .copied()
            .max_by(|a, b| {
                let ca = level_counts.get(&a.to_bits()).map_or(0, |e| e.1);
                let cb = level_counts.get(&b.to_bits()).map_or(0, |e| e.1);
                ca.cmp(&cb).then_with(|| b.total_cmp(a))
            }),
    };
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

pub(super) fn lookup_fvset_base(dataset: &Dataset, var_name: &str) -> Option<FactorBase> {
    use dta::stata::dta::characteristic::CharacteristicTarget;
    for ch in &dataset.characteristics {
        if let CharacteristicTarget::Variable(v) = ch.target() {
            if v == var_name && ch.name() == "fvset_base" {
                let s = ch.value().trim().to_ascii_lowercase();
                return match s.as_str() {
                    "default" | "first" | "" => Some(FactorBase::DefaultFirst),
                    "last" => Some(FactorBase::Last),
                    "frequent" | "freq" => Some(FactorBase::Freq),
                    "none" => Some(FactorBase::None),
                    other => other.parse::<f64>().ok().map(FactorBase::Specific),
                };
            }
        }
    }
    None
}

pub(super) fn expand_rhs_token(
    dataset: &Dataset,
    token: &str,
    est_rows: &[usize],
) -> Result<Vec<(String, DesignTerm)>, String> {
    // Expand Stata factor-variable parenthesized lists, e.g. `male#c.(yedu yexp yexp2)`
    // -> `male#c.yedu`, `male#c.yexp`, `male#c.yexp2`.
    if let Some(dot_lp) = token.find(".(") {
        if let Some(rp_rel) = token[dot_lp + 2..].find(')') {
            let rp = dot_lp + 2 + rp_rel;
            let op_start = token[..dot_lp]
                .rfind('#')
                .map(|i| i + 1)
                .unwrap_or(0);
            let prefix = &token[..op_start];
            let op = &token[op_start..dot_lp + 1]; // includes trailing '.'
            let inner = &token[dot_lp + 2..rp];
            let suffix = &token[rp + 1..];
            let raw_items: Vec<String> = inner
                .split_whitespace()
                .filter(|s| !s.is_empty())
                .map(str::to_string)
                .collect();
            let expanded_items = expand_wildcard_tokens(dataset, &raw_items)?;
            let mut out = Vec::new();
            for item in expanded_items {
                let sub_tok = format!("{prefix}{op}{item}{suffix}");
                out.extend(expand_rhs_token(dataset, &sub_tok, est_rows)?);
            }
            return Ok(out);
        }
    }
    if (token.contains('*') || token.contains('-')) && !token.contains('#') && !token.contains('.') {
        let expanded = expand_wildcard_tokens(dataset, &[token.to_string()])?;
        if expanded.len() > 1 || (expanded.len() == 1 && expanded[0] != token) {
            let mut out = Vec::new();
            for name in expanded {
                out.extend(expand_single_factor(dataset, &name, est_rows)?);
            }
            return Ok(out);
        }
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
        let parts: Vec<&str> = token.split("##").map(str::trim).collect();
        if parts.len() < 2 || parts.iter().any(|p| p.is_empty()) {
            return Err(format!("invalid ## interaction specification: {token}"));
        }
        let mut expanded_parts: Vec<Vec<(String, DesignTerm)>> = Vec::with_capacity(parts.len());
        for part in &parts {
            let expanded = if part.contains('#') {
                let subparts: Vec<&str> = part.split('#').map(str::trim).collect();
                expand_hash_token(dataset, &subparts, est_rows, false)?
            } else {
                expand_single_factor(dataset, &as_interaction_part(part), est_rows)?
            };
            expanded_parts.push(expanded);
        }
        fn subsets_of_size(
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
                subsets_of_size(n, k, i + 1, cur, out);
                cur.pop();
            }
        }
        let k = expanded_parts.len();
        let mut out: Vec<(String, DesignTerm)> = Vec::new();
        let mut seen: Vec<String> = Vec::new();
        for deg in 1..=k {
            let mut cur = Vec::with_capacity(deg);
            let mut subsets = Vec::new();
            subsets_of_size(k, deg, 0, &mut cur, &mut subsets);
            for sub in subsets {
                if deg == 1 {
                    for (en, et) in &expanded_parts[sub[0]] {
                        if !seen.contains(en) {
                            seen.push(en.clone());
                            out.push((en.clone(), et.clone()));
                        }
                    }
                } else {
                    let mut acc: Vec<Vec<(String, DesignTerm)>> = vec![Vec::new()];
                    for &idx in &sub {
                        let mut next = Vec::new();
                        for acc_pairs in &acc {
                            for (en, et) in &expanded_parts[idx] {
                                let mut combined = acc_pairs.clone();
                                combined.push((en.clone(), et.clone()));
                                next.push(combined);
                            }
                        }
                        acc = next;
                    }
                    for pairs in acc {
                        let refs: Vec<(&str, &DesignTerm)> =
                            pairs.iter().map(|(n, t)| (n.as_str(), t)).collect();
                        let name = format_interaction_name(&refs);
                        if !seen.contains(&name) {
                            let mut flat_terms: Vec<DesignTerm> = Vec::new();
                            for (_, t) in pairs {
                                match t {
                                    DesignTerm::Product(inner) => flat_terms.extend(inner),
                                    other => flat_terms.push(other),
                                }
                            }
                            seen.push(name.clone());
                            out.push((name, DesignTerm::Product(flat_terms)));
                        }
                    }
                }
            }
        }
        return Ok(out);
    }
    if token.contains('#') {
        let parts: Vec<&str> = token.split('#').collect();
        let expand_all = false;
        return expand_hash_token(dataset, &parts, est_rows, expand_all);
    }
    expand_single_factor(dataset, token, est_rows)
}

fn resolve_factor_base_level(
    dataset: &Dataset,
    var_name: &str,
    raw_base_spec: FactorBase,
    est_rows: &[usize],
) -> Result<Option<f64>, String> {
    let col = dataset.column_index(var_name)?;
    let canon = &dataset.variables[col].name;
    let base_spec = if raw_base_spec == FactorBase::DefaultFirst {
        lookup_fvset_base(dataset, canon).unwrap_or(FactorBase::DefaultFirst)
    } else {
        raw_base_spec
    };
    let mut level_counts: BTreeMap<u64, (f64, usize)> = BTreeMap::new();
    for &row_idx in est_rows {
        if let Some(val) = dataset.rows[row_idx][col].as_number() {
            let norm = if val == 0.0 { 0.0 } else { val };
            level_counts
                .entry(norm.to_bits())
                .and_modify(|e| e.1 += 1)
                .or_insert((norm, 1));
        }
    }
    let mut levels: Vec<f64> = level_counts.values().map(|(v, _)| *v).collect();
    levels.sort_by(|a, b| a.total_cmp(b));
    let omit_level = match base_spec {
        FactorBase::None => None,
        FactorBase::DefaultFirst => levels.first().copied(),
        FactorBase::Last => levels.last().copied(),
        FactorBase::Specific(v) => Some(v),
        FactorBase::Freq => levels
            .iter()
            .copied()
            .max_by(|a, b| {
                let ca = level_counts.get(&a.to_bits()).map_or(0, |e| e.1);
                let cb = level_counts.get(&b.to_bits()).map_or(0, |e| e.1);
                ca.cmp(&cb).then_with(|| b.total_cmp(a))
            }),
    };
    Ok(omit_level)
}

fn format_factor_level_label(level: f64, canon: &str) -> String {
    if level.fract() == 0.0 {
        format!("{level:.0}.{canon}")
    } else {
        format!("{level}.{canon}")
    }
}

fn expand_hash_token(
    dataset: &Dataset,
    parts: &[&str],
    est_rows: &[usize],
    all_factor_levels: bool,
) -> Result<Vec<(String, DesignTerm)>, String> {
    let as_interaction_part = |part: &str| -> String {
        if !all_factor_levels {
            return if part.contains('.') {
                part.to_string()
            } else {
                format!("i.{part}")
            };
        }
        let low = part.to_ascii_lowercase();
        if low.starts_with("c.") || low.starts_with("i(") || low.starts_with("ibn(") {
            return part.to_string();
        }
        // Keep explicit single-level indicators (`2.x`, `0b.x`, `1bn.x`, `o.x`) intact.
        if let Some((prefix, _)) = part.split_once('.') {
            let pl = prefix.to_ascii_lowercase();
            let stripped = pl
                .trim_end_matches("bn")
                .trim_end_matches('b')
                .trim_end_matches('o');
            if pl == "o" || stripped.parse::<f64>().is_ok() {
                return part.to_string();
            }
        }
        let (is_fac, _, var_name) = strip_factor_prefix(part);
        if is_fac || !part.contains('.') {
            format!("ibn.{var_name}")
        } else {
            part.to_string()
        }
    };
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
    Ok(acc
        .into_iter()
        .map(|pairs| {
            let refs: Vec<(&str, &DesignTerm)> =
                pairs.iter().map(|(n, t)| (n.as_str(), t)).collect();
            let name = format_interaction_name(&refs);
            let terms: Vec<DesignTerm> = pairs.into_iter().map(|(_, t)| t).collect();
            (name, DesignTerm::Product(terms))
        })
        .collect())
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
    expand_rhs_design_with_cons(dataset, rhs_tokens, est_rows, true)
}

pub fn expand_rhs_design_with_cons(
    dataset: &Dataset,
    rhs_tokens: &[String],
    est_rows: &[usize],
    has_constant: bool,
) -> Result<(Vec<String>, Vec<DesignTerm>), String> {
    // Collect continuous and factor variables that appear as main effects (standalone or via `##`).
    let mut main_cont_vars: Vec<String> = Vec::new();
    let mut main_factor_vars: Vec<String> = Vec::new();
    for tok in rhs_tokens {
        if tok.contains("##") {
            for part in tok.split("##") {
                if let Some(rest) = part.strip_prefix("c.").or_else(|| part.strip_prefix("C.")) {
                    main_cont_vars.push(rest.to_ascii_lowercase());
                } else {
                    let (_, _, base) = strip_factor_prefix(part);
                    main_factor_vars.push(base.to_ascii_lowercase());
                }
            }
        } else if !tok.contains('#') {
            if let Some(rest) = tok.strip_prefix("c.").or_else(|| tok.strip_prefix("C.")) {
                main_cont_vars.push(rest.to_ascii_lowercase());
            } else {
                let (is_fac, _, base) = strip_factor_prefix(tok);
                if is_fac {
                    main_factor_vars.push(base.to_ascii_lowercase());
                } else if !tok.contains('.') {
                    main_cont_vars.push(tok.to_ascii_lowercase());
                }
            }
        }
    }

    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut term_names: Vec<String> = Vec::new();
    for token in rhs_tokens {
        let expanded = if token.contains('#') && !token.contains("##") {
            let parts: Vec<&str> = token.split('#').collect();
            let cont_parts: Vec<String> = parts
                .iter()
                .filter_map(|p| {
                    p.strip_prefix("c.")
                        .or_else(|| p.strip_prefix("C."))
                        .map(|r| r.to_ascii_lowercase())
                })
                .collect();
            let all_levels = if !cont_parts.is_empty() {
                cont_parts.iter().any(|cv| !main_cont_vars.contains(cv))
            } else {
                // Pure-factor `#` interaction (e.g. `rep78#foreign`): Stata keeps all cells
                // (using `ibn.` on each factor) when main effects aren't separately included.
                parts.iter().all(|p| {
                    let (_, _, base) = strip_factor_prefix(p);
                    let bl = base.to_ascii_lowercase();
                    !main_cont_vars.contains(&bl) && !main_factor_vars.contains(&bl)
                })
            };
            let mut expanded = expand_hash_token(dataset, &parts, est_rows, all_levels)?;
            if has_constant
                && cont_parts.is_empty()
                && all_levels
                && expanded.len() > 1
            {
                let has_explicit_none = parts.iter().any(|p| {
                    let (_, base, _) = strip_factor_prefix(p);
                    base == FactorBase::None
                });
                if !has_explicit_none {
                    let mut base_parts: Vec<String> = Vec::with_capacity(parts.len());
                    let mut all_resolved = true;
                    for p in &parts {
                        let (_, raw_base, var_name) = strip_factor_prefix(p);
                        if let Ok(col) = dataset.column_index(var_name) {
                            let canon = dataset.variables[col].name.clone();
                            if let Ok(Some(lvl)) =
                                resolve_factor_base_level(dataset, &canon, raw_base, est_rows)
                            {
                                base_parts.push(format_factor_level_label(lvl, &canon));
                                continue;
                            }
                        }
                        all_resolved = false;
                        break;
                    }
                    let requested_pos = if all_resolved && base_parts.len() == parts.len() {
                        let target_name = base_parts.join("#");
                        expanded.iter().position(|(name, term)| {
                            name == &target_name
                                && est_rows
                                    .iter()
                                    .any(|&r| term.eval(&dataset.rows[r]).unwrap_or(0.0) != 0.0)
                        })
                    } else {
                        None
                    };
                    let drop_pos = requested_pos.or_else(|| {
                        expanded.iter().position(|(_, term)| {
                            est_rows
                                .iter()
                                .any(|&r| term.eval(&dataset.rows[r]).unwrap_or(0.0) != 0.0)
                        })
                    });
                    if let Some(pos) = drop_pos {
                        expanded.remove(pos);
                    }
                }
            }
            expanded
        } else {
            expand_rhs_token(dataset, token, est_rows)?
        };
        for (name, term) in expanded {
            if !term_names.contains(&name) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    Ok((term_names, terms))
}

/// Expand RHS design tokens keeping ALL factor levels (ignoring base levels),
/// as required by Stata `[LASSO] Collinear covariates` for `othervars`, `controls()`,
/// and high-dimensional instruments. Also expands parenthesized lists/ranges such as
/// `i.(f1-f30)` and deduplicates symmetric interactions (`c.a#c.b` vs `c.b#c.a`).
pub fn expand_rhs_design_all_levels(
    dataset: &Dataset,
    rhs_tokens: &[String],
    est_rows: &[usize],
) -> Result<(Vec<String>, Vec<DesignTerm>), String> {
    fn force_all_levels_part(part: &str) -> String {
        let low = part.to_ascii_lowercase();
        if low.starts_with("c.") || low.starts_with("i(") || low.starts_with("ibn(") {
            return part.to_string();
        }
        if let Some((prefix, _)) = part.split_once('.') {
            let pl = prefix.to_ascii_lowercase();
            let stripped = pl
                .trim_end_matches("bn")
                .trim_end_matches('b')
                .trim_end_matches('o');
            if pl == "o" || stripped.parse::<f64>().is_ok() {
                return part.to_string();
            }
        }
        let (is_fac, _, var_name) = strip_factor_prefix(part);
        if is_fac {
            format!("ibn.{var_name}")
        } else {
            part.to_string()
        }
    }

    fn expand_all_tokens(dataset: &Dataset, raw: &[String]) -> Result<Vec<String>, String> {
        let mut out = Vec::new();
        for tok in raw {
            if let Some(dot_lp) = tok.find(".(") {
                if let Some(rp_rel) = tok[dot_lp + 2..].find(')') {
                    let rp = dot_lp + 2 + rp_rel;
                    let op_start = tok[..dot_lp].rfind('#').map(|i| i + 1).unwrap_or(0);
                    let prefix = &tok[..op_start];
                    let op = &tok[op_start..dot_lp + 1];
                    let inner = &tok[dot_lp + 2..rp];
                    let suffix = &tok[rp + 1..];
                    let raw_items: Vec<String> = inner
                        .split_whitespace()
                        .filter(|s| !s.is_empty())
                        .map(str::to_string)
                        .collect();
                    let expanded = expand_wildcard_tokens(dataset, &raw_items)?;
                    for item in expanded {
                        let sub = format!("{prefix}{op}{item}{suffix}");
                        out.extend(expand_all_tokens(dataset, &[sub])?);
                    }
                    continue;
                }
            }
            if (tok.contains('*') || tok.contains('-')) && !tok.contains('#') && !tok.contains('.') {
                out.extend(expand_wildcard_tokens(dataset, std::slice::from_ref(tok))?);
                continue;
            }
            if tok.contains("##") {
                let parts: Vec<String> = tok
                    .split("##")
                    .map(|p| {
                        let p = p.trim();
                        if p.contains('#') {
                            p.split('#')
                                .map(|sp| {
                                    let sp = sp.trim();
                                    if sp.contains('.') {
                                        force_all_levels_part(sp)
                                    } else {
                                        format!("ibn.{sp}")
                                    }
                                })
                                .collect::<Vec<_>>()
                                .join("#")
                        } else if p.contains('.') {
                            force_all_levels_part(p)
                        } else {
                            format!("ibn.{p}")
                        }
                    })
                    .collect();
                out.push(parts.join("##"));
            } else if tok.contains('#') {
                let parts: Vec<String> = tok
                    .split('#')
                    .map(|p| {
                        let p = p.trim();
                        if p.contains('.') {
                            force_all_levels_part(p)
                        } else {
                            format!("ibn.{p}")
                        }
                    })
                    .collect();
                out.push(parts.join("#"));
            } else {
                out.push(force_all_levels_part(tok));
            }
        }
        Ok(out)
    }

    let forced_tokens = expand_all_tokens(dataset, rhs_tokens)?;
    let mut term_names: Vec<String> = Vec::new();
    let mut terms: Vec<DesignTerm> = Vec::new();
    let mut seen_keys: std::collections::HashSet<String> = std::collections::HashSet::new();
    for token in &forced_tokens {
        let expanded = if token.contains('#') && !token.contains("##") {
            let parts: Vec<&str> = token.split('#').collect();
            expand_hash_token(dataset, &parts, est_rows, true)?
        } else {
            expand_rhs_token(dataset, token, est_rows)?
        };
        for (name, term) in expanded {
            let key = if name.contains('#') {
                let mut ps: Vec<String> = name.split('#').map(|s| s.to_ascii_lowercase()).collect();
                ps.sort();
                ps.join("#")
            } else {
                name.to_ascii_lowercase()
            };
            if seen_keys.insert(key) {
                term_names.push(name);
                terms.push(term);
            }
        }
    }
    Ok((term_names, terms))
}

pub fn term_interaction_order(term: &DesignTerm) -> usize {
    match term {
        DesignTerm::Continuous(_) | DesignTerm::Indicator { .. } => 1,
        DesignTerm::Product(inner) => inner.iter().map(term_interaction_order).sum::<usize>().max(1),
    }
}

pub fn collinearity_sweep_order(terms: &[DesignTerm], noconstant: bool) -> Vec<usize> {
    let p = terms.len() + usize::from(!noconstant);
    let mut ord = Vec::with_capacity(p);
    if !noconstant {
        ord.push(p - 1);
    }
    let mut rhs_ord: Vec<usize> = (0..terms.len()).collect();
    rhs_ord.sort_by_key(|&j| term_interaction_order(&terms[j]));
    ord.extend(rhs_ord);
    ord
}
