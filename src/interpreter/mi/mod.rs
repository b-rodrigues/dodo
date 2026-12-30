#![allow(clippy::needless_range_loop, clippy::type_complexity, clippy::too_many_arguments)]

mod data_ops;
mod estimate_cmd;
mod impute_cmd;
mod io_mi;
mod manage;
mod postest_cmd;
mod ptrace;
mod state;

use super::*;
use crate::mi::{
    is_hard_missing, is_mi_system_var, is_soft_missing, is_wide_imp_var, parse_wide_var, MiStyle,
};

impl Interpreter {
    pub(super) fn exec_mi(&mut self, rest: &str, quiet: bool) -> Result<(), String> {
        let trimmed = rest.trim();
        let (raw_sub, after) = split_word(trimmed);
        let sub_clean = raw_sub.trim_end_matches([',', ':']);
        let rest_after_sub = &trimmed[sub_clean.len()..];
        let sub_lc = sub_clean.to_ascii_lowercase();
        match sub_lc.as_str() {
            "set" => self.exec_mi_set(after.trim(), quiet),
            "register" | "reg" => self.exec_mi_register(after.trim(), quiet),
            "unregister" | "unreg" => self.exec_mi_unregister(after.trim(), quiet),
            "query" | "q" => self.exec_mi_query(quiet),
            "unset" => self.exec_mi_unset(rest_after_sub.trim(), quiet),
            "impute" | "imp" => self.exec_mi_impute(rest_after_sub.trim(), quiet),
            "estimate" | "est" => self.exec_mi_estimate(rest_after_sub.trim(), quiet),
            "convert" | "conv" => self.exec_mi_convert(rest_after_sub.trim(), quiet),
            "copy" => self.exec_mi_copy(rest_after_sub.trim(), quiet),
            "erase" => self.exec_mi_erase(rest_after_sub.trim(), quiet),
            "update" => self.exec_mi_update(quiet),
            "varying" | "var" => self.exec_mi_varying(rest_after_sub.trim(), quiet),
            "extract" | "ext" => self.exec_mi_extract(rest_after_sub.trim(), quiet),
            "select" => self.exec_mi_select(rest_after_sub.trim(), quiet),
            "misstable" | "misst" => self.exec_mi_misstable(rest_after_sub.trim(), quiet),
            "passive" | "pas" => self.exec_mi_passive(rest_after_sub.trim(), quiet),
            "rename" | "ren" => self.exec_mi_rename(rest_after_sub.trim(), quiet),
            "replace0" => self.exec_mi_replace0(rest_after_sub.trim(), quiet),
            "reset" => self.exec_mi_reset(rest_after_sub.trim(), quiet),
            "xeq" => self.exec_mi_xeq(rest_after_sub.trim(), quiet),
            "add" => self.exec_mi_add(rest_after_sub.trim(), quiet),
            "append" => self.exec_mi_append(rest_after_sub.trim(), quiet),
            "merge" => self.exec_mi_merge(rest_after_sub.trim(), quiet),
            "expand" => self.exec_mi_expand(rest_after_sub.trim(), quiet),
            "reshape" => self.exec_mi_reshape(rest_after_sub.trim(), quiet),
            "stsplit" => self.exec_mi_stsplit_or_join("stsplit", rest_after_sub.trim(), quiet),
            "stjoin" => self.exec_mi_stsplit_or_join("stjoin", rest_after_sub.trim(), quiet),
            "import" => self.exec_mi_import(rest_after_sub.trim(), quiet),
            "export" => self.exec_mi_export(rest_after_sub.trim(), quiet),
            "test" => self.exec_mi_test(rest_after_sub.trim(), quiet),
            "testtransform" | "testtr" => self.exec_mi_testtransform(rest_after_sub.trim(), quiet),
            "predict" => self.exec_mi_predict(rest_after_sub.trim(), quiet),
            "predictnl" => self.exec_mi_predictnl(rest_after_sub.trim(), quiet),
            "ptrace" => self.exec_mi_ptrace(rest_after_sub.trim(), quiet),
            "describe" | "des" | "d" => self.exec_mi_describe(rest_after_sub.trim(), quiet),
            "fvset" | "svyset" | "stset" | "streset" | "st" | "tsset" | "xtset" | "cmset" => {
                self.exec_mi_xxxset(&sub_lc, rest_after_sub.trim(), quiet)
            }
            other => Err(subcommand_err("mi", other)),
        }
    }
}

pub(super) fn parse_mi_numlist(s: &str, max_m: usize) -> Result<Vec<usize>, String> {
    let mut list = Vec::new();
    for tok in s.split_whitespace() {
        if let Some((a, b)) = tok.split_once('/') {
            let lo: usize = a
                .trim()
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            let hi: usize = b
                .trim()
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            if lo <= hi {
                for v in lo..=hi {
                    if v > max_m {
                        return Err(rc_err(125, format!("imputation m={v} exceeds M={max_m}")));
                    }
                    if !list.contains(&v) {
                        list.push(v);
                    }
                }
            } else {
                for v in (hi..=lo).rev() {
                    if v > max_m {
                        return Err(rc_err(125, format!("imputation m={v} exceeds M={max_m}")));
                    }
                    if !list.contains(&v) {
                        list.push(v);
                    }
                }
            }
        } else {
            let v: usize = tok
                .trim()
                .parse()
                .map_err(|_| rc_err(121, format!("invalid numlist: {tok}")))?;
            if v > max_m {
                return Err(rc_err(125, format!("imputation m={v} exceeds M={max_m}")));
            }
            if !list.contains(&v) {
                list.push(v);
            }
        }
    }
    Ok(list)
}

pub(super) fn format_rle_counts(counts: &[usize]) -> String {
    if counts.is_empty() {
        return String::new();
    }
    let mut parts = Vec::new();
    let mut i = 0;
    while i < counts.len() {
        let v = counts[i];
        let mut run = 1;
        while i + run < counts.len() && counts[i + run] == v {
            run += 1;
        }
        if run > 1 {
            parts.push(format!("{run}*{v}"));
        } else {
            parts.push(format!("{v}"));
        }
        i += run;
    }
    parts.join(", ")
}
