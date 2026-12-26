//! Stata return codes (`_rc`) carried inside error messages.
//!
//! Interpreter functions return `Result<_, String>`. Rather than guessing the
//! return code from the message text, call sites that know the Stata code attach
//! it with [`rc_err`]; the code travels invisibly (a control-character suffix)
//! through `?` propagation and is read back by [`error_to_rc`] when `capture`
//! records `_rc`. [`strip_rc`] removes it before an error is shown to the user.
//! Errors without an attached code fall back to [`classify_message`].

const RC_MARK: char = '\u{1}';

/// Attach a Stata return code to an error message.
pub fn rc_err(code: i32, msg: impl Into<String>) -> String {
    format!("{}{RC_MARK}{code}", msg.into())
}

/// Split an error into its visible message and its attached return code, if any.
pub fn split_rc(msg: &str) -> (&str, Option<i32>) {
    if let Some((text, code)) = msg.rsplit_once(RC_MARK) {
        if let Ok(code) = code.parse::<i32>() {
            return (text, Some(code));
        }
    }
    (msg, None)
}

/// The user-visible text of an error (return code removed).
pub fn strip_rc(msg: &str) -> String {
    split_rc(msg).0.to_string()
}

/// Return code for an error: the attached code if present, else a classification
/// of the message text, else 198 ("invalid syntax").
pub fn error_to_rc(msg: &str) -> i32 {
    let (text, code) = split_rc(msg);
    code.unwrap_or_else(|| classify_message(text))
}

/// Consistent Stata `r(198)` error for a missing or unrecognized/unimplemented
/// subcommand. Reuses [`crate::help::subcommands_for`] so CLI error hints and
/// REPL autocomplete share a single source of truth.
pub fn subcommand_err(cmd: &str, sub: &str) -> String {
    let clean_sub = sub.trim();
    let valid = crate::help::subcommands_for(cmd);
    if clean_sub.is_empty() {
        match valid {
            Some(list) if !list.is_empty() => rc_err(
                198,
                format!("{cmd}: subcommand required ({})", list.join(", ")),
            ),
            _ => rc_err(198, format!("{cmd}: subcommand required")),
        }
    } else {
        match valid {
            Some(list) if !list.is_empty() => rc_err(
                198,
                format!(
                    "{cmd}: subcommand '{clean_sub}' is not implemented (valid: {})",
                    list.join(", ")
                ),
            ),
            _ => rc_err(
                198,
                format!("{cmd}: subcommand '{clean_sub}' is not implemented"),
            ),
        }
    }
}

/// Best-effort mapping of an untagged message to the Stata return code that
/// Stata itself would produce for the same failure.
pub fn classify_message(msg: &str) -> i32 {
    let lower = msg.to_ascii_lowercase();
    let has = |needle: &str| lower.contains(needle);
    if has("file not found") || has("directory not found") || has("no such file") {
        601
    } else if has("already exists") && has("file") {
        602
    } else if has("already defined") || (has("variable") && has("already exists")) {
        110
    } else if has("variable") && has("not found") {
        111
    } else if has("assertion is false") {
        9
    } else if has("no data in memory") || has("no dataset in memory") {
        3
    } else if has("no observations") {
        2000
    } else if has("insufficient observations") || has("not enough observations") {
        2001
    } else if has("type mismatch") {
        109
    } else if has("unknown function") || (has("function '") && has("is not supported")) {
        133
    } else if has("not sorted") {
        5
    } else if lower.starts_with("command '") && has("is not implemented") {
        199
    } else if has("already exists") {
        602
    } else if has("data already in memory") {
        4
    } else {
        // Stata's code for syntax/option/usage problems
        198
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn attached_code_round_trips_and_is_invisible_after_strip() {
        let e = rc_err(199, "command 'foobar' is not implemented");
        assert_eq!(error_to_rc(&e), 199);
        assert_eq!(strip_rc(&e), "command 'foobar' is not implemented");
        assert_eq!(split_rc(&e), ("command 'foobar' is not implemented", Some(199)));
        // an untagged message has no code
        assert_eq!(split_rc("plain"), ("plain", None));
        // a trailing control char without a numeric code is left alone
        assert_eq!(split_rc("odd\u{1}x"), ("odd\u{1}x", None));
    }

    #[test]
    fn code_survives_message_wrapping_via_prefixes() {
        // callers that wrap with format!("prefix: {e}") keep the suffix intact
        let e = rc_err(9, "assertion is false");
        let wrapped = format!("do-file failed: {e}");
        assert_eq!(error_to_rc(&wrapped), 9);
    }

    #[test]
    fn untagged_messages_are_classified_like_stata() {
        assert_eq!(classify_message("command 'foobar' is not implemented"), 199);
        assert_eq!(classify_message("assertion is false"), 9);
        assert_eq!(classify_message("assertion is false; 2 of 5 observations failed"), 9);
        assert_eq!(classify_message("variable 'x' not found"), 111);
        assert_eq!(classify_message("file not found: a.dta"), 601);
        assert_eq!(classify_message("directory not found: /x"), 601);
        assert_eq!(classify_message("file a.csv already exists; specify replace"), 602);
        assert_eq!(classify_message("no data in memory"), 3);
        assert_eq!(classify_message("data already in memory; specify , clear"), 4);
        assert_eq!(classify_message("insufficient observations for melogit"), 2001);
        assert_eq!(classify_message("function 'bogus()' is not supported"), 133);
        assert_eq!(classify_message("regress option is not implemented: foo"), 198);
        assert_eq!(classify_message("something unexpected"), 198);
    }

    #[test]
    fn subcommand_err_formats_empty_and_unknown_with_rc_198() {
        let empty = subcommand_err("duplicates", "");
        assert_eq!(error_to_rc(&empty), 198);
        assert!(strip_rc(&empty).starts_with("duplicates: subcommand required ("));
        assert!(strip_rc(&empty).contains("report"));

        let unknown = subcommand_err("reshape", "diagonal");
        assert_eq!(error_to_rc(&unknown), 198);
        assert!(strip_rc(&unknown).contains("reshape: subcommand 'diagonal' is not implemented"));
        assert!(strip_rc(&unknown).contains("long, wide"));

        let uncataloged = subcommand_err("customcmd", "");
        assert_eq!(error_to_rc(&uncataloged), 198);
        assert_eq!(strip_rc(&uncataloged), "customcmd: subcommand required");
    }
}
