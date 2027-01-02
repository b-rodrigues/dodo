//! Rich interactive REPL for Dodo: context-aware tab completion, inline history
//! hints, Stata syntax highlighting, multiline block handling, dynamic prompt,
//! and REPL dot-commands.

use std::borrow::Cow;
use std::env;
use std::fs;
use std::io::{self, BufRead, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::sync::{Arc, RwLock};
use std::time::Instant;

use rustyline::completion::{Completer, Pair};
use rustyline::error::ReadlineError;
use rustyline::highlight::{CmdKind, Highlighter};
use rustyline::hint::{Hinter, HistoryHinter};
use rustyline::validate::{ValidationContext, ValidationResult, Validator};
use rustyline::{CompletionType, Config, Context, Editor, Helper};

use crate::errors::{error_to_rc, strip_rc};
use crate::help::{all_topic_names, subcommands_for};
use crate::interpreter::{Interpreter, ReplSnapshot};

pub struct ReplOptions {
    pub no_banner: bool,
    pub color: bool,
    pub timing: bool,
    pub history_path: Option<PathBuf>,
    pub initial_snippet: Option<String>,
    pub project_label: Option<String>,
}

/// Canonical implemented Stata commands used for completion & syntax highlighting.
pub const STATA_COMMANDS: &[&str] = &[
    "about", "acprplot", "adopath", "alpha", "ameans", "anova", "append", "areg", "args",
    "assert", "assertnested", "avplot", "avplots", "arch", "arima", "arimasoc", "bayesboot", "bcal", "bcskew0", "betareg", "binreg", "biprobit",
    "bitest", "bitesti", "bootstrap", "boxcox", "break", "brier", "browse", "bsample", "bsqreg",
    "bstat", "by", "bysort", "capture", "cat", "cc", "cchart", "cci", "cd", "centile", "cf",
    "cfprobit", "cfregress", "changeeol", "char", "checksum", "churdle", "ci", "cii", "clear", "c_local", "clogit",
    "cloglog", "clonevar", "cls", "cluster", "cnsreg", "codebook", "collapse", "collect",
    "compare", "compress", "confirm", "constraint", "continue", "contract", "contrast", "copy",
    "corr2data", "correlate", "count", "cpoisson", "cprplot", "cross", "cs", "cscript", "csi", "cumul", "cusum", "cwf",
    "datasignature", "decode", "demandsys", "describe", "destring", "dfbeta", "dfuller",
    "didregress", "diflogistic", "difmh", "dir", "discard", "display", "do", "dotplot", "drawnorm", "drop", "ds", "dstdize",
    "dtable", "duplicates", "dydx", "dyngen", "egen", "eintreg", "eivreg", "else", "encode", "end", "eoprobit", "eprobit", "erase", "eregress", "ereturn",
    "error", "esize", "esizei", "estat", "est_expand", "estimates", "etable", "exit", "exlogistic",
    "expand", "expandcl", "expoisson", "export", "factor", "file", "filefilter", "fillin",
    "findfile", "finportfolio", "finregress", "finreturns", "finsummarize", "finvalrisk", "fmm", "foreach", "forecast", "format", "forvalues", "fp", "fracplot", "fracpred",
    "fracreg", "frame", "frames", "fralias", "frget", "frlink", "frunalias", "frontier", "fvexpand", "fvrevar", "fvset",
    "generate", "getmata", "gettoken", "gladder", "glm", "global", "gmm", "gnbreg", "graph",
    "gsort", "hausman", "heckman", "heckoprobit", "heckpoisson", "heckprobit", "help",
    "hetoprobit", "hetprobit", "hetregress", "hexdump", "histogram", "icc", "if", "import", "include",
    "infile", "infix", "input", "insheet", "insobs", "inspect", "integ", "intreg", "ipolate", "iqreg", "ir", "iri", "irt", "irtgraph",
    "isid", "istdize", "ivfprobit", "ivpoisson", "ivprobit", "ivqregress", "ivregress", "ivtobit",
    "jackknife", "joinby", "kappa", "kapwgt", "kdensity", "keep", "ksmirnov", "ktau", "kwallis",
    "label", "labelbook", "ladder", "lcstats", "levelsof", "lincom", "line", "linktest", "list", "lmbuild", "lnskew0",
    "local", "log", "cmdlog", "logistic", "logit", "loneway", "lookfor", "lowess", "lpoly", "lroc", "lrtest", "ls", "lsens",
    "lv", "lvr2plot", "macro", "makespline", "margins", "marginsplot", "mark", "markout",
    "marksample", "mata", "mat_capp", "matlist", "matrix", "mcc", "mcci", "mean", "median",
    "mecloglog", "meglm", "meintreg", "melogit", "menbreg", "menl", "meologit", "meoprobit",
    "mepoisson", "meprobit", "merge", "mestreg", "metobit", "mfp", "mhodds", "mi", "misstable",
    "mixed", "mkdir", "mkf", "mkmat",
    "mkspline", "ml", "mleval", "mlexp", "mlmatsum", "mlogit", "mlopts", "mlsum", "mlvecsum",
    "move", "mprobit", "mvdecode", "mvencode", "mvreg", "nbreg", "nestreg", "newey", "nl", "nlcom",
    "nlsur", "noisily", "notes", "npgraph", "npregress", "nptrend", "numlist", "ologit", "oneway",
    "oprobit", "opts_exclusive", "order", "orthog", "orthpoly", "outfile", "outsheet", "parse",
    "pause", "pchart", "pcorr", "pctile", "permute", "pkcollapse", "pkcross", "pkequiv", "pkexamine",
    "pkshape", "pksumm", "pnorm", "post", "postclose", "postfile", "power", "pperron", "prais",
    "predict", "predictnl", "preserve", "print", "printer", "program", "proportion", "prtest",
    "prtesti", "putexcel", "putmata", "pwcompare", "pwcorr", "pwd", "pwf", "pwmean", "qladder",
    "qreg", "qqplot", "query", "quietly", "quit", "range", "ranksum", "ratio", "rchart", "rcof", "recast",
    "recode", "reg3", "regress", "rename", "replace", "reri", "reshape", "restore", "return",
    "rmdir", "robvar", "roccomp", "rocfit", "rocgold", "rocreg", "rocregplot", "roctab", "rolling",
    "rreg", "run", "runtest", "rvfplot", "rvpplot", "rwgen", "sample", "save", "scalar", "scatter", "scobit",
    "sdtest", "sdtesti", "separate", "serrbar", "set", "set_defaults", "sfrancia", "shell", "shewhart",
    "signrank", "signtest", "simulate", "sktest", "slogit", "smooth", "snapshot", "sort", "spearman",
    "spikeplot", "split", "splitsample", "sqreg", "sreturn", "stack", "statsby", "stcox", "stdescribe", "stem",
    "stepwise", "stcurve", "stmh", "stphplot", "strate", "sts", "stset", "stsplit", "stsum", "suest",
    "summarize", "sunflower", "sureg", "svmat", "svy", "svyset", "swilk", "symmetry", "symmi",
    "syntax", "sysdir", "sysuse", "tab1", "tab2", "tabdisp", "tabi", "table", "tabodds", "tabstat",
    "tabulate", "teffects", "tempfile", "tempname", "tempvar", "test", "testnl", "testparm",
    "tetrachoric", "timer", "tnbreg", "tobit", "tokenize", "tostring", "total", "tpoisson",
    "translate", "translator", "transmap", "truncreg", "tsappend", "tsfill", "tsline", "tsreport",
    "tsset", "tsunab", "ttest", "ttesti", "twoway", "type", "unopvarlist", "unzipfile", "update", "use", "var",
    "varsoc", "varmanage", "version", "view", "vl", "vwls", "webuse", "which", "while", "wildbootstrap", "xchart",
    "quadchk", "xi", "xpose", "xtabond", "xtcloglog", "xtcointtest", "xtdata", "xtdescribe",
    "xtdidregress", "xtdpd", "xtdpdsys", "xteintreg", "xteoprobit", "xteprobit", "xteregress",
    "xtfrontier", "xtgee", "xtgls", "xtheckman", "xthtaylor",
    "xtile", "xtintreg", "xtivreg", "xtline", "xtlogit", "xtmixed", "xtmlogit", "xtnbreg",
    "xtologit", "xtoprobit", "xtpcse", "xtpoisson", "xtprobit", "xtrc", "xtreg", "xtregar",
    "xtset", "xtstreg", "xtsum", "xttab", "xttobit", "xttrans", "xtunitroot", "xtvar", "xtvarsoc",
    "zinb", "ziologit",
    "zioprobit", "zip", "zipfile", "ztest", "ztesti",
];

const DOT_COMMANDS: &[(&str, &str)] = &[
    (".help", "Show REPL dot-commands and keybindings"),
    (".vars", "List dataset variables [optional substring filter]"),
    (".frames", "List frames and their dimensions"),
    (".macros", "List defined local and global macros"),
    (".scalars", "List defined scalars and values"),
    (".matrices", "List defined matrices and dimensions"),
    (".programs", "List user-defined and loaded ado programs"),
    (".results", "Show current r(), e(), and s() results"),
    (".status", "Show session status (version, cwd, frame, dims, rc)"),
    (".run", "Run a .do file inside the live session"),
    (".timing", "Toggle command timing display [on|off]"),
    (".color", "Toggle ANSI colors and highlighting [on|off]"),
    (".quit", "Exit the REPL"),
    (".exit", "Exit the REPL"),
];

const PREFIX_COMMANDS: &[&str] = &[
    "qui", "quie", "quiet", "quietl", "quietly", "cap", "capt", "captu", "captur", "capture",
    "noi", "nois", "noisi", "noisil", "noisily",
];

const KEYWORDS: &[&str] = &[
    "if", "in", "using", "by", "bysort", "of", "forvalues", "foreach", "while", "else", "end",
];

fn options_for(cmd: &str) -> &'static [&'static str] {
    match cmd {
        "regress" | "reg" | "areg" | "ivregress" => &[
            "absorb(", "beta", "coeflegend", "depname(", "level(", "noconstant", "noheader",
            "notable", "plus", "small", "vce(",
        ],
        "summarize" | "sum" | "su" => &["detail", "format", "meanonly", "separator("],
        "tabulate" | "tab" | "ta" => &[
            "cell", "chi2", "col", "collect", "generate(", "matcell(", "matcol(", "matrow(",
            "missing", "nofreq", "nolabel", "row", "sort", "summarize(",
        ],
        "list" | "li" | "l" => &["abbreviate(", "clean", "header", "noobs", "separator("],
        "describe" | "des" | "d" => &["fullnames", "numbers", "short", "simple", "varlist"],
        "use" | "u" | "us" | "sysuse" | "webuse" => &["clear", "nolabel"],
        "save" | "sa" | "sav" => &["emptyok", "nolabel", "orphans", "replace"],
        "import" => &[
            "bindquote(", "case(", "cellrange(", "clear", "colrange(", "delimiters(", "describe",
            "encoding(", "firstrow", "numericcols(", "rowrange(", "sheet(", "stringcols(",
            "varnames(",
        ],
        "export" => &[
            "cell(", "delimiter(", "firstrow(", "novarnames", "replace", "sheet(", "sheetmodify",
            "sheetreplace",
        ],
        "merge" => &[
            "assert(", "force", "generate(", "keep(", "keepusing(", "nogenerate", "nolabel",
            "nonotes", "noreport", "replace", "sorted", "update",
        ],
        "append" => &["force", "generate(", "keep(", "nolabel", "nonotes"],
        "collapse" => &["by(", "cw", "fast"],
        "reshape" => &["i(", "j(", "string"],
        "generate" | "gen" | "ge" | "g" => &["after(", "before(", "nopromote"],
        "encode" | "decode" | "destring" | "tostring" | "recode" => &[
            "dpcomma", "float", "force", "format(", "generate(", "ignore(", "label(", "percent",
            "replace", "usedisplayformat",
        ],
        "xtreg" | "xtlogit" | "xtpoisson" | "xtivreg" => &[
            "be", "exposure(", "fe", "i(", "irr", "level(", "mle", "offset(", "or", "pa", "re",
            "vce(",
        ],
        "logit" | "logistic" | "probit" | "poisson" | "nbreg" | "gnbreg" | "clogit" | "cloglog"
        | "mlogit" | "ologit" | "oprobit" | "stcox" => &[
            "asis", "baseoutcome(", "breslow", "coef", "efron", "eform", "exposure(", "from(",
            "group(", "irr", "level(", "noconstant", "noheader", "nohr", "nolog", "notable",
            "offset(", "or", "rrr", "strata(", "vce(",
        ],
        "margins" => &[
            "asbalanced", "asobserved", "at(", "atmeans", "coeflegend", "dydx(", "eydx(", "eyex(",
            "level(", "noesample", "over(", "predict(", "pwcompare", "vce(",
        ],
        "predict" => &[
            "d", "margins", "outcome(", "p", "pr", "residuals", "rstandard", "score", "stdp", "xb",
            "xbd",
        ],
        "ttest" | "prtest" | "ztest" => &["by(", "count", "level(", "unequal", "unpaired", "welch"],
        "table" => &[
            "nformat(", "nototals", "sformat(", "statistic(", "style(", "totals(",
        ],
        "histogram" | "hist" => &[
            "bin(", "density", "fraction", "frequency", "percent", "saving(", "title(", "width(",
        ],
        "graph" | "twoway" | "scatter" | "line" => &[
            "legend(", "name(", "replace", "saving(", "subtitle(", "title(", "xtitle(", "ytitle(",
        ],
        "bootstrap" | "bs" | "simulate" => &[
            "cluster(", "level(", "nodots", "reps(", "saving(", "seed(", "strata(",
        ],
        _ => &[
            "by(", "clear", "detail", "generate(", "level(", "missing", "noconstant", "nolabel",
            "replace", "saving(", "vce(",
        ],
    }
}

fn file_extensions_for(cmd: &str, sub: Option<&str>) -> &'static [&'static str] {
    match (cmd, sub) {
        ("use" | "save" | "append" | "merge" | "joinby", _) => &["dta"],
        ("do" | "run" | "include" | ".run", _) => &["do", "ado"],
        ("import" | "export", Some("delimited")) | ("insheet" | "outsheet", _) => {
            &["csv", "tsv", "txt"]
        }
        ("import" | "export", Some("excel")) => &["xlsx", "xls", "ods"],
        ("log" | "cmdlog", Some("using")) => &["log", "smcl", "txt", "do"],
        ("graph", Some("export")) => &["svg", "png", "pdf"],
        _ => &[],
    }
}

fn is_file_command(cmd: &str, sub: Option<&str>) -> bool {
    matches!(
        (cmd, sub),
        (
            "use" | "u"
                | "us"
                | "save"
                | "sa"
                | "sav"
                | "append"
                | "merge"
                | "joinby"
                | "do"
                | "run"
                | "include"
                | ".run"
                | "type"
                | "ty"
                | "typ"
                | "cat"
                | "erase"
                | "rm"
                | "cd"
                | "copy"
                | "mkdir"
                | "rmdir"
                | "findfile"
                | "filefilter"
                | "infile"
                | "outfile"
                | "insheet"
                | "outsheet"
                | "print",
            _
        ) | ("import" | "export", Some("delimited" | "excel"))
            | ("log" | "cmdlog", Some("using"))
            | ("graph", Some("export" | "save" | "use"))
    )
}

pub fn default_history_path() -> Option<PathBuf> {
    if let Some(custom) = env::var_os("DODO_HISTORY_FILE") {
        if !custom.is_empty() {
            return Some(PathBuf::from(custom));
        }
    }
    crate::output::home_dir().map(|h| h.join(".dodo_history"))
}

struct DodoHelper {
    snapshot: Arc<RwLock<ReplSnapshot>>,
    hinter: HistoryHinter,
    color: bool,
}

impl DodoHelper {
    fn new(snapshot: Arc<RwLock<ReplSnapshot>>, color: bool) -> Self {
        Self {
            snapshot,
            hinter: HistoryHinter::new(),
            color,
        }
    }
}

impl Helper for DodoHelper {}

impl Validator for DodoHelper {
    fn validate(&self, _ctx: &mut ValidationContext<'_>) -> rustyline::Result<ValidationResult> {
        Ok(ValidationResult::Valid(None))
    }
}

impl Hinter for DodoHelper {
    type Hint = String;

    fn hint(&self, line: &str, pos: usize, ctx: &Context<'_>) -> Option<String> {
        if pos < line.len() || line.trim().is_empty() {
            return None;
        }
        self.hinter.hint(line, pos, ctx)
    }
}

fn is_token_delim(ch: char) -> bool {
    ch.is_whitespace()
        || matches!(
            ch,
            ',' | ';' | '(' | ')' | '[' | ']' | '=' | '+' | '*' | '/' | '<' | '>' | '&' | '|'
                | '!' | '~'
        )
}

fn unquoted_comma_before(s: &str) -> bool {
    let mut in_dq = false;
    let mut paren_depth: usize = 0;
    for ch in s.chars() {
        match ch {
            '"' => in_dq = !in_dq,
            '(' if !in_dq => paren_depth += 1,
            ')' if !in_dq => paren_depth = paren_depth.saturating_sub(1),
            ',' if !in_dq && paren_depth == 0 => return true,
            _ => {}
        }
    }
    false
}

/// Extract command words starting from the effective command (skipping `qui`/`cap`/`noi` and
/// prefix clauses ending in `:`).
fn command_tokens(before_cursor: &str) -> (Vec<&str>, bool) {
    let mut slice = before_cursor;
    // Strip leading prefix clauses like `bysort g:`, `frame f:`, `svy:`, `quietly ...`
    if let Some(colon_idx) = slice.rfind(':') {
        // Ensure colon isn't inside quotes or `1:1`/`m:1`/`1:m`
        let in_quotes = slice[..colon_idx].chars().filter(|&c| c == '"').count() % 2 == 1;
        let prev_char = slice[..colon_idx].chars().next_back();
        let next_char = slice[colon_idx + 1..].chars().next();
        let is_merge_spec = matches!(
            (prev_char, next_char),
            (Some('1' | 'm'), Some('1' | 'm'))
        );
        if !in_quotes && !is_merge_spec {
            slice = &slice[colon_idx + 1..];
        }
    }
    let ends_with_ws = slice.ends_with(char::is_whitespace);
    let mut words: Vec<&str> = slice.split_whitespace().collect();
    while let Some(first) = words.first() {
        let lower = first.to_ascii_lowercase();
        if PREFIX_COMMANDS.contains(&lower.as_str()) {
            words.remove(0);
        } else {
            break;
        }
    }
    (words, ends_with_ws)
}

fn filter_pairs<I, S>(candidates: I, prefix: &str, suffix: &str) -> Vec<Pair>
where
    I: IntoIterator<Item = S>,
    S: AsRef<str>,
{
    let lower_prefix = prefix.to_ascii_lowercase();
    let mut exact: Vec<String> = Vec::new();
    let mut ci: Vec<String> = Vec::new();
    for item in candidates {
        let s = item.as_ref();
        if s.starts_with(prefix) {
            exact.push(s.to_string());
        } else if s.to_ascii_lowercase().starts_with(&lower_prefix) {
            ci.push(s.to_string());
        }
    }
    let mut out: Vec<String> = if !exact.is_empty() { exact } else { ci };
    out.sort();
    out.dedup();
    out.into_iter()
        .map(|s| Pair {
            display: s.clone(),
            replacement: format!("{s}{suffix}"),
        })
        .collect()
}

fn complete_paths(
    partial: &str,
    cwd: &Path,
    sandbox: bool,
    workdir: &Path,
    preferred_exts: &[&str],
) -> Vec<Pair> {
    let (dir_prefix, file_prefix) = match partial.rfind('/') {
        Some(idx) => (&partial[..=idx], &partial[idx + 1..]),
        None => ("", partial),
    };

    let search_dir = if dir_prefix.is_empty() {
        cwd.to_path_buf()
    } else {
        let p = Path::new(dir_prefix);
        if p.is_absolute() {
            if sandbox {
                return Vec::new();
            }
            p.to_path_buf()
        } else {
            cwd.join(p)
        }
    };

    if sandbox {
        if let (Ok(canon_dir), Ok(canon_root)) = (search_dir.canonicalize(), workdir.canonicalize()) {
            if !canon_dir.starts_with(&canon_root) {
                return Vec::new();
            }
        } else {
            return Vec::new();
        }
    }

    let Ok(entries) = fs::read_dir(&search_dir) else {
        return Vec::new();
    };

    let show_hidden = file_prefix.starts_with('.');
    let mut dirs: Vec<(String, String)> = Vec::new();
    let mut pref_files: Vec<(String, String)> = Vec::new();
    let mut other_files: Vec<(String, String)> = Vec::new();

    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().to_string();
        if !show_hidden && name.starts_with('.') {
            continue;
        }
        if !name.starts_with(file_prefix) {
            continue;
        }
        let is_dir = entry.file_type().map(|t| t.is_dir()).unwrap_or(false);
        if is_dir {
            let disp = format!("{name}/");
            let repl = format!("{dir_prefix}{name}/");
            dirs.push((disp, repl));
        } else {
            let ext = Path::new(&name)
                .extension()
                .and_then(|e| e.to_str())
                .map(|e| e.to_ascii_lowercase())
                .unwrap_or_default();
            let repl = format!("{dir_prefix}{name}");
            if !preferred_exts.is_empty() && preferred_exts.iter().any(|p| *p == ext) {
                pref_files.push((name, repl));
            } else {
                other_files.push((name, repl));
            }
        }
    }

    dirs.sort_by(|a, b| a.0.cmp(&b.0));
    pref_files.sort_by(|a, b| a.0.cmp(&b.0));
    other_files.sort_by(|a, b| a.0.cmp(&b.0));

    let mut out = Vec::with_capacity(dirs.len() + pref_files.len() + other_files.len());
    for (display, replacement) in dirs.into_iter().chain(pref_files).chain(other_files) {
        out.push(Pair {
            display,
            replacement,
        });
    }
    out
}

fn is_factor_or_ts_prefix(token: &str) -> Option<usize> {
    let dot_idx = token.rfind('.')?;
    let prefix = &token[..dot_idx];
    let lower = prefix.to_ascii_lowercase();
    let is_fv = matches!(
        lower.as_str(),
        "i" | "c" | "o" | "bn" | "ibn" | "ib" | "ibfirst" | "iblast" | "ibfreq" | "ibnone"
    ) || lower
        .strip_prefix("ib")
        .is_some_and(|rest| !rest.is_empty() && rest.chars().all(|c| c.is_ascii_digit()));
    let is_ts = lower
        .strip_prefix(['l', 'f', 'd', 's'])
        .is_some_and(|rest| rest.is_empty() || rest.chars().all(|c| c.is_ascii_digit()));
    (is_fv || is_ts).then_some(dot_idx + 1)
}

pub fn compute_completions(line: &str, pos: usize, snap: &ReplSnapshot) -> (usize, Vec<Pair>) {
    let before = &line[..pos];

    // 1. Dot-command at start of line
    let trimmed_before = before.trim_start();
    if trimmed_before.starts_with('.') && !trimmed_before.contains(char::is_whitespace) {
        let start = before.len() - trimmed_before.len();
        let pairs = filter_pairs(DOT_COMMANDS.iter().map(|(c, _)| *c), trimmed_before, "");
        return (start, pairs);
    }

    // 2. Quoted filename completion (inside unclosed double quote)
    let dq_positions: Vec<usize> = before.match_indices('"').map(|(i, _)| i).collect();
    if dq_positions.len() % 2 == 1 {
        let qstart = *dq_positions.last().unwrap() + 1;
        let partial = &before[qstart..];
        let (words, _) = command_tokens(&before[..qstart - 1]);
        let cmd = words.first().map(|s| s.to_ascii_lowercase()).unwrap_or_default();
        let sub = words.get(1).map(|s| s.to_ascii_lowercase());
        let exts = file_extensions_for(&cmd, sub.as_deref());
        let pairs = complete_paths(partial, &snap.cwd, snap.sandbox, &snap.workdir, exts);
        return (qstart, pairs);
    }

    // 3. Stored result completion: r( / e( / s(
    for (prefix, names) in [
        ("r(", &snap.r_names),
        ("e(", &snap.e_names),
        ("s(", &snap.s_names),
    ] {
        if let Some(idx) = before.rfind(prefix) {
            let inside = &before[idx + prefix.len()..];
            let valid_ident = inside
                .chars()
                .all(|c| c.is_ascii_alphanumeric() || c == '_');
            let prev_ok = idx == 0
                || before[..idx]
                    .chars()
                    .next_back()
                    .is_some_and(|c| !c.is_ascii_alphanumeric() && c != '_');
            if valid_ident && prev_ok {
                let start = idx + prefix.len();
                let pairs = filter_pairs(names.iter().map(|s| s.as_str()), inside, ")");
                return (start, pairs);
            }
        }
    }

    // 4. Local macro completion: `name
    if let Some(tick) = before.rfind('`') {
        let after = &before[tick + 1..];
        if !after.contains('\'') && after.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
            let start = tick + 1;
            let pairs = filter_pairs(snap.locals.iter().map(|(k, _)| k.as_str()), after, "'");
            return (start, pairs);
        }
    }

    // 5. Global macro completion: ${name or $name
    if let Some(dollar) = before.rfind('$') {
        let after = &before[dollar + 1..];
        if let Some(inner) = after.strip_prefix('{') {
            if !inner.contains('}') && inner.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
                let start = dollar + 2;
                let pairs = filter_pairs(snap.globals.iter().map(|(k, _)| k.as_str()), inner, "}");
                return (start, pairs);
            }
        } else if after.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
            let start = dollar + 1;
            let pairs = filter_pairs(snap.globals.iter().map(|(k, _)| k.as_str()), after, "");
            return (start, pairs);
        }
    }

    // Find current token bounds
    let token_start = before
        .rfind(is_token_delim)
        .map(|i| i + before[i..].chars().next().unwrap().len_utf8())
        .unwrap_or(0);
    let token = &before[token_start..];

    // 6. Factor / time-series variable prefix: i.var, c.var, L.var, etc.
    if let Some(offset) = is_factor_or_ts_prefix(token) {
        let start = token_start + offset;
        let partial = &token[offset..];
        let pairs = filter_pairs(snap.vars.iter().map(|v| v.name.as_str()), partial, "");
        return (start, pairs);
    }

    let (words, ends_with_ws) = command_tokens(before);
    let effective_word_idx = if ends_with_ws {
        words.len()
    } else {
        words.len().saturating_sub(1)
    };
    let cmd_lower = words
        .first()
        .map(|s| s.to_ascii_lowercase())
        .unwrap_or_default();
    let sub_lower = words.get(1).map(|s| s.to_ascii_lowercase());

    // 7. Options after unquoted comma
    if unquoted_comma_before(before) {
        let opts = options_for(&cmd_lower);
        let pairs = filter_pairs(opts.iter().copied(), token, "");
        return (token_start, pairs);
    }

    // 8. Command position
    if effective_word_idx == 0 {
        let mut all_cmds: Vec<&str> = Vec::with_capacity(STATA_COMMANDS.len() + snap.programs.len());
        all_cmds.extend_from_slice(STATA_COMMANDS);
        for p in &snap.programs {
            all_cmds.push(p.as_str());
        }
        let pairs = filter_pairs(all_cmds, token, "");
        return (token_start, pairs);
    }

    // 9. Subcommand position (word 1)
    if effective_word_idx == 1 {
        if cmd_lower == "help" {
            let mut topics: Vec<&str> = all_topic_names();
            topics.extend_from_slice(STATA_COMMANDS);
            let pairs = filter_pairs(topics, token, "");
            return (token_start, pairs);
        }
        if let Some(subs) = subcommands_for(&cmd_lower) {
            let mut candidates: Vec<&str> = subs.to_vec();
            if cmd_lower == "frame" || cmd_lower == "frames" {
                for f in &snap.frames {
                    candidates.push(f.name.as_str());
                }
            }
            let pairs = filter_pairs(candidates, token, "");
            if !pairs.is_empty() || !is_file_command(&cmd_lower, None) {
                return (token_start, pairs);
            }
        }
    }

    // 10. Context-aware dynamic completions for specific command + subcommand pairs
    if effective_word_idx >= 2 {
        match (cmd_lower.as_str(), sub_lower.as_deref()) {
            ("frame" | "frames", Some("change" | "drop" | "copy" | "rename" | "post")) => {
                let pairs = filter_pairs(snap.frames.iter().map(|f| f.name.as_str()), token, "");
                return (token_start, pairs);
            }
            ("matrix" | "mat", Some("list" | "drop" | "rename" | "rownames" | "colnames" | "roweq" | "coleq")) => {
                let pairs = filter_pairs(snap.matrices.iter().map(|(k, _, _)| k.as_str()), token, "");
                return (token_start, pairs);
            }
            ("scalar", Some("list" | "drop")) => {
                let pairs = filter_pairs(snap.scalars.iter().map(|(k, _)| k.as_str()), token, "");
                return (token_start, pairs);
            }
            ("program" | "prog", Some("drop" | "list")) => {
                let pairs = filter_pairs(snap.programs.iter().map(|s| s.as_str()), token, "");
                return (token_start, pairs);
            }
            ("label" | "lab" | "la", Some("values")) if effective_word_idx >= 3 => {
                let pairs = filter_pairs(snap.value_labels.iter().map(|s| s.as_str()), token, "");
                return (token_start, pairs);
            }
            ("label" | "lab" | "la", Some("drop" | "list")) => {
                let pairs = filter_pairs(snap.value_labels.iter().map(|s| s.as_str()), token, "");
                return (token_start, pairs);
            }
            _ => {}
        }
    }
    if cmd_lower == "matlist" || cmd_lower == "svmat" {
        let pairs = filter_pairs(snap.matrices.iter().map(|(k, _, _)| k.as_str()), token, "");
        return (token_start, pairs);
    }
    if cmd_lower == "cwf" {
        let pairs = filter_pairs(snap.frames.iter().map(|f| f.name.as_str()), token, "");
        return (token_start, pairs);
    }

    // 11. Unquoted filename completion for file-taking commands
    if is_file_command(&cmd_lower, sub_lower.as_deref()) {
        let exts = file_extensions_for(&cmd_lower, sub_lower.as_deref());
        let pairs = complete_paths(token, &snap.cwd, snap.sandbox, &snap.workdir, exts);
        if !pairs.is_empty() {
            return (token_start, pairs);
        }
    }

    // 12. General argument position: variables (+ scalars/matrices after `=`)
    let mut candidates: Vec<&str> = snap.vars.iter().map(|v| v.name.as_str()).collect();
    if before.contains('=') {
        for (k, _) in &snap.scalars {
            candidates.push(k.as_str());
        }
        for (k, _, _) in &snap.matrices {
            candidates.push(k.as_str());
        }
    }
    if candidates.is_empty() {
        return (token_start, Vec::new());
    }
    let pairs = filter_pairs(candidates, token, "");
    (token_start, pairs)
}

impl Completer for DodoHelper {
    type Candidate = Pair;

    fn complete(
        &self,
        line: &str,
        pos: usize,
        _ctx: &Context<'_>,
    ) -> rustyline::Result<(usize, Vec<Pair>)> {
        let snap = self.snapshot.read().map(|g| g.clone()).unwrap_or_default();
        Ok(compute_completions(line, pos, &snap))
    }
}

fn find_matching_bracket(bytes: &[u8], pos: usize) -> Option<(usize, usize)> {
    let check_idx = if pos < bytes.len() && matches!(bytes[pos], b'(' | b')' | b'{' | b'}' | b'[' | b']') {
        pos
    } else if pos > 0 && matches!(bytes[pos - 1], b'(' | b')' | b'{' | b'}' | b'[' | b']') {
        pos - 1
    } else {
        return None;
    };
    let ch = bytes[check_idx];
    let (match_ch, forward) = match ch {
        b'(' => (b')', true),
        b'{' => (b'}', true),
        b'[' => (b']', true),
        b')' => (b'(', false),
        b'}' => (b'{', false),
        b']' => (b'[', false),
        _ => return None,
    };
    let mut depth = 0isize;
    if forward {
        for (i, &b) in bytes.iter().enumerate().skip(check_idx) {
            if b == ch {
                depth += 1;
            } else if b == match_ch {
                depth -= 1;
                if depth == 0 {
                    return Some((check_idx, i));
                }
            }
        }
    } else {
        for i in (0..=check_idx).rev() {
            let b = bytes[i];
            if b == ch {
                depth += 1;
            } else if b == match_ch {
                depth -= 1;
                if depth == 0 {
                    return Some((i, check_idx));
                }
            }
        }
    }
    None
}

/// Syntax-highlight a Stata REPL line using ANSI SGR codes while preserving every
/// character verbatim so cursor positions remain exact.
pub fn highlight_stata_line(line: &str, pos: usize) -> String {
    let bytes = line.as_bytes();
    let len = bytes.len();
    let mut out = String::with_capacity(len + 64);
    let bracket_pair = find_matching_bracket(bytes, pos);
    let is_bracket = |idx: usize| bracket_pair.is_some_and(|(a, b)| idx == a || idx == b);

    let first_non_ws = bytes.iter().position(|b| !b.is_ascii_whitespace());
    if let Some(start) = first_non_ws {
        if bytes[start] == b'*' {
            out.push_str(&line[..start]);
            out.push_str("\x1b[2;37m");
            out.push_str(&line[start..]);
            out.push_str("\x1b[0m");
            return out;
        }
    }

    let mut i = 0usize;
    let mut expect_cmd = true;
    let mut in_options = false;
    let mut paren_depth = 0usize;

    while i < len {
        let b = bytes[i];

        // Comments: // or /* ... */
        if b == b'/' && i + 1 < len && bytes[i + 1] == b'/' {
            out.push_str("\x1b[2;37m");
            out.push_str(&line[i..]);
            out.push_str("\x1b[0m");
            break;
        }
        if b == b'/' && i + 1 < len && bytes[i + 1] == b'*' {
            let end = line[i + 2..]
                .find("*/")
                .map(|off| i + 2 + off + 2)
                .unwrap_or(len);
            out.push_str("\x1b[2;37m");
            out.push_str(&line[i..end]);
            out.push_str("\x1b[0m");
            i = end;
            continue;
        }

        // Strings: "..."
        if b == b'"' {
            let mut end = i + 1;
            while end < len && bytes[end] != b'"' {
                end += 1;
            }
            if end < len {
                end += 1;
            }
            out.push_str("\x1b[32m");
            out.push_str(&line[i..end]);
            out.push_str("\x1b[0m");
            i = end;
            expect_cmd = false;
            continue;
        }

        // Local macro: `name'
        if b == b'`' {
            let mut end = i + 1;
            while end < len && bytes[end] != b'\'' {
                end += 1;
            }
            if end < len {
                end += 1;
            }
            out.push_str("\x1b[33m");
            out.push_str(&line[i..end]);
            out.push_str("\x1b[0m");
            i = end;
            expect_cmd = false;
            continue;
        }

        // Global macro: $name or ${name}
        if b == b'$' {
            let mut end = i + 1;
            if end < len && bytes[end] == b'{' {
                end += 1;
                while end < len && bytes[end] != b'}' {
                    end += 1;
                }
                if end < len {
                    end += 1;
                }
            } else {
                while end < len && (bytes[end].is_ascii_alphanumeric() || bytes[end] == b'_') {
                    end += 1;
                }
            }
            out.push_str("\x1b[33m");
            out.push_str(&line[i..end]);
            out.push_str("\x1b[0m");
            i = end;
            expect_cmd = false;
            continue;
        }

        // Whitespace
        if b.is_ascii_whitespace() {
            out.push(b as char);
            i += 1;
            continue;
        }

        // Punctuation / brackets
        if b == b'(' || b == b'{' || b == b'[' {
            if b == b'(' {
                paren_depth += 1;
            }
            if is_bracket(i) {
                out.push_str("\x1b[1;34;4m");
                out.push(b as char);
                out.push_str("\x1b[0m");
            } else {
                out.push(b as char);
            }
            if b == b'{' {
                expect_cmd = true;
            }
            i += 1;
            continue;
        }
        if b == b')' || b == b'}' || b == b']' {
            if b == b')' {
                paren_depth = paren_depth.saturating_sub(1);
            }
            if is_bracket(i) {
                out.push_str("\x1b[1;34;4m");
                out.push(b as char);
                out.push_str("\x1b[0m");
            } else {
                out.push(b as char);
            }
            i += 1;
            continue;
        }
        if b == b',' && paren_depth == 0 {
            in_options = true;
            out.push_str("\x1b[36m,\x1b[0m");
            i += 1;
            continue;
        }
        if b == b':' {
            out.push(':');
            i += 1;
            expect_cmd = true;
            continue;
        }

        // Numbers
        if b.is_ascii_digit()
            || (b == b'.' && i + 1 < len && bytes[i + 1].is_ascii_digit() && !expect_cmd)
        {
            let mut end = i + 1;
            while end < len && (bytes[end].is_ascii_alphanumeric() || bytes[end] == b'.') {
                end += 1;
            }
            out.push_str("\x1b[35m");
            out.push_str(&line[i..end]);
            out.push_str("\x1b[0m");
            i = end;
            expect_cmd = false;
            continue;
        }

        // Words (commands, dot-commands, keywords, options, identifiers)
        if b.is_ascii_alphabetic() || b == b'_' || (expect_cmd && b == b'.') {
            let mut end = i + 1;
            while end < len && (bytes[end].is_ascii_alphanumeric() || bytes[end] == b'_') {
                end += 1;
            }
            let word = &line[i..end];
            let lower = word.to_ascii_lowercase();
            if expect_cmd && word.starts_with('.') {
                out.push_str("\x1b[1;35m");
                out.push_str(word);
                out.push_str("\x1b[0m");
                expect_cmd = false;
            } else if expect_cmd {
                out.push_str("\x1b[1;36m");
                out.push_str(word);
                out.push_str("\x1b[0m");
                if !PREFIX_COMMANDS.contains(&lower.as_str()) {
                    expect_cmd = false;
                }
            } else if in_options {
                out.push_str("\x1b[36m");
                out.push_str(word);
                out.push_str("\x1b[0m");
            } else if KEYWORDS.contains(&lower.as_str()) {
                out.push_str("\x1b[1;34m");
                out.push_str(word);
                out.push_str("\x1b[0m");
            } else {
                out.push_str(word);
            }
            i = end;
            continue;
        }

        // Any other UTF-8 character
        let ch = line[i..].chars().next().unwrap();
        out.push(ch);
        i += ch.len_utf8();
        expect_cmd = false;
    }
    out
}

impl Highlighter for DodoHelper {
    fn highlight<'l>(&self, line: &'l str, pos: usize) -> Cow<'l, str> {
        if !self.color || line.is_empty() {
            return Cow::Borrowed(line);
        }
        Cow::Owned(highlight_stata_line(line, pos))
    }

    fn highlight_prompt<'b, 's: 'b, 'p: 'b>(
        &'s self,
        prompt: &'p str,
        _default: bool,
    ) -> Cow<'b, str> {
        if !self.color {
            return Cow::Borrowed(prompt);
        }
        Cow::Owned(format!("\x1b[1;32m{prompt}\x1b[0m"))
    }

    fn highlight_hint<'h>(&self, hint: &'h str) -> Cow<'h, str> {
        if !self.color {
            return Cow::Borrowed(hint);
        }
        Cow::Owned(format!("\x1b[2;37m{hint}\x1b[0m"))
    }

    fn highlight_char(&self, _line: &str, _pos: usize, _kind: CmdKind) -> bool {
        self.color
    }
}

#[derive(Default)]
struct MultilineState {
    brace_depth: usize,
    in_program: bool,
    in_input: bool,
    in_mata: bool,
    in_block_comment: bool,
    line_cont: bool,
}

impl MultilineState {
    fn reset(&mut self) {
        *self = Self::default();
    }

    fn is_continuation(&self) -> bool {
        self.brace_depth > 0
            || self.in_program
            || self.in_input
            || self.in_mata
            || self.in_block_comment
            || self.line_cont
    }

    fn prompt_tag(&self) -> &'static str {
        if self.in_mata {
            "mata> "
        } else if self.in_program {
            "prog> "
        } else if self.in_input {
            "data> "
        } else if self.in_block_comment {
            "cmnt> "
        } else {
            "....> "
        }
    }

    fn feed_line(&mut self, line: &str) {
        let trimmed = line.trim();
        let lower = trimmed.to_ascii_lowercase();

        // Full-line `*` comments cannot open braces, block comments, or continuations.
        // Skip only at the start of a logical line (not on a `///` continuation where `*` is multiplication).
        if !self.line_cont
            && !self.in_block_comment
            && !self.in_input
            && !self.in_mata
            && trimmed.starts_with('*')
        {
            return;
        }

        // Check `///` continuation outside block comments & input data
        if !self.in_block_comment && !self.in_input {
            let mut in_dq = false;
            let mut has_triple = false;
            let bytes = trimmed.as_bytes();
            let mut idx = 0;
            while idx < bytes.len() {
                if bytes[idx] == b'"' {
                    in_dq = !in_dq;
                } else if !in_dq
                    && idx + 2 < bytes.len()
                    && &bytes[idx..idx + 3] == b"///"
                {
                    has_triple = true;
                    break;
                } else if !in_dq
                    && idx + 1 < bytes.len()
                    && &bytes[idx..idx + 2] == b"//"
                    && (idx == 0 || bytes[idx - 1].is_ascii_whitespace())
                {
                    break;
                }
                idx += 1;
            }
            self.line_cont = has_triple;
        } else {
            self.line_cont = false;
        }

        let lower_nocomment = {
            let mut in_dq = false;
            let mut cut = lower.len();
            let bytes = lower.as_bytes();
            let mut idx = 0usize;
            while idx < bytes.len() {
                if bytes[idx] == b'"' {
                    in_dq = !in_dq;
                } else if !in_dq
                    && idx + 1 < bytes.len()
                    && &bytes[idx..idx + 2] == b"//"
                    && (idx == 0 || bytes[idx - 1].is_ascii_whitespace())
                {
                    cut = idx;
                    break;
                }
                idx += 1;
            }
            lower[..cut].trim()
        };

        if self.in_input {
            if lower_nocomment == "end" {
                self.in_input = false;
            }
            return;
        }
        if self.in_mata {
            if lower_nocomment == "end" || lower_nocomment == "end mata" {
                self.in_mata = false;
            }
            return;
        }
        if !self.in_block_comment {
            let is_prog_def = {
                let mut parts = lower_nocomment.split_whitespace();
                match (parts.next(), parts.next()) {
                    (Some("program" | "prog" | "progr" | "progra" | "pr"), Some(second)) => {
                        !matches!(second, "dir" | "drop" | "list" | "l")
                    }
                    _ => false,
                }
            };
            if is_prog_def {
                self.in_program = true;
            } else if lower_nocomment == "mata" || lower_nocomment == "mata:" {
                self.in_mata = true;
                return;
            } else if lower_nocomment == "input"
                || lower_nocomment.starts_with("input ")
                || lower_nocomment.starts_with("input,")
            {
                self.in_input = true;
                return;
            } else if self.in_program && lower_nocomment == "end" {
                self.in_program = false;
                return;
            }
        }

        // Scan braces and block comments ignoring strings and line comments
        let bytes = trimmed.as_bytes();
        let mut i = 0;
        let mut in_dq = false;
        while i < bytes.len() {
            if self.in_block_comment {
                if i + 1 < bytes.len() && &bytes[i..i + 2] == b"*/" {
                    self.in_block_comment = false;
                    i += 2;
                } else {
                    i += 1;
                }
                continue;
            }
            if bytes[i] == b'"' {
                in_dq = !in_dq;
                i += 1;
                continue;
            }
            if !in_dq {
                if i + 1 < bytes.len()
                    && &bytes[i..i + 2] == b"//"
                    && (i == 0 || bytes[i - 1].is_ascii_whitespace())
                {
                    break;
                }
                if i + 1 < bytes.len() && &bytes[i..i + 2] == b"/*" {
                    self.in_block_comment = true;
                    i += 2;
                    continue;
                }
                if bytes[i] == b'{' {
                    self.brace_depth += 1;
                } else if bytes[i] == b'}' {
                    self.brace_depth = self.brace_depth.saturating_sub(1);
                }
            }
            i += 1;
        }
    }
}

fn format_prompt(snap: &ReplSnapshot, state: &MultilineState, is_tty: bool) -> String {
    if state.is_continuation() {
        return state.prompt_tag().to_string();
    }
    if !is_tty {
        return "dodo> ".to_string();
    }
    let mut prompt = String::from("dodo");
    if snap.has_dataset {
        let dirty = if snap.data_changed { "*" } else { "" };
        if snap.current_frame != "default" {
            prompt.push_str(&format!(
                " [{}: {}x{}{dirty}]",
                snap.current_frame, snap.n_obs, snap.n_vars
            ));
        } else {
            prompt.push_str(&format!(" [{}x{}{dirty}]", snap.n_obs, snap.n_vars));
        }
    } else if snap.current_frame != "default" {
        prompt.push_str(&format!(" [{}]", snap.current_frame));
    }
    prompt.push_str("> ");
    prompt
}

fn handle_dot_command(
    trimmed: &str,
    interp: &mut Interpreter,
    opts: &mut ReplOptions,
    helper_color: &mut bool,
) -> bool {
    let mut parts = trimmed.splitn(2, char::is_whitespace);
    let cmd = parts.next().unwrap_or("").to_ascii_lowercase();
    let arg = parts.next().unwrap_or("").trim();

    match cmd.as_str() {
        ".quit" | ".exit" => return true,
        ".help" => {
            println!("REPL dot-commands:");
            for (name, desc) in DOT_COMMANDS {
                println!("  {name:<12} {desc}");
            }
            println!();
            println!("Shortcuts:");
            println!("  Tab          Context-aware completion (commands, vars, macros, r()/e(), files, options)");
            println!("  Up / Down    History navigation");
            println!("  Right / End  Accept inline history hint");
            println!("  Ctrl-R       Reverse incremental history search");
            println!("  Ctrl-C       Cancel current line or multiline block");
            println!("  Ctrl-D       Exit REPL");
        }
        ".vars" => {
            let snap = interp.repl_snapshot();
            if !snap.has_dataset || snap.vars.is_empty() {
                println!("(no variables in memory)");
                return false;
            }
            let filter = arg.to_ascii_lowercase();
            let shown: Vec<_> = snap
                .vars
                .iter()
                .filter(|v| filter.is_empty() || v.name.to_ascii_lowercase().contains(&filter))
                .collect();
            if shown.is_empty() {
                println!("(no variables matched '{arg}')");
                return false;
            }
            println!("{:<20} {:<8} {:<12} Label", "Variable", "Type", "Format");
            println!("{}", "-".repeat(64));
            for v in &shown {
                println!("{:<20} {:<8} {:<12} {}", v.name, v.storage_type, v.format, v.label);
            }
            println!("({} of {} variables shown; {} obs)", shown.len(), snap.n_vars, snap.n_obs);
        }
        ".frames" => {
            let snap = interp.repl_snapshot();
            println!("{:<2} {:<20} {:>10} {:>8}", "", "Frame", "Obs", "Vars");
            println!("{}", "-".repeat(44));
            for f in snap.frames {
                let mark = if f.active { "*" } else { " " };
                println!("{:<2} {:<20} {:>10} {:>8}", mark, f.name, f.n_obs, f.n_vars);
            }
        }
        ".macros" => {
            let snap = interp.repl_snapshot();
            println!("Locals ({}):", snap.locals.len());
            for (k, v) in &snap.locals {
                println!("  `{k}' = {v}");
            }
            println!("Globals ({}):", snap.globals.len());
            for (k, v) in &snap.globals {
                println!("  ${k} = {v}");
            }
        }
        ".scalars" => {
            let snap = interp.repl_snapshot();
            if snap.scalars.is_empty() {
                println!("(no scalars defined)");
            } else {
                for (k, v) in snap.scalars {
                    println!("  {k:<20} = {v}");
                }
            }
        }
        ".matrices" => {
            let snap = interp.repl_snapshot();
            if snap.matrices.is_empty() {
                println!("(no matrices defined)");
            } else {
                for (k, r, c) in snap.matrices {
                    println!("  {k:<20} [{r} x {c}]");
                }
            }
        }
        ".programs" => {
            let snap = interp.repl_snapshot();
            if snap.programs.is_empty() {
                println!("(no user-defined or loaded ado programs)");
            } else {
                for p in snap.programs {
                    println!("  {p}");
                }
            }
        }
        ".results" => {
            let snap = interp.repl_snapshot();
            let show = |label: &str, items: &[(String, String)]| {
                println!("{label} ({}):", items.len());
                for (k, v) in items {
                    println!("  {k:<20} = {v}");
                }
            };
            show("r()", &snap.r_scalars);
            show("e()", &snap.e_scalars);
            show("s()", &snap.s_scalars);
        }
        ".status" => {
            let snap = interp.repl_snapshot();
            println!("Dodo v{} (Stata {} mode)", env!("CARGO_PKG_VERSION"), snap.stata_version);
            println!("  cwd:       {}", snap.cwd.display());
            println!("  sandbox:   {}", if snap.sandbox { "on" } else { "off" });
            println!("  frame:     {}", snap.current_frame);
            if snap.has_dataset {
                println!(
                    "  dataset:   {} obs x {} vars{}",
                    snap.n_obs,
                    snap.n_vars,
                    if snap.data_changed { " (modified)" } else { "" }
                );
            } else {
                println!("  dataset:   (none)");
            }
            if snap.panel_var.is_some() || snap.time_var.is_some() {
                println!(
                    "  xtset:     panel={} time={}",
                    snap.panel_var.as_deref().unwrap_or("-"),
                    snap.time_var.as_deref().unwrap_or("-")
                );
            }
            println!("  last _rc:  {}", snap.last_rc);
            println!("  adopath:   {} dir(s)", snap.adopath_count);
            println!("  limits:    max_obs={}, max_loop_iters={}", snap.max_obs, snap.max_loop_iters);
            println!(
                "  logs:      {} open, cmdlog {}",
                snap.open_logs_count,
                if snap.cmdlog_open { "on" } else { "off" }
            );
            println!(
                "  display:   color={}, timing={}",
                if opts.color { "on" } else { "off" },
                if opts.timing { "on" } else { "off" }
            );
        }
        ".run" => {
            if arg.is_empty() {
                eprintln!("Usage: .run <file.do>");
                return false;
            }
            let t0 = Instant::now();
            if let Err(err) = interp.run_repl_do(arg) {
                interp.log_error(&err);
                print_repl_error(&err, opts.color);
            } else if opts.timing {
                print_timing(t0.elapsed().as_secs_f64(), opts.color);
            }
        }
        ".timing" => match arg.to_ascii_lowercase().as_str() {
            "on" | "1" | "true" => {
                opts.timing = true;
                println!("timing on");
            }
            "off" | "0" | "false" => {
                opts.timing = false;
                println!("timing off");
            }
            "" => {
                opts.timing = !opts.timing;
                println!("timing {}", if opts.timing { "on" } else { "off" });
            }
            _ => eprintln!("Usage: .timing [on|off]"),
        },
        ".color" => match arg.to_ascii_lowercase().as_str() {
            "on" | "1" | "true" => {
                opts.color = true;
                *helper_color = true;
                println!("color on");
            }
            "off" | "0" | "false" => {
                opts.color = false;
                *helper_color = false;
                println!("color off");
            }
            "" => {
                opts.color = !opts.color;
                *helper_color = opts.color;
                println!("color {}", if opts.color { "on" } else { "off" });
            }
            _ => eprintln!("Usage: .color [on|off]"),
        },
        other => {
            eprintln!("Unknown REPL command '{other}'. Type .help for available dot-commands.");
        }
    }
    false
}

fn print_repl_error(err: &str, color: bool) {
    let rc = error_to_rc(err);
    let msg = strip_rc(err);
    if color {
        eprintln!("\x1b[1;31mError\x1b[0m \x1b[2m(r({rc}))\x1b[0m: {msg}");
    } else {
        eprintln!("Error (r({rc})): {msg}");
    }
}

fn print_timing(secs: f64, color: bool) {
    let label = if secs < 1.0 {
        format!("({:.1} ms)", secs * 1000.0)
    } else {
        format!("({secs:.3} s)")
    };
    if color {
        println!("\x1b[2m{label}\x1b[0m");
    } else {
        println!("{label}");
    }
}

fn print_banner(version: f64, color: bool, project_label: Option<&str>) {
    let banner = format!(
        r#"  ____   ___  ____   ___
 |  _ \ / _ \|  _ \ / _ \
 | | | | | | | | | | | | |
 | |_| | |_| | |_| | |_| |
 |____/ \___/|____/ \___/   v{} (Stata {} mode)"#,
        env!("CARGO_PKG_VERSION"),
        version
    );
    if color {
        println!("\x1b[1;36m{banner}\x1b[0m");
    } else {
        println!("{banner}");
    }
    println!();
    println!("  Open-source Stata-compatible runtime — EXPERIMENTAL");
    println!("  https://github.com/b-rodrigues/dodo");
    if let Some(proj) = project_label {
        println!("  Project: {proj}");
    }
    println!();
    println!("  Distributed under the EUPL-1.2 license WITHOUT ANY WARRANTY.");
    println!("  Not affiliated with StataCorp LLC. Verify critical results independently.");
    println!("  Type `.help` for REPL commands & shortcuts, `exit` or Ctrl-D to quit.");
    println!();
}

pub fn run_repl(interp: &mut Interpreter, mut opts: ReplOptions) -> Result<(), String> {
    let is_tty = io::stdin().is_terminal();
    let initial_snap = interp.repl_snapshot();
    if !opts.no_banner {
        print_banner(
            initial_snap.stata_version,
            opts.color,
            opts.project_label.as_deref(),
        );
    }

    // Automatically execute profile.do if present (matching Stata interactive startup)
    if let Some(profile_path) = interp.find_profile_do() {
        if !opts.no_banner {
            println!("running {}", profile_path.display());
        }
        if let Err(err) = interp.run_profile_path(&profile_path) {
            interp.log_error(&err);
            print_repl_error(&err, opts.color);
        }
    }

    // Run optional startup snippet (-e) before entering the prompt
    if let Some(snippet) = opts.initial_snippet.take() {
        let t0 = Instant::now();
        match interp.exec_snippet(&snippet) {
            Ok(true) => return Ok(()),
            Ok(false) => {
                if opts.timing {
                    print_timing(t0.elapsed().as_secs_f64(), opts.color);
                }
            }
            Err(err) => {
                interp.log_error(&err);
                print_repl_error(&err, opts.color);
            }
        }
    }

    let snapshot = Arc::new(RwLock::new(interp.repl_snapshot()));
    let hist_path = opts.history_path.clone().or_else(default_history_path);

    let mut rl_opt = if is_tty {
        let config = Config::builder()
            .completion_type(CompletionType::List)
            .max_history_size(5000)
            .map_err(|e| format!("readline config error: {e}"))?
            .auto_add_history(false)
            .history_ignore_dups(true)
            .map_err(|e| format!("readline config error: {e}"))?
            .build();
        let mut ed: Editor<DodoHelper, _> =
            Editor::with_config(config).map_err(|e| format!("readline init error: {e}"))?;
        ed.set_helper(Some(DodoHelper::new(Arc::clone(&snapshot), opts.color)));
        if let Some(ref hp) = hist_path {
            let _ = ed.load_history(hp);
        }
        Some(ed)
    } else {
        None
    };

    let stdin = io::stdin();
    let mut stdout = io::stdout();
    let mut buffer = String::new();
    let mut ml_state = MultilineState::default();

    loop {
        let snap_now = snapshot.read().map(|g| g.clone()).unwrap_or_default();
        let prompt = format_prompt(&snap_now, &ml_state, is_tty);

        let line_opt: Option<String> = if let Some(ref mut rl) = rl_opt {
            match rl.readline(&prompt) {
                Ok(l) => {
                    if !l.trim().is_empty() {
                        let _ = rl.add_history_entry(l.as_str());
                    }
                    Some(format!("{l}\n"))
                }
                Err(ReadlineError::Interrupted) => {
                    buffer.clear();
                    ml_state.reset();
                    println!("^C");
                    continue;
                }
                Err(ReadlineError::Eof) => None,
                Err(err) => return Err(format!("readline error: {err}")),
            }
        } else {
            print!("{prompt}");
            let _ = stdout.flush();
            let mut line = String::new();
            let bytes = stdin
                .lock()
                .read_line(&mut line)
                .map_err(|e| format!("stdin error: {e}"))?;
            if bytes == 0 { None } else { Some(line) }
        };

        let Some(line) = line_opt else {
            if !buffer.trim().is_empty() {
                if let Err(err) = interp.exec_snippet(&buffer) {
                    interp.log_error(&err);
                    print_repl_error(&err, opts.color);
                }
            }
            break;
        };

        let trimmed = line.trim();
        if buffer.is_empty()
            && (trimmed.eq_ignore_ascii_case("quit") || trimmed.eq_ignore_ascii_case("exit"))
        {
            break;
        }
        if trimmed.is_empty() && buffer.is_empty() {
            continue;
        }
        if buffer.is_empty() && trimmed.starts_with('.') {
            let mut helper_color = opts.color;
            let should_quit = handle_dot_command(trimmed, interp, &mut opts, &mut helper_color);
            if let Some(ref mut rl) = rl_opt {
                if let Some(h) = rl.helper_mut() {
                    h.color = helper_color;
                }
            }
            if should_quit {
                break;
            }
            if let Ok(mut g) = snapshot.write() {
                *g = interp.repl_snapshot();
            }
            continue;
        }

        ml_state.feed_line(&line);
        buffer.push_str(&line);

        if !ml_state.is_continuation() {
            let t0 = Instant::now();
            match interp.exec_snippet(&buffer) {
                Ok(true) => break,
                Ok(false) => {
                    if opts.timing {
                        print_timing(t0.elapsed().as_secs_f64(), opts.color);
                    }
                }
                Err(err) => {
                    interp.log_error(&err);
                    print_repl_error(&err, opts.color);
                }
            }
            buffer.clear();
            ml_state.reset();
            if let Ok(mut g) = snapshot.write() {
                *g = interp.repl_snapshot();
            }
        }
    }

    if let (Some(ref mut rl), Some(ref hp)) = (&mut rl_opt, &hist_path) {
        if let Some(parent) = hp.parent() {
            let _ = fs::create_dir_all(parent);
        }
        let _ = rl.save_history(hp);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::interpreter::ReplVarInfo;

    fn sample_snapshot() -> ReplSnapshot {
        ReplSnapshot {
            cwd: PathBuf::from("."),
            sandbox: false,
            workdir: PathBuf::from("."),
            stata_version: 19.0,
            current_frame: "default".to_string(),
            has_dataset: true,
            n_obs: 74,
            n_vars: 3,
            data_changed: false,
            last_rc: 0,
            vars: vec![
                ReplVarInfo {
                    name: "price".to_string(),
                    storage_type: "int".to_string(),
                    format: "%8.0gc".to_string(),
                    label: "Price".to_string(),
                },
                ReplVarInfo {
                    name: "mpg".to_string(),
                    storage_type: "int".to_string(),
                    format: "%8.0g".to_string(),
                    label: "Mileage".to_string(),
                },
                ReplVarInfo {
                    name: "foreign".to_string(),
                    storage_type: "byte".to_string(),
                    format: "%8.0g".to_string(),
                    label: "Car origin".to_string(),
                },
            ],
            frames: Vec::new(),
            value_labels: vec!["origin".to_string()],
            locals: vec![("controls".to_string(), "mpg foreign".to_string())],
            globals: vec![("DATA_DIR".to_string(), "data".to_string())],
            scalars: vec![("alpha".to_string(), "0.05".to_string())],
            matrices: vec![("Beta".to_string(), 1, 3)],
            programs: vec!["mycmd".to_string()],
            r_names: vec!["mean".to_string(), "sd".to_string()],
            e_names: vec!["b".to_string(), "V".to_string(), "r2".to_string()],
            s_names: vec!["msg".to_string()],
            ..Default::default()
        }
    }

    #[test]
    fn completes_commands_vars_macros_results_and_options() {
        let snap = sample_snapshot();

        // Command position
        let (start, pairs) = compute_completions("reg", 3, &snap);
        assert_eq!(start, 0);
        assert!(pairs.iter().any(|p| p.replacement == "regress"));

        // User program in command position
        let (_, pairs) = compute_completions("myc", 3, &snap);
        assert!(pairs.iter().any(|p| p.replacement == "mycmd"));

        // Command after prefix
        let (_, pairs) = compute_completions("quietly sum", 11, &snap);
        assert!(pairs.iter().any(|p| p.replacement == "summarize"));

        // Dot command
        let (_, pairs) = compute_completions(".va", 3, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, ".vars");

        // Variable completion
        let (_, pairs) = compute_completions("regress pr", 10, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "price");

        // Factor variable completion
        let (_, pairs) = compute_completions("regress price i.for", 19, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "foreign");

        // Local macro completion
        let (_, pairs) = compute_completions("di `con", 7, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "controls'");

        // Global macro completion
        let (_, pairs) = compute_completions("di $DA", 6, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "DATA_DIR");

        // e() completion
        let (_, pairs) = compute_completions("di e(r", 6, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "r2)");

        // Option completion after comma
        let (_, pairs) = compute_completions("summarize price, det", 20, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "detail");

        // Subcommand completion
        let (_, pairs) = compute_completions("estat vi", 8, &snap);
        assert_eq!(pairs.len(), 1);
        assert_eq!(pairs[0].replacement, "vif");

        // duplicates subcommands match Stata 19 (no invalid `browse`)
        let (_, dup_pairs) = compute_completions("duplicates ", 11, &snap);
        let dup_names: Vec<&str> = dup_pairs.iter().map(|p| p.replacement.as_str()).collect();
        assert_eq!(dup_names, vec!["drop", "examples", "list", "report", "tag"]);
    }

    #[test]
    fn highlighter_preserves_original_text() {
        let samples = [
            r#"regress price mpg i.foreign if mpg > 20, vce(robust) // comment"#,
            r#"display "`controls'" $DATA_DIR"#,
            r#"* full line comment"#,
            r#".vars price"#,
        ];
        let strip_ansi = |s: &str| {
            let mut out = String::new();
            let mut chars = s.chars().peekable();
            while let Some(c) = chars.next() {
                if c == '\x1b' {
                    for nc in chars.by_ref() {
                        if nc == 'm' {
                            break;
                        }
                    }
                } else {
                    out.push(c);
                }
            }
            out
        };
        for sample in samples {
            let hi = highlight_stata_line(sample, sample.len());
            assert_eq!(strip_ansi(&hi), sample);
        }
    }

    #[test]
    fn multiline_state_handles_continuations_mata_program_input_and_braces() {
        let mut st = MultilineState::default();
        st.feed_line("summarize price ///");
        assert!(st.is_continuation());
        st.feed_line("  , detail");
        assert!(!st.is_continuation());

        st.feed_line("mata");
        assert!(st.is_continuation());
        assert_eq!(st.prompt_tag(), "mata> ");
        st.feed_line("x = 1 + 2");
        assert!(st.is_continuation());
        st.feed_line("end");
        assert!(!st.is_continuation());

        st.feed_line("foreach v of varlist a b {");
        assert!(st.is_continuation());
        st.feed_line(r#"  display "{not a brace""#);
        assert!(st.is_continuation());
        st.feed_line("}");
        assert!(!st.is_continuation());

        st.feed_line("input, automatic");
        assert!(st.is_continuation());
        assert_eq!(st.prompt_tag(), "data> ");
        st.feed_line("end");
        assert!(!st.is_continuation());

        st.feed_line("copy https://example.com/a.dta . ///");
        assert!(st.is_continuation());
        st.feed_line("  , replace");
        assert!(!st.is_continuation());

        st.feed_line("mata:");
        assert!(st.is_continuation());
        st.feed_line("end // leave mata");
        assert!(!st.is_continuation());

        st.feed_line("program myprog");
        assert!(st.is_continuation());
        st.feed_line("end // end myprog");
        assert!(!st.is_continuation());

        st.feed_line("program dir");
        assert!(!st.is_continuation());

        st.feed_line("* note {");
        assert!(!st.is_continuation());

        st.feed_line("* /* comment opener in star comment");
        assert!(!st.is_continuation());

        st.feed_line("gen y = a ///");
        assert!(st.is_continuation());
        st.feed_line("    * b ///");
        assert!(st.is_continuation());
        st.feed_line("    + c");
        assert!(!st.is_continuation());

        st.feed_line("if a ///");
        assert!(st.is_continuation());
        st.feed_line("    * b > 0 {");
        assert!(st.is_continuation());
        st.feed_line("}");
        assert!(!st.is_continuation());
    }
}
