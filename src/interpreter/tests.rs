use super::*;

#[test]
fn xtreg_nouitest_suppresses_panel_effect_statistics() {
    let dir = std::env::temp_dir().join(format!("dodo_xtreg_nouitest_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 24
generate id = ceil(_n/4)
generate county = mod(id, 3)
generate x = sin(_n)
generate y = id + 2*x + cos(_n)
xtset id
xtreg y x, fe nouitest
assert missing(e(sigma_u))
assert missing(e(rho))
assert missing(e(F_f))
xtreg y x, fe absorb(county) nouitest
assert missing(e(sigma_u))
assert missing(e(rho))
assert missing(e(F_f))
assert !missing(e(sigma_e))
xtreg y x, fe absorb(county) nosigmau
assert missing(e(sigma_u))
xtreg y x, fe absorb(county)
assert !missing(e(sigma_u))
assert !missing(e(F_f))
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}


#[test]
fn gui_noop_graph_combine_preserves_exported_graphs_and_names() {
    let dir = std::env::temp_dir().join(format!("dodo_gui_noop_gc_export_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: true,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: true,
        sandbox: false,
        max_obs: 100_000,
        max_loop_iters: 100_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: true,
    });
    interp.exec_snippet(r#"
clear
set obs 10
generate x = _n
generate y = _n^2
scatter y x, name(g1, replace)
scatter x x, name(g2, replace)
graph export "single.svg", replace
graph combine g1 g2, xsize(8) ysize(5) name(c1, replace)
graph export "combined.svg", replace
"#).unwrap();
    let single = fs::read_to_string(dir.join("single.svg")).unwrap();
    let combined = fs::read_to_string(dir.join("combined.svg")).unwrap();
    assert_ne!(single, combined);
    assert!(combined.starts_with("<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 800 500\""));
    assert!(interp.named_graphs.contains_key("c1"));
    let err = interp.exec_snippet("graph combine g1 g2, name(g1)").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 110, "unexpected error: {err}");

    fs::remove_dir_all(&dir).ok();
}


#[test]
fn parses_nested_if_else() {
    let lines = prepare_lines(
        r#"
if c(username) == "a" {
display "a"
}
else if c(username) == "b" {
display "b"
}
else {
display "c"
}
"#,
    );
    let mut index = 0;
    let statements = parse_statements(&lines, &mut index, false, 0).unwrap();
    assert_eq!(statements.len(), 1);
    assert!(matches!(statements[0], Stmt::If { .. }));
}

#[test]
fn strips_comments_and_continuations() {
    let lines = prepare_lines(
        r#"
* comment
display "hello" // trailing
display "one" ///
"two"
"#,
    );
    // Star comments are preserved as statements so `#review` records them, matching Stata 19.
    assert_eq!(lines.len(), 3);
    assert_eq!(lines[0], "* comment");
    assert_eq!(lines[1], "display \"hello\"");
    assert_eq!(
        lines[2].split_whitespace().collect::<Vec<_>>(),
        vec!["display", "\"one\"", "\"two\""]
    );
}

#[test]
fn preserves_urls_block_comments_in_strings_and_star_continuations() {
    let lines = prepare_lines(
        r#"
cd http://x.org
use "https://example.org/a/*b" // trailing
display "/* not a comment */"
* comment ///
display "must not run"
display "ok"
"#,
    );
    assert_eq!(
        lines,
        vec![
            "cd http://x.org",
            "use \"https://example.org/a/*b\"",
            "display \"/* not a comment */\"",
            "display \"ok\""
        ]
    );
}

#[test]
fn expands_macros_without_prefix_clobbering_or_local_leakage() {
    let target = temp_dir("macros");
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.globals.insert("d".to_string(), "x".to_string());
    interpreter.globals.insert("data".to_string(), "dataset".to_string());
    interpreter.globals.insert("name".to_string(), "global".to_string());
    interpreter.locals.insert("name".to_string(), "local".to_string());
    assert_eq!(interpreter.expand_macros("$data"), "dataset");
    assert_eq!(interpreter.expand_macros("${data}"), "dataset");
    assert_eq!(interpreter.expand_macros("$name"), "global");
    assert_eq!(interpreter.expand_macros("`name'"), "local");
    assert_eq!(interpreter.expand_macros("x$undefined y"), "x y");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn rejects_else_on_the_same_line_as_closing_brace() {
    let lines = prepare_lines(
        "if 1 == 1 {\ndisplay \"a\"\n} else {\ndisplay \"b\"\n}\n",
    );
    let mut index = 0;
    let error = parse_statements(&lines, &mut index, false, 0).unwrap_err();
    assert!(error.contains("else"), "{error}");
}

#[test]
fn run_preserves_globals_and_reports_unknown_variables() {
    let target = temp_dir("run-globals");
    fs::write(
        target.join("child.do"),
        "global seen \"$parent\"\nglobal child_value yes\n",
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.globals.insert("parent".to_string(), "from_parent".to_string());
    interpreter
        .exec_command("run \"child.do\"", true)
        .unwrap();
    assert_eq!(
        interpreter.globals.get("seen").map(String::as_str),
        Some("from_parent")
    );
    assert_eq!(
        interpreter.globals.get("child_value").map(String::as_str),
        Some("yes")
    );
    assert!(interpreter.exec_command("summarize nosuchvar", true).is_err());
    assert!(interpreter.exec_command("tab nosuchvar", true).is_err());
    fs::remove_dir_all(&target).ok();
}

#[test]
fn set_obs_changes_row_count_and_unsupported_options_error() {
    let target = temp_dir("set-obs");
    let mut interpreter = classroom_interpreter(target.clone());
    let before = interpreter.dataset.as_ref().unwrap().row_count();
    interpreter
        .exec_command(&format!("set obs {}", before + 2), true)
        .unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    assert_eq!(dataset.row_count(), before + 2);
    assert_eq!(dataset.rows[before][0], Cell::Missing);
    assert!(interpreter.exec_command("set obs 1", true).is_err());
    assert!(interpreter
        .exec_command("summarize hwage, format", true)
        .is_ok());
    assert!(interpreter
        .exec_command("tabulate female, row", true)
        .is_err());
    fs::remove_dir_all(&target).ok();
}

#[test]
fn foreach_iterates_in_lists_varlists_locals_and_numlists() {
    let target = temp_dir("foreach");
    let script = target.join("foreach.do");
    fs::write(
        &script,
        r#"
local vars hwage schooling age
gen loops = 0
foreach v in `vars' {
replace loops = loops + 1 if _n == 1
}
gen nums = 0
foreach i of numlist 1/4 {
replace nums = nums + 1 if _n == 1
}
gen varlist_count = 0
foreach v of varlist hwage schooling {
replace varlist_count = varlist_count + 1 if _n == 1
}
"#,
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.run_file(&script).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    for (name, expected) in [("loops", 3.0), ("nums", 4.0), ("varlist_count", 2.0)] {
        let column = dataset.column_index(name).unwrap();
        assert_eq!(dataset.rows[0][column], Cell::Number(expected));
    }
    fs::remove_dir_all(&target).ok();
}

#[test]
fn bysort_and_egen_support_grouped_operations() {
    let target = temp_dir("bysort");
    let script = target.join("bysort.do");
    fs::write(
        &script,
        r#"
local vars hwage schooling age
gen loops = 0
foreach v in `vars' {
replace loops = loops + 1 if _n == 1
}
bysort province: gen psize = _N
bysort province (id): gen pidx = _n
bysort province (id): gen first_id = id[1]
bysort province (id): gen last_id = id[_N]
egen double prov_mean = mean(hwage), by(province)
bysort province: egen double prov_max = max(hwage)
egen byte tag_prov = tag(province)
egen grp = group(province)
egen rowmiss_count = rowmiss(hwage age)
"#,
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.run_file(&script).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let province = dataset.column_index("province").unwrap();
    let id = dataset.column_index("id").unwrap();
    let hwage = dataset.column_index("hwage").unwrap();
    let age = dataset.column_index("age").unwrap();
    let psize = dataset.column_index("psize").unwrap();
    let pidx = dataset.column_index("pidx").unwrap();
    let first_id = dataset.column_index("first_id").unwrap();
    let last_id = dataset.column_index("last_id").unwrap();
    let prov_mean = dataset.column_index("prov_mean").unwrap();
    let prov_max = dataset.column_index("prov_max").unwrap();
    let tag_prov = dataset.column_index("tag_prov").unwrap();
    let grp = dataset.column_index("grp").unwrap();
    let rowmiss_count = dataset.column_index("rowmiss_count").unwrap();
    let loops = dataset.column_index("loops").unwrap();
    assert!(dataset.rows.iter().any(|row| row[loops] == Cell::Number(3.0)));

    #[derive(Default)]
    struct ProvinceStats {
        count: usize,
        nonmissing: usize,
        sum: f64,
        max: f64,
        tags: usize,
        group_id: i64,
        min_id: i64,
        max_id: i64,
    }
    let mut seen: HashMap<String, ProvinceStats> = HashMap::new();
    for row in &dataset.rows {
        let key = format!("{:?}", row[province]);
        let entry = seen.entry(key).or_insert_with(|| ProvinceStats {
            max: f64::MIN,
            min_id: i64::MAX,
            max_id: i64::MIN,
            ..ProvinceStats::default()
        });
        entry.count += 1;
        if let Cell::Number(value) = row[hwage] {
            entry.nonmissing += 1;
            entry.sum += value;
            entry.max = entry.max.max(value);
        }
        if row[tag_prov] == Cell::Number(1.0) {
            entry.tags += 1;
        }
        entry.group_id = row[grp].as_number().unwrap() as i64;
        let id_value = row[id].as_number().unwrap() as i64;
        entry.min_id = entry.min_id.min(id_value);
        entry.max_id = entry.max_id.max(id_value);
        let expected_missing = usize::from(row[hwage].is_missing())
            + usize::from(row[age].is_missing());
        assert_eq!(row[rowmiss_count], Cell::Number(expected_missing as f64));
    }
    let mut group_ids = std::collections::HashSet::new();
    for row in &dataset.rows {
        let key = format!("{:?}", row[province]);
        let stats = &seen[&key];
        assert_eq!(row[psize], Cell::Number(stats.count as f64));
        assert_eq!(stats.tags, 1);
        let expected_mean = if stats.nonmissing == 0 {
            f64::NAN
        } else {
            stats.sum / stats.nonmissing as f64
        };
        let actual_mean = row[prov_mean].as_number().unwrap();
        if stats.nonmissing == 0 {
            assert!(row[prov_mean].is_missing());
        } else {
            assert!((actual_mean - expected_mean).abs() < 1e-6);
        }
        assert!((row[prov_max].as_number().unwrap() - stats.max).abs() < 1e-6);
        assert_eq!(row[grp], Cell::Number(stats.group_id as f64));
        group_ids.insert(stats.group_id);
        let position = row[pidx].as_number().unwrap() as i64;
        assert!(position >= 1 && position <= stats.count as i64);
        assert_eq!(row[first_id].as_number().unwrap() as i64, stats.min_id);
        assert_eq!(row[last_id].as_number().unwrap() as i64, stats.max_id);
    }
    assert_eq!(group_ids.len(), seen.len());
    assert_eq!(
        group_ids.iter().copied().collect::<std::collections::HashSet<_>>(),
        (1..=seen.len() as i64).collect::<std::collections::HashSet<_>>()
    );
    fs::remove_dir_all(&target).ok();
}

#[test]
fn loop_break_and_continue_work() {
    let target = temp_dir("loop-flow");
    let script = target.join("flow.do");
    fs::write(
        &script,
        "gen counter = 0\nforeach i of numlist 1/5 {\n    if `i' == 2 {\n        continue\n    }\n    if `i' == 4 {\n        break\n    }\n    replace counter = counter + 1 if _n == 1\n}\n",
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.run_file(&script).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("counter").unwrap();
    assert_eq!(dataset.rows[0][column], Cell::Number(2.0));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn forvalues_and_grouped_summaries_run() {
    let target = temp_dir("forvalues");
    let script = target.join("forvalues.do");
    fs::write(
        &script,
        r#"
gen total = 0
forvalues i = 1/4 {
replace total = total + `i' if _n == 1
}
forval j = 2/2 {
replace total = total + `j' if _n == 1
}
bysort province: summarize hwage if _n == 1
bysort female: tabulate urban
"#,
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.run_file(&script).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let total = dataset.column_index("total").unwrap();
    assert!(dataset.rows.iter().any(|row| row[total] == Cell::Number(12.0)));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn rename_assert_and_preserve_restore_work() {
    let target = temp_dir("rename-preserve");
    let script = target.join("script.do");
    fs::write(
        &script,
        r#"
rename hwage wage
rename (province age) (prov age2)
assert _N == 8000
preserve
drop if urban == 0
assert _N < 8000
restore
assert _N == 8000
rename wage, upper
global ok yes
"#,
    )
    .unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.run_file(&script).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    assert!(dataset.variable_index("wage").is_none());
    assert!(dataset.variable_index("WAGE").is_some());
    assert!(dataset.variable_index("prov").is_some());
    assert!(dataset.variable_index("age2").is_some());
    assert_eq!(dataset.row_count(), 8000);
    assert_eq!(
        interpreter.globals.get("ok").map(String::as_str),
        Some("yes")
    );
    assert!(interpreter.exec_command("assert _N == 1", true).is_err());
    fs::remove_dir_all(&target).ok();
}

#[test]
fn recursive_do_file_fails_with_nesting_error() {
    let target = temp_dir("recursion");
    fs::write(target.join("rec.do"), "do \"rec.do\"\n").unwrap();
    let mut interpreter = Interpreter::new(RunOptions {
        workdir: target.clone(),
        ignore_cd: true,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 10_000_000,
        max_loop_iters: 1_000_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    let error = interpreter
        .run_file(&target.join("rec.do"))
        .unwrap_err();
    assert!(error.contains("nesting limit"), "{error}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn parses_generate_expression_and_condition() {
    let (type_name, name, expression, qualifiers) =
        parse_assignment("byte finished_hs = schooling >= 12 if !missing(schooling)").unwrap();
    assert_eq!(type_name.as_deref(), Some("byte"));
    assert_eq!(name, "finished_hs");
    assert_eq!(expression, "schooling >= 12");
    assert_eq!(qualifiers.condition.as_deref(), Some("!missing(schooling)"));
}

#[test]
fn runs_intro_cleaning_script_and_preserves_cleaning_rules() {
    let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("corpus/projects/intro-to-stata/files");
    let target = std::env::temp_dir().join(format!(
        "dodo-run-intro-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    copy_dir(&source, &target).unwrap();

    let input = Dataset::from_dta(&target.join("data/simulated/wage_survey_raw.dta")).unwrap();
    let mut interpreter = Interpreter::new(RunOptions {
        workdir: target.clone(),
        ignore_cd: true,
        username: "adefebriady".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 10_000_000,
        max_loop_iters: 1_000_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    interpreter
        .run_file(&target.join("code/02_cleaning_missings.do"))
        .unwrap();

    let output = Dataset::from_dta(&target.join("data/simulated/wage_survey_clean.dta")).unwrap();
    assert_eq!(output.variables.len(), 10);
    assert!(output.variable_index("lhwage").is_none());
    assert_eq!(output.row_count(), input.row_count());
    assert_eq!(output.value_labels.len(), input.value_labels.len());
    assert_eq!(output.variables[0].label, input.variables[0].label);

    let input_col = input.column_index("hwage").unwrap();
    let output_col = output.column_index("hwage").unwrap();
    let mut expected_missing = 0usize;
    for (input_row, output_row) in input.rows.iter().zip(&output.rows) {
        let should_be_missing = match &input_row[input_col] {
            Cell::Missing | Cell::ExtendedMissing(_) => true,
            Cell::Number(value) => *value > 1_000_000.0 || *value <= 100.0,
            Cell::String(_) => false,
        };
        if should_be_missing {
            expected_missing += 1;
            assert_eq!(output_row[output_col], Cell::Missing);
        } else {
            assert_eq!(output_row[output_col], input_row[input_col]);
        }
    }
    assert!(expected_missing > 0);

    fs::remove_dir_all(&target).ok();
}

#[test]
fn svy_total_stores_survey_weight_variable() {
    let dir = std::env::temp_dir().join(format!("dodo_svy_total_wvar_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 40
generate psu = ceil(_n/4)
generate w = 1 + mod(_n, 5)
generate y = _n
svyset psu [pweight = w]
svy: total y
assert "`e(wvar)'" == "w"
assert "`e(wtype)'" == "pweight"
assert "`e(wexp)'" == "= w"
assert abs(e(b)[1,1] - 2460) < 1e-10

rename w survey_weight
svyset psu [pweight=survey_weight]
svy, subpop(if y <= 20): total y
assert "`e(wvar)'" == "survey_weight"

svyset psu
svy: total y
assert "`e(wvar)'" == ""
assert abs(e(b)[1,1] - 820) < 1e-10
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

fn classroom_interpreter(workdir: PathBuf) -> Interpreter {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("corpus/projects/intro-to-stata/files/classroom/wage_survey.dta");
    let dataset = Dataset::from_dta(&path).unwrap();
    let mut interpreter = Interpreter::new(RunOptions {
        workdir,
        ignore_cd: true,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 10_000_000,
        max_loop_iters: 1_000_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    interpreter.dataset = Some(dataset);
    interpreter
}

fn temp_dir(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "dodo-{name}-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&path).unwrap();
    path
}

#[test]
fn respects_in_ranges_unary_precedence_and_float_storage() {
    let target = temp_dir("qualifiers");
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.exec_command("gen z = 0", true).unwrap();
    interpreter
        .exec_command("replace z = 1 in 1/3", true)
        .unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("z").unwrap();
    let ones: Vec<usize> = dataset
        .rows
        .iter()
        .enumerate()
        .filter(|(_, row)| row[column] == Cell::Number(1.0))
        .map(|(index, _)| index)
        .collect();
    assert_eq!(ones, vec![0, 1, 2]);

    interpreter.exec_command("gen neg = -2^2", true).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("neg").unwrap();
    assert!(dataset
        .rows
        .iter()
        .all(|row| row[column] == Cell::Number(-4.0)));

    interpreter.exec_command("gen x = 0.1", true).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("x").unwrap();
    assert!(dataset
        .rows
        .iter()
        .all(|row| row[column] != Cell::Number(0.1)));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn sorts_orders_compresses_and_keeps_sorted_indices_valid() {
    let target = temp_dir("sort");
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.exec_command("sort hwage", true).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("hwage").unwrap();
    for pair in dataset.rows.windows(2) {
        assert!(crate::dataset::compare_cells(&pair[0][column], &pair[1][column])
            != std::cmp::Ordering::Greater);
    }

    interpreter
        .exec_command("gsort -id", true)
        .unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let column = dataset.column_index("id").unwrap();
    assert!(crate::dataset::compare_cells(
        &dataset.rows[0][column],
        &dataset.rows[1][column]
    ) != std::cmp::Ordering::Less);

    interpreter.exec_command("order hwage id", true).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    assert_eq!(dataset.variables[0].name, "hwage");
    assert_eq!(dataset.variables[1].name, "id");

    interpreter.exec_command("gen double small = 1", true).unwrap();
    interpreter.exec_command("compress", true).unwrap();
    let dataset = interpreter.dataset.as_ref().unwrap();
    let index = dataset.column_index("small").unwrap();
    assert_eq!(dataset.variables[index].storage_type, VariableType::Byte);

    interpreter.exec_command("sort id", true).unwrap();
    interpreter.exec_command("keep id hwage", true).unwrap();
    interpreter
        .exec_command("save \"sorted.dta\", replace", true)
        .unwrap();
    assert!(target.join("sorted.dta").exists());
    fs::remove_dir_all(&target).ok();
}

#[test]
fn failed_save_leaves_existing_file_intact() {
    let target = temp_dir("atomic");
    let destination = target.join("existing.dta");
    fs::write(&destination, b"sentinel").unwrap();
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter
        .dataset
        .as_mut()
        .unwrap()
        .rows[0]
        .pop();
    let error = interpreter
        .exec_command("save \"existing.dta\", replace", true)
        .unwrap_err();
    assert!(!error.is_empty());
    assert_eq!(fs::read(&destination).unwrap(), b"sentinel");
    let leftovers: Vec<_> = fs::read_dir(&target)
        .unwrap()
        .map(|entry| entry.unwrap().file_name().to_string_lossy().to_string())
        .filter(|name| name.ends_with(".tmp"))
        .collect();
    assert!(leftovers.is_empty(), "temporary files left behind: {leftovers:?}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn round_trips_extended_missings_and_value_labels() {
    use dta::stata::missing_value::MissingValue;

    let target = temp_dir("labels");
    let mut interpreter = classroom_interpreter(target.clone());
    interpreter.exec_command("gen byte z = 0", true).unwrap();
    interpreter
        .exec_command("replace z = .a in 2/2", true)
        .unwrap();
    interpreter
        .exec_command("label define yn 1 \"Yes\" 2 \"No\"", true)
        .unwrap();
    interpreter
        .exec_command("label values z yn", true)
        .unwrap();
    interpreter
        .exec_command("save \"labeled.dta\", replace", true)
        .unwrap();
    let output = Dataset::from_dta(&target.join("labeled.dta")).unwrap();
    let column = output.column_index("z").unwrap();
    assert_eq!(
        output.rows[1][column],
        Cell::ExtendedMissing(MissingValue::A)
    );
    assert_eq!(output.variables[column].value_label, "yn");
    let labels = output
        .value_labels
        .iter()
        .find(|set| set.name() == "yn")
        .expect("value label set is saved");
    assert_eq!(labels.label_for(1), Some("Yes"));
    assert_eq!(labels.label_for(2), Some("No"));
    fs::remove_dir_all(&target).ok();
}

fn copy_dir(source: &Path, target: &Path) -> std::io::Result<()> {
    fs::create_dir_all(target)?;
    for entry in fs::read_dir(source)? {
        let entry = entry?;
        let path = entry.path();
        if entry.file_type()?.is_dir() {
            copy_dir(&path, &target.join(entry.file_name()))?;
        } else if entry.file_type()?.is_file() {
            fs::copy(&path, target.join(entry.file_name()))?;
        }
    }
    Ok(())
}

#[test]
fn review_strip_prefix_word_is_multibyte_safe() {
    // 3-byte word prefix lands inside the 2-byte "é": must be None, not a panic
    assert_eq!(strip_prefix_word("\u{e9}\u{e9}x foo", "qui"), None);
    assert_eq!(strip_prefix_word("\u{e9}\u{e9}\u{e9}\u{e9}\u{e9} foo", "capture"), None);
    assert_eq!(strip_prefix_word("qui d\u{e9}but", "qui"), Some("d\u{e9}but"));
    assert_eq!(strip_prefix_word("quickly x", "qui"), None);
    assert_eq!(strip_prefix_word("capture, x", "capture"), Some(", x"));
    assert_eq!(strip_prefix_word("capture r\u{e9}gress y x", "capture"), Some("r\u{e9}gress y x"));
}

#[test]
fn review_multibyte_command_lines_return_errors_not_panics() {
    let mut interp = fuzz_interpreter();
    // 7th byte falls inside a multi-byte char (the old `line[..7]` slice panicked)
    assert!(interp.exec_snippet("\u{e9}\u{e9}\u{e9}\u{e9} x").is_err());
    assert!(interp.exec_snippet("clear\nset obs 3\ngen r\u{e9}gion = _n\nkeep r\u{e9}gion").is_ok());
    assert!(interp.exec_snippet("summarize r\u{e9}gion").is_ok());
    assert!(interp.exec_snippet("assert(r\u{e9}gion > 0)").is_ok());
    assert!(interp.exec_snippet("display \"n\u{e9}\"").is_ok());
}

fn fit_small_logit() -> Interpreter {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(
            "clear\ninput y x\n0 1\n0 2\n1 3\n0 4\n1 5\n1 6\n0 2\n1 4\n1 7\n0 3\nend\nlogit y x",
        )
        .unwrap();
    interp
}

fn first_number(line: &str, col: usize) -> f64 {
    line.split('|').nth(1).unwrap().split_whitespace().nth(col).unwrap().parse().unwrap()
}

#[test]
fn review_coef_table_prints_cons_z_p_and_ci() {
    let interp = fit_small_logit();
    let fitted = interp.last_regression.as_ref().unwrap();
    let lines = format_coef_table(fitted, "y", None, None, 95.0);
    assert_eq!(lines.len(), 3, "header + x + _cons: {lines:?}");
    assert!(lines[0].contains("Coefficient") && lines[0].contains("P>|z|"));
    assert!(lines[0].contains("[95% conf. interval]"));
    assert!(lines[1].trim_start().starts_with("x |"));
    assert!(lines[2].trim_start().starts_with("_cons |"));
    let (b, se) = (fitted.coefs[0], fitted.ses[0]);
    assert!((first_number(&lines[1], 0) - b).abs() < 1e-5);
    assert!((first_number(&lines[1], 1) - se).abs() < 1e-5);
    assert!((first_number(&lines[1], 2) - b / se).abs() < 5e-3); // z, 2 decimals
    let z = (b / se).abs();
    let p = 2.0 * (1.0 - crate::regression::normal_cdf(z));
    assert!((first_number(&lines[1], 3) - p).abs() < 5e-4); // p, 3 decimals
    assert!((first_number(&lines[1], 4) - (b - 1.959964 * se)).abs() < 1e-4);
    assert!((first_number(&lines[1], 5) - (b + 1.959964 * se)).abs() < 1e-4);
    // _cons uses the last coefficient
    let ci = fitted.coefs.len() - 1;
    assert!((first_number(&lines[2], 0) - fitted.coefs[ci]).abs() < 1e-5);
}

#[test]
fn review_logit_or_prints_odds_ratios() {
    let interp = fit_small_logit();
    let fitted = interp.last_regression.as_ref().unwrap();
    let (b, se) = (fitted.coefs[0], fitted.ses[0]);
    let lines = format_coef_table(fitted, "y", None, Some("Odds ratio"), 95.0);
    assert!(lines[0].contains("Odds ratio"));
    let or = first_number(&lines[1], 0);
    assert!((or - b.exp()).abs() < 1e-5, "odds ratio {or} vs exp(b) {}", b.exp());
    assert!((first_number(&lines[1], 1) - b.exp() * se).abs() < 1e-5); // delta-method SE
    // z and p are unchanged by exponentiation; CI is exponentiated
    assert!((first_number(&lines[1], 2) - b / se).abs() < 5e-3);
    assert!((first_number(&lines[1], 4) - (b - 1.959964 * se).exp()).abs() < 1e-3);
    assert!((first_number(&lines[1], 5) - (b + 1.959964 * se).exp()).abs() < 1e-2);
    // The real regression must differ from the raw coefficient table
    let raw = format_coef_table(fitted, "y", None, None, 95.0);
    assert_ne!(raw[1], lines[1]);
}

#[test]
fn review_regress_t_table_uses_t_distribution() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\ninput y x\n1 1\n3 2\n2 3\n5 4\n4 5\n8 6\nend\nregress y x, vce(hc3)")
        .unwrap();
    let fitted = interp.last_regression.as_ref().unwrap();
    let lines = format_coef_table(fitted, "y", Some(fitted.df_r as f64), None, 95.0);
    assert!(lines[0].contains("P>|t|"));
    let t = fitted.coefs[0] / fitted.ses[0];
    let p = crate::regression::t_two_sided_p(t.abs(), 4.0);
    assert!((first_number(&lines[1], 3) - p).abs() < 5e-4);
}

#[test]
fn issue2_vce_hc2_hc3_match_stata_18_mp() {
    // Stata 18 MP: regress y x, vce(hc3|hc2) on the data from GitHub issue #2
    let data = "clear\ninput y x\n1 1\n3 2\n2 3\n5 4\n4 5\n8 6\nend\n";
    let mut interp = fuzz_interpreter();
    interp.exec_snippet(&format!("{data}regress y x, vce(hc3)")).unwrap();
    let se = interp.se_coefs.clone().unwrap();
    let b = interp.b_coefs.clone().unwrap();
    assert!((b["x"] - 1.171428571428571).abs() < 1e-12);
    assert!((b["_cons"] - -0.2666666666666667).abs() < 1e-12);
    assert!((se["x"] - 0.437174604292545).abs() < 1e-12);
    assert!((se["_cons"] - 1.183578135292057).abs() < 1e-12);
    assert_eq!(interp.e_results.get("vce"), Some(&Cell::String("hc3".into())));
    assert_eq!(interp.e_results.get("vcetype"), Some(&Cell::String("Robust HC3".into())));

    let mut interp = fuzz_interpreter();
    interp.exec_snippet(&format!("{data}regress y x, vce(hc2)")).unwrap();
    let se = interp.se_coefs.clone().unwrap();
    assert!((se["x"] - 0.3213075472445065).abs() < 1e-12);
    assert!((se["_cons"] - 0.9113931176081268).abs() < 1e-12);
    assert_eq!(interp.e_results.get("vce"), Some(&Cell::String("hc2".into())));
    assert_eq!(interp.e_results.get("vcetype"), Some(&Cell::String("Robust HC2".into())));

    // HC1 (robust) is unchanged and distinct from HC2/HC3
    let mut interp = fuzz_interpreter();
    interp.exec_snippet(&format!("{data}regress y x, vce(robust)")).unwrap();
    let se1 = interp.se_coefs.clone().unwrap()["x"];
    assert!(se1 != 0.437174604292545 && se1 != 0.3213075472445065);
}

#[test]
fn issue3_display_evaluates_functions_and_propagates_errors() {
    let interp = fuzz_interpreter();
    assert_eq!(interp.format_display("date(\"2024-03-15\", \"YMD\")").unwrap(), "23450");
    assert_eq!(
        interp.format_display("\"D1=\" date(\"2024-03-15\", \"YMD\")").unwrap(),
        "D1=23450"
    );
    assert_eq!(interp.format_display("\"BAD=\" date(\"not a date\", \"YMD\")").unwrap(), "BAD=.");
    // unknown function: error, never echoes the arguments (old: "2024-03-15YMD")
    let err = interp.format_display("nosuchfunc(\"2024-03-15\", \"YMD\")").unwrap_err();
    assert!(err.contains("is not supported"), "{err}");
}

#[test]
fn review_display_format_with_commas() {
    let interp = fuzz_interpreter();
    assert_eq!(interp.format_display("%12.0fc 1234567").unwrap(), "1,234,567");
    assert_eq!(interp.format_display("%9.2fc -1234.5").unwrap(), "-1,234.50");
    assert_eq!(interp.format_display("%9.2f 3.14159").unwrap(), "3.14");
}

#[test]
fn issue4_docx_writer_produces_valid_escaped_openxml() {
    use std::io::Read;
    let path = std::env::temp_dir().join(format!("dodo-docx-{}.docx", std::process::id()));
    write_table_docx(
        &path,
        Some("Title & <More>"),
        &["Var".to_string(), "N".to_string()],
        &[vec!["a&b".to_string(), "3".to_string()], vec!["\u{e9}t\u{e9}".to_string(), "4".to_string()]],
        Some("*** p<.01"),
    )
    .unwrap();
    let bytes = fs::read(&path).unwrap();
    assert_eq!(&bytes[..2], b"PK");
    let mut zip = zip::ZipArchive::new(fs::File::open(&path).unwrap()).unwrap();
    for part in ["[Content_Types].xml", "_rels/.rels", "word/document.xml"] {
        assert!(zip.by_name(part).is_ok(), "missing part {part}");
    }
    let mut doc = String::new();
    zip.by_name("word/document.xml").unwrap().read_to_string(&mut doc).unwrap();
    assert!(doc.contains("Title &amp; &lt;More&gt;"));
    assert!(doc.contains("a&amp;b"));
    assert!(doc.contains("\u{e9}t\u{e9}"));
    assert!(doc.contains("*** p&lt;.01"));
    assert_eq!(doc.matches("<w:tr>").count(), 3); // header + 2 rows
    let _ = fs::remove_file(&path);
}

#[test]
fn issue4_etable_dtable_export_real_office_files_and_reject_unsupported() {
    let dir = std::env::temp_dir().join(format!("dodo-etable-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(
            "clear\ninput y x\n1 1\n3 2\n2 3\n5 4\n4 5\n8 6\nend\nregress y x\nestimates store m1",
        )
        .unwrap();
    for ext in ["xlsx", "docx"] {
        let file = dir.join(format!("t.{ext}"));
        interp
            .exec_snippet(&format!(
                "etable, estimates(m1) mstat(N) showstars export(\"{}\", replace)",
                file.display()
            ))
            .unwrap();
        assert_eq!(&fs::read(&file).unwrap()[..2], b"PK", "etable .{ext} must be a ZIP package");
        let dfile = dir.join(format!("d.{ext}"));
        interp
            .exec_snippet(&format!("dtable y x, export(\"{}\", replace)", dfile.display()))
            .unwrap();
        assert_eq!(&fs::read(&dfile).unwrap()[..2], b"PK", "dtable .{ext} must be a ZIP package");
    }
    // .xlsx must open as a workbook with the expected xml parts
    let mut zip = zip::ZipArchive::new(fs::File::open(dir.join("t.xlsx")).unwrap()).unwrap();
    assert!(zip.by_name("xl/workbook.xml").is_ok());
    // unsupported binary formats fail loudly instead of writing text with a wrong extension
    for ext in ["pdf", "xls"] {
        let file = dir.join(format!("t.{ext}"));
        let err = interp
            .exec_snippet(&format!("etable, estimates(m1) export(\"{}\", replace)", file.display()))
            .unwrap_err();
        assert!(err.contains("not supported"), "{err}");
        assert!(!file.exists());
    }
    // plain-text export keeps working and refuses to overwrite without `replace`
    let txt = dir.join("t.txt");
    interp
        .exec_snippet(&format!("etable, estimates(m1) export(\"{}\", replace)", txt.display()))
        .unwrap();
    assert!(fs::read_to_string(&txt).unwrap().contains("m1"));
    let err = interp
        .exec_snippet(&format!("etable, estimates(m1) export(\"{}\")", txt.display()))
        .unwrap_err();
    assert!(err.contains("already exists"), "{err}");
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn issue4_export_excel_writes_a_workbook() {
    let dir = std::env::temp_dir().join(format!("dodo-xlsx-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let file = dir.join("data.xlsx");
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(&format!(
            "clear\nset obs 3\ngen a = _n\ngen s = \"r\" + string(_n)\nexport excel using \"{}\", firstrow(variables) replace",
            file.display()
        ))
        .unwrap();
    assert_eq!(&fs::read(&file).unwrap()[..2], b"PK");
    // round trip through import excel
    interp
        .exec_snippet(&format!("import excel \"{}\", firstrow clear", file.display()))
        .unwrap();
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 3);
    let _ = fs::remove_dir_all(&dir);
}

fn rc_after(interp: &mut Interpreter, cmd: &str) -> i32 {
    interp.exec_snippet(&format!("capture {cmd}")).unwrap();
    interp.last_rc
}

#[test]
fn review_capture_sets_stata_return_codes() {
    let mut interp = fuzz_interpreter();
    interp.exec_snippet("clear\nset obs 3\ngen x = _n").unwrap();
    assert_eq!(rc_after(&mut interp, "summarize x"), 0);
    // unrecognized command -> 199 (was 1)
    assert_eq!(rc_after(&mut interp, "foobar"), 199);
    // failed assert -> 9 (was 1)
    assert_eq!(rc_after(&mut interp, "assert x > 100"), 9);
    assert_eq!(rc_after(&mut interp, "assert 1 == 2"), 9);
    assert_eq!(rc_after(&mut interp, "assert x > 0"), 0);
    // `error N` -> N (was 1)
    assert_eq!(rc_after(&mut interp, "error 198"), 198);
    assert_eq!(rc_after(&mut interp, "error 601"), 601);
    assert_eq!(rc_after(&mut interp, "error 0"), 0);
    // missing variable -> 111
    assert_eq!(rc_after(&mut interp, "summarize nosuchvar"), 111);
    assert_eq!(rc_after(&mut interp, "regress x nosuchvar"), 111);
    // missing file -> 601
    assert_eq!(rc_after(&mut interp, "use \"/definitely/not/here.dta\", clear"), 601);
    // `_rc` is readable from the script and branches correctly
    interp
        .exec_snippet("capture foobar\nlocal r = _rc\nassert `r' == 199")
        .unwrap();
    interp
        .exec_snippet("capture assert x > 100\nassert _rc == 9")
        .unwrap();
}

#[test]
fn review_error_codes_are_hidden_from_user_visible_messages() {
    let mut interp = fuzz_interpreter();
    let err = interp.exec_snippet("foobar").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 199);
    let shown = crate::errors::strip_rc(&err);
    assert!(shown.contains("command foobar is unrecognized"), "{shown}");
    assert!(!shown.contains('\u{1}'), "control character leaked into message");
    // a message tagged inside a program call still carries its code to capture
    interp
        .exec_snippet("program define bad\nassert 1 == 2\nend\ncapture bad\nassert _rc == 9")
        .unwrap();
}

#[test]
fn review_level_option_is_parsed_validated_and_scoped() {
    assert_eq!(parse_level_option("logit y x").unwrap(), None);
    assert_eq!(parse_level_option("logit y x, or").unwrap(), None);
    assert_eq!(parse_level_option("logit y x, level(90)").unwrap(), Some(90.0));
    assert_eq!(parse_level_option("regress y x, vce(robust) LEVEL( 99 )").unwrap(), Some(99.0));
    assert_eq!(parse_level_option("poisson y x, level(97.5) irr").unwrap(), Some(97.5));
    // not a whole word, or outside Stata's allowed range
    assert_eq!(parse_level_option("regress y x, sublevel(90)").unwrap(), None);
    for bad in ["level(5)", "level(100)", "level(abc)", "level(-1)"] {
        let err = parse_level_option(&format!("logit y x, {bad}")).unwrap_err();
        assert_eq!(crate::errors::error_to_rc(&err), 198, "{bad}");
    }
    // the level applies to one command only and does not leak into the next
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\ninput y x\n0 1\n0 2\n1 3\n0 4\n1 5\n1 6\n0 2\n1 4\n1 7\n0 3\nend")
        .unwrap();
    interp.exec_snippet("logit y x, level(90)").unwrap();
    assert_eq!(interp.level, 95.0);
    interp.exec_snippet("set level 80").unwrap();
    assert_eq!(interp.default_level, 80.0);
    assert!(interp.exec_snippet("set level 5").is_err());
    assert!(interp.exec_snippet("logit y x, level(150)").is_err());
}

#[test]
fn review_coef_table_confidence_interval_honours_level() {
    let interp = fit_small_logit();
    let fitted = interp.last_regression.as_ref().unwrap();
    let (b, se) = (fitted.coefs[0], fitted.ses[0]);
    let l95 = format_coef_table(fitted, "y", None, None, 95.0);
    let l90 = format_coef_table(fitted, "y", None, None, 90.0);
    let l99 = format_coef_table(fitted, "y", None, None, 99.0);
    assert!(l95[0].contains("[95% conf. interval]"));
    assert!(l90[0].contains("[90% conf. interval]"));
    assert!(l99[0].contains("[99% conf. interval]"));
    let half = |l: &Vec<String>| first_number(&l[1], 5) - first_number(&l[1], 4);
    assert!((half(&l90) / 2.0 - 1.644854 * se).abs() < 1e-4);
    assert!((half(&l95) / 2.0 - 1.959964 * se).abs() < 1e-4);
    assert!((half(&l99) / 2.0 - 2.575829 * se).abs() < 1e-4);
    assert!(half(&l90) < half(&l95) && half(&l95) < half(&l99));
    // the point estimate does not depend on the level
    assert!((first_number(&l90[1], 0) - b).abs() < 1e-5);
    // t-based tables also honour the level (df = 4: t_{0.95,4} = 2.131847)
    let t90 = format_coef_table(fitted, "y", Some(4.0), None, 90.0);
    assert!((half(&t90) / 2.0 - 2.131847 * se).abs() < 1e-3);
}

#[test]
fn review_result_changing_options_are_rejected_not_silently_ignored() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\nset obs 30\ngen t = _n\ngen y = mod(_n * 7, 11) + 0.1 * _n\ngen x = mod(_n * 3, 5)\ntsset t\nregress y x")
        .unwrap();
    for (cmd, needle) in [
        ("_pctile y, percentiles(50) altdef", "altdef"),
        ("estat bgodfrey, lags(1) robust", "robust"),
        ("estat durbinalt, robust", "robust"),
        ("var y x, lags(1) small", "small"),
    ] {
        let err = interp
            .exec_snippet(cmd)
            .expect_err(&format!("`{cmd}` must fail loudly, not ignore the option"));
        assert!(
            crate::errors::strip_rc(&err).contains(needle),
            "`{cmd}` error should name the option: {err}"
        );
    }
    // implemented options remain accepted
    assert!(interp.exec_snippet("estat bgodfrey, lags(1)").is_ok());
    assert!(interp.exec_snippet("estat bgodfrey, lags(1) small").is_ok());
    assert!(interp.exec_snippet("estat durbinalt, small").is_ok());
    assert!(interp.exec_snippet("var y x, lags(1) nolog").is_ok());
}

#[test]
fn review_runiform_reproduces_stata_mt64_stream() {
    // Values printed in the Stata 19 [R] set seed manual entry (default RNG: mt64)
    let draws = |setup: &str| -> Vec<f64> {
        let mut interp = fuzz_interpreter();
        interp
            .exec_snippet(&format!("clear\n{setup}\nset obs 2\ngen double u = runiform()"))
            .unwrap();
        let ds = interp.dataset.as_ref().unwrap();
        let col = ds.column_index("u").unwrap();
        ds.rows.iter().map(|r| r[col].as_number().unwrap()).collect()
    };
    // at launch (c(seed) = 123456789)
    let d = draws("");
    assert!((d[0] - 0.348871704556195).abs() < 1e-15, "{d:?}");
    assert!((d[1] - 0.266885709753138).abs() < 1e-15, "{d:?}");
    // set seed 472195
    let d = draws("set seed 472195");
    assert!((d[0] - 0.713028143573182).abs() < 1e-15, "{d:?}");
    assert!((d[1] - 0.920524469911484).abs() < 1e-15, "{d:?}");
    // same seed twice -> identical, different seed -> different
    assert_eq!(draws("set seed 5"), draws("set seed 5"));
    assert_ne!(draws("set seed 5"), draws("set seed 6"));
    // runiform(a, b) is a + (b - a) * runiform()
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\nset seed 472195\nset obs 1\ngen double v = runiform(10, 20)")
        .unwrap();
    let ds = interp.dataset.as_ref().unwrap();
    let v = ds.rows[0][ds.column_index("v").unwrap()].as_number().unwrap();
    assert!((v - (10.0 + 10.0 * 0.713028143573182)).abs() < 1e-12);
}

#[test]
fn review_summary_stats_weighted_moments_match_hand_calculation() {
    let x = [10.0, 20.0, 30.0, 40.0, 50.0, 60.0];
    let w = [2.0, 1.0, 3.0, 1.0, 2.0, 1.0];
    // unweighted
    let s = summary_stats(&x, None, None);
    assert_eq!((s.n, s.sum_w, s.mean), (6.0, 6.0, 35.0));
    assert!((s.var.unwrap().sqrt() - 18.708286933869708).abs() < 1e-12);
    // fweight: N = sum(w) = 10, mean = 330/10, var = 2610/9
    let s = summary_stats(&x, Some(&w), Some(WeightKind::FWeight));
    assert_eq!((s.n, s.sum_w, s.sum, s.mean), (10.0, 10.0, 330.0, 33.0));
    assert!((s.var.unwrap() - 290.0).abs() < 1e-12);
    // iweight behaves like fweight for N and variance
    let s = summary_stats(&x, Some(&w), Some(WeightKind::IWeight));
    assert_eq!((s.n, s.mean), (10.0, 33.0));
    assert!((s.var.unwrap() - 290.0).abs() < 1e-12);
    // aweight/pweight: N = 6 observations, var = 2610/10 * 6/5
    for kind in [WeightKind::AWeight, WeightKind::PWeight] {
        let s = summary_stats(&x, Some(&w), Some(kind));
        assert_eq!((s.n, s.sum_w, s.mean), (6.0, 10.0, 33.0));
        assert!((s.var.unwrap() - 313.2).abs() < 1e-12);
    }
    // a single observation has no variance
    assert!(summary_stats(&[5.0], None, None).var.is_none());
    // weights equal to 1 reproduce the unweighted result for every kind
    let ones = [1.0; 6];
    for kind in [WeightKind::FWeight, WeightKind::AWeight, WeightKind::PWeight, WeightKind::IWeight] {
        let s = summary_stats(&x, Some(&ones), Some(kind));
        assert!((s.var.unwrap() - 350.0).abs() < 1e-9, "{kind:?}");
    }
}

const WEIGHT_DATA: &str = "clear\ninput annual_inc annual_exp wt y x\n10 1 2 0 1\n20 2 1 0 2\n30 3 3 1 3\n40 4 1 1 4\n50 5 2 1 2\n60 6 1 0 5\nend\n";

fn r_num(interp: &Interpreter, key: &str) -> f64 {
    interp.r_results[key].as_number().unwrap_or_else(|| panic!("r({key}) not numeric"))
}

#[test]
fn review_summarize_supports_weights_wildcards_and_abbreviations() {
    let mut interp = fuzz_interpreter();
    interp.exec_snippet(WEIGHT_DATA).unwrap();
    // fweight
    interp.exec_snippet("summarize annual_inc [fweight=wt]").unwrap();
    assert_eq!(r_num(&interp, "N"), 10.0);
    assert_eq!(r_num(&interp, "sum_w"), 10.0);
    assert_eq!(r_num(&interp, "mean"), 33.0);
    assert!((r_num(&interp, "sd") - 290.0_f64.sqrt()).abs() < 1e-12);
    // aweight / pweight: N stays the number of observations
    interp.exec_snippet("summarize annual_inc [aweight=wt]").unwrap();
    assert_eq!(r_num(&interp, "N"), 6.0);
    assert_eq!(r_num(&interp, "sum_w"), 10.0);
    assert!((r_num(&interp, "Var") - 313.2).abs() < 1e-9);
    // detail percentiles with fweights replicate each value w times: median of
    // 10 10 20 30 30 30 40 50 50 60 is (30 + 30) / 2
    interp.exec_snippet("summarize annual_inc [fweight=wt], detail").unwrap();
    assert_eq!(r_num(&interp, "p50"), 30.0);
    assert_eq!(r_num(&interp, "p25"), 20.0);
    // detail percentiles with aweight use weighted percentiles
    interp.exec_snippet("summarize annual_inc [aweight=wt], detail").unwrap();
    assert_eq!(r_num(&interp, "N"), 6.0);
    assert_eq!(r_num(&interp, "sum_w"), 10.0);
    assert_eq!(r_num(&interp, "p50"), 30.0);
    assert_eq!(r_num(&interp, "p25"), 20.0);
    // wildcard, abbreviation, abbreviation list
    interp.exec_snippet("summarize annual*").unwrap();
    assert_eq!(r_num(&interp, "N"), 6.0);
    assert_eq!(r_num(&interp, "mean"), 3.5); // last variable summarised: annual_exp
    interp.exec_snippet("summarize annual_i").unwrap();
    assert_eq!(r_num(&interp, "mean"), 35.0);
    interp.exec_snippet("summarize annual_i annual_e").unwrap();
    assert_eq!(r_num(&interp, "mean"), 3.5);
    // an ambiguous abbreviation is Stata's rc 111, not a silent pick
    let err = interp.exec_snippet("summarize ann").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 111);
    assert!(crate::errors::strip_rc(&err).contains("ambiguous abbreviation"));
}

#[test]
fn review_abbreviations_resolve_in_estimation_commands_but_not_for_new_variables() {
    let mut interp = fuzz_interpreter();
    interp.exec_snippet(WEIGHT_DATA).unwrap();
    interp.exec_snippet("regress y annual_i").unwrap();
    assert_eq!(interp.last_regression.as_ref().unwrap().term_names, vec!["annual_inc".to_string()]);
    // creating a variable whose name is only a *prefix* of an existing one is allowed
    interp.exec_snippet("generate annual = 1").unwrap();
    assert!(interp.dataset.as_ref().unwrap().variable_index("annual").is_some());
    // an exact name always wins over longer names it prefixes
    interp.exec_snippet("summarize annual").unwrap();
    assert_eq!(r_num(&interp, "mean"), 1.0);
}

#[test]
fn review_logit_fweight_equals_logit_on_replicated_observations() {
    let mut weighted = fuzz_interpreter();
    weighted.exec_snippet(WEIGHT_DATA).unwrap();
    weighted.exec_snippet("logit y x [fweight=wt]").unwrap();
    let mut replicated = fuzz_interpreter();
    replicated.exec_snippet(WEIGHT_DATA).unwrap();
    replicated.exec_snippet("expand wt\nlogit y x").unwrap();
    let a = weighted.last_regression.as_ref().unwrap();
    let b = replicated.last_regression.as_ref().unwrap();
    assert_eq!(a.n_obs, 10);
    assert_eq!(a.n_obs, b.n_obs);
    for i in 0..a.coefs.len() {
        assert!((a.coefs[i] - b.coefs[i]).abs() < 1e-8, "coef {i}");
        assert!((a.ses[i] - b.ses[i]).abs() < 1e-7, "se {i}");
    }
    assert!((a.ll.unwrap() - b.ll.unwrap()).abs() < 1e-9);
    assert!((a.ll_0.unwrap() - b.ll_0.unwrap()).abs() < 1e-9);
    assert!((a.chi2.unwrap() - b.chi2.unwrap()).abs() < 1e-8);
    // robust variance with fweights also matches the replicated data
    let mut w2 = fuzz_interpreter();
    w2.exec_snippet(WEIGHT_DATA).unwrap();
    w2.exec_snippet("logit y x [fweight=wt], vce(robust)").unwrap();
    let mut r2 = fuzz_interpreter();
    r2.exec_snippet(WEIGHT_DATA).unwrap();
    r2.exec_snippet("expand wt\nlogit y x, vce(robust)").unwrap();
    let (a, b) = (w2.last_regression.as_ref().unwrap(), r2.last_regression.as_ref().unwrap());
    for i in 0..a.ses.len() {
        assert!((a.ses[i] - b.ses[i]).abs() < 1e-7, "robust se {i}");
    }
    // pweights: same point estimates as fweights, but a (different) robust variance
    let mut pw = fuzz_interpreter();
    pw.exec_snippet(WEIGHT_DATA).unwrap();
    pw.exec_snippet("logit y x [pweight=wt]").unwrap();
    let p = pw.last_regression.as_ref().unwrap();
    assert_eq!(p.n_obs, 6);
    assert!(matches!(p.vce, VceMode::Robust));
    assert!((p.coefs[0] - weighted.last_regression.as_ref().unwrap().coefs[0]).abs() < 1e-8);
    // aweights are not allowed for logit (rc 101)
    let err = weighted.exec_snippet("logit y x [aweight=wt]").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 101);
}

#[test]
fn review_tabulate_fweight_and_rejects_other_weights() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(
            "clear\ninput g h x w\n1 0 10 2\n1 1 20 3\n2 0 30 1\n2 1 40 4\n3 0 50 0\nend",
        )
        .unwrap();
    interp.exec_snippet("tabulate g [fweight=w]").unwrap();
    assert_eq!(interp.r_results.get("N").and_then(Cell::as_number), Some(10.0));
    // category g=3 has weight 0 and is excluded
    assert_eq!(interp.r_results.get("r").and_then(Cell::as_number), Some(2.0));

    interp.exec_snippet("tabulate g h [fw=w], chi2").unwrap();
    assert_eq!(interp.r_results.get("N").and_then(Cell::as_number), Some(10.0));
    let chi2_w = interp.r_results.get("chi2").and_then(Cell::as_number).unwrap();
    // Compare against expanded (replicated) dataset
    let mut rep = fuzz_interpreter();
    rep.exec_snippet("clear\ninput g h\n1 0\n1 0\n1 1\n1 1\n1 1\n2 0\n2 1\n2 1\n2 1\n2 1\nend")
        .unwrap();
    rep.exec_snippet("tabulate g h, chi2").unwrap();
    let chi2_rep = rep.r_results.get("chi2").and_then(Cell::as_number).unwrap();
    assert!((chi2_w - chi2_rep).abs() < 1e-10, "chi2 {chi2_w} vs {chi2_rep}");

    interp.exec_snippet("tabulate g [fweight=w], summarize(x)").unwrap();
    assert_eq!(interp.r_results.get("N").and_then(Cell::as_number), Some(10.0));

    for (bad, expected_rc) in [
        ("tabulate g [aweight=w]", 101),
        ("tabulate g [pweight=w]", 101),
        ("tabulate g [iweight=w]", 101),
    ] {
        let err = interp.exec_snippet(bad).unwrap_err();
        assert_eq!(crate::errors::error_to_rc(&err), expected_rc, "{bad}: {err}");
    }
    interp.exec_snippet("replace w = 1.5 in 1").unwrap();
    let err = interp.exec_snippet("tabulate g [fweight=w]").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 401);
    interp.exec_snippet("replace w = -1 in 1").unwrap();
    let err = interp.exec_snippet("tabulate g [fweight=w]").unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 402);
}

#[test]
fn review_contract_nomiss_and_ksmirnov_exact() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\ninput g x\n1 10\n1 20\n2 30\n. 40\nend\ncontract g")
        .unwrap();
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 3);

    interp
        .exec_snippet("clear\ninput g x\n1 10\n1 20\n2 30\n. 40\nend\ncontract g, nomiss")
        .unwrap();
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 2);

    interp
        .exec_snippet("clear\ninput g x\n0 1\n0 2\n1 3\n1 4\nend")
        .unwrap();
    interp.exec_snippet("ksmirnov x, by(g) exact").unwrap();
    let p_ex = interp
        .r_results
        .get("p_exact")
        .and_then(|c| c.as_number())
        .unwrap();
    assert!((0.0..=1.0).contains(&p_ex), "unexpected exact p-value {p_ex}");
}

#[test]
fn review_format_coef_table_skips_eform_on_aux_params_and_level_works_on_xtreg_ologit() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(
            "clear\ninput id t y x\n1 1 0 1\n1 2 1 2\n1 3 0 3\n2 1 0 2\n2 2 2 4\n2 3 1 1\n3 1 1 3\n3 2 2 5\n3 3 1 2\n4 1 0 1\n4 2 2 3\n4 3 2 4\nend",
        )
        .unwrap();
    interp.exec_snippet("ologit y x, or level(90)").unwrap();
    assert_eq!(interp.level, 95.0);
    let fitted = interp.last_regression.as_ref().unwrap();
    let lines = format_coef_table(fitted, "y", None, Some("Odds ratio"), 90.0);
    assert!(lines[0].contains("Odds ratio"));
    assert!(lines[0].contains("[90% conf. interval]"));
    let cut_idx = fitted.param_names().iter().position(|n| n.starts_with("/cut")).unwrap();
    let cut_raw = fitted.coefs[cut_idx];
    let cut_line = lines.iter().find(|l| l.contains("/cut")).unwrap();
    let printed: f64 = cut_line.split('|').nth(1).unwrap().split_whitespace().next().unwrap().parse().unwrap();
    assert!((printed - cut_raw).abs() < 1e-5, "cutpoint was exponentiated: {printed} vs {cut_raw}");

    interp.exec_snippet("xtset id t\nxtreg y x, fe level(90)").unwrap();
    assert_eq!(interp.level, 95.0);
    let fe_fit = interp.last_regression.as_ref().unwrap();
    let fe_lines = format_coef_table(
        fe_fit,
        &fe_fit.depvar_name,
        if fe_fit.df_r > 0 { Some(fe_fit.df_r as f64) } else { None },
        None,
        90.0,
    );
    assert!(fe_lines[0].contains("P>|t|"));
    assert!(fe_lines.iter().any(|l| l.trim_start().starts_with("x |")));
}

#[test]
fn review_malformed_display_is_a_syntax_error_not_an_echo() {
    let interp = fuzz_interpreter();
    for bad in ["(((", "(1+2", "1 +", "1 + (2 *", "2)", "\"a\" +"] {
        let err = interp.format_display(bad).unwrap_err();
        assert_eq!(crate::errors::error_to_rc(&err), 198, "{bad}");
    }
    // well-formed forms still work
    assert_eq!(interp.format_display("(1+2)*3").unwrap(), "9");
    assert_eq!(interp.format_display("\"a (b\" 1+1").unwrap(), "a (b2");
    assert_eq!(interp.format_display("\"unbalanced ( inside quotes\"").unwrap(), "unbalanced ( inside quotes");
    assert_eq!(interp.format_display("1 - 1").unwrap(), "0");
}

fn fuzz_interpreter() -> Interpreter {
    Interpreter::new(RunOptions {
        workdir: std::env::temp_dir(),
        ignore_cd: true,
        username: "fuzz".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: true,
        sandbox: false,
        max_obs: 10_000,
        max_loop_iters: 1_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    })
}

/// Unicode (multi-byte) names and strings must never panic the dispatcher or
/// command parsers: they may succeed or return `Err`, but not abort the process.
#[test]
fn unicode_input_never_panics() {
    let names = ["\u{e2}ge", "r\u{e9}gion", "\u{e9}t\u{e9}", "\u{4e2d}\u{6587}", "caf\u{e9}_1", "\u{1f600}x"];
    let templates = [
        "gen {n} = 1",
        "generate double {n} = _n",
        "keep {n}",
        "drop {n}",
        "summarize {n}",
        "sum {n}",
        "tabulate {n}",
        "regress {n} {n}",
        "logit {n} {n}",
        "rename {n} {n}x",
        "label variable {n} \"d\u{e9}scription\"",
        "display \"{n}\"",
        "display \"n\u{e9}\"",
        "local m \"{n}\"",
        "scalar {n} = 3",
        "sort {n}",
        "replace {n} = 2 if {n} == 1",
        "assert({n} == 1)",
        "capture {n}",
        "quietly summarize {n}",
        "{n} foo bar",
        "keep in 1/2",
        "egen {n}2 = mean({n})",
        "reshape wide {n}, i(_n) j(_n)",
        "foreach v in {n} { \n display \"`v'\" \n }",
    ];
    for name in names {
        for template in templates {
            let cmd = template.replace("{n}", name);
            let result = std::panic::catch_unwind(|| {
                let mut interp = fuzz_interpreter();
                let _ = interp.exec_snippet("clear\nset obs 3\ngen id = _n");
                let _ = interp.exec_snippet(&format!("gen {name} = _n"));
                let _ = interp.exec_snippet(&cmd);
            });
            assert!(result.is_ok(), "interpreter panicked on: {cmd}");
        }
    }
}

#[test]
fn shared_parsed_options_consumes_aliases_and_rejects_unconsumed_with_rc_198() {
    let mut opts = ParsedOptions::parse("logit", "NOCONS Or nolog level(90) vce(cluster grp)");
    assert!(opts.flag(&["noconstant", "nocons"]));
    assert!(opts.flag(&["or"]));
    opts.accept_flag(&["nolog"]);
    opts.accept_value(&["level", "l"]);
    assert_eq!(
        opts.parse_vce(VcePolicy::MLE).unwrap(),
        Some(VceMode::Cluster("grp".to_string()))
    );
    assert!(opts.finish().is_ok());

    // Unconsumed option fails loudly with rc 198
    let mut bad = ParsedOptions::parse("logit", "or bogusopt");
    assert!(bad.flag(&["or"]));
    let err = bad.finish().unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 198);
    assert!(err.contains("bogusopt"), "{err}");

    // Consumed token is never matched twice (e.g. glm link alias `l` before `level` alias `l`)
    let mut glm_opts = ParsedOptions::parse("glm", "f(bin) l(probit)");
    assert_eq!(glm_opts.value(&["family", "fam", "f"]).as_deref(), Some("bin"));
    assert_eq!(glm_opts.value(&["link", "l"]).as_deref(), Some("probit"));
    glm_opts.accept_value(&["level", "l"]);
    assert!(glm_opts.finish().is_ok());

    // Numeric helpers parse cleanly and return rc 198 on invalid input
    let mut num = ParsedOptions::parse("newey", "lag(3) tol(0.05)");
    assert_eq!(num.value_usize(&["lag"]).unwrap(), Some(3));
    assert_eq!(num.value_f64(&["tol"]).unwrap(), Some(0.05));
    assert!(num.finish().is_ok());
    let mut bad_num = ParsedOptions::parse("newey", "lag(abc)");
    assert_eq!(crate::errors::error_to_rc(&bad_num.value_usize(&["lag"]).unwrap_err()), 198);
}

#[test]
fn shared_parsed_options_enforces_vce_policies() {
    // HC2/HC3 and bootstrap allowed on regress
    let mut reg_hc = ParsedOptions::parse("regress", "vce(hc3)");
    assert_eq!(reg_hc.parse_vce(VcePolicy::OLS_HC_BOOT).unwrap(), Some(VceMode::Hc3));
    assert!(reg_hc.finish().is_ok());

    let mut reg_bs = ParsedOptions::parse("regress", "vce(bootstrap, reps(50))");
    let (vce, bs) = reg_bs.parse_vce_ex(VcePolicy::OLS_HC_BOOT).unwrap();
    assert_eq!(vce, None);
    assert_eq!(bs.as_deref(), Some("reps(50)"));
    assert!(reg_bs.finish().is_ok());

    // HC3 rejected on MLE commands
    let mut mle_hc = ParsedOptions::parse("logit", "vce(hc3)");
    let err = mle_hc.parse_vce(VcePolicy::MLE).unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 198);

    // vce(cluster) without variable rejected with rc 198
    let mut empty_cl = ParsedOptions::parse("regress", "vce(cluster)");
    let err = empty_cl.parse_vce(VcePolicy::OLS_HC_BOOT).unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 198);

    // End-to-end: unknown option on migrated estimation commands gives rc 198
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet("clear\ninput id t y x\n1 1 0 1\n1 2 1 2\n2 1 0 2\n2 2 1 4\n3 1 1 3\n3 2 0 1\nend\nxtset id t")
        .unwrap();
    for cmd in [
        "regress y x, nope",
        "logit y x, nope",
        "xtreg y x, fe re",
        "prais y x, vce(cluster id)",
    ] {
        let err = interp.exec_snippet(cmd).unwrap_err();
        assert_eq!(crate::errors::error_to_rc(&err), 198, "{cmd}: {err}");
    }
}

#[test]
fn issue6_estat_hettest_rhs_iid_match_stata_18() {
    let mut interp = fuzz_interpreter();
    interp
        .exec_snippet(
            "clear\ninput y x1 x2\n1 1 2\n3 2 1\n2 3 5\n5 4 3\n4 5 9\n8 6 4\n7 7 8\n12 8 6\nend\nregress y x1 x2",
        )
        .unwrap();

    // Default: fitted values, normal errors (Stata 18 MP ground truth from Issue #6)
    interp.exec_snippet("estat hettest").unwrap();
    assert_eq!(r_num(&interp, "df"), 1.0);
    assert!((r_num(&interp, "chi2") - 2.3896176).abs() < 1e-5, "chi2={}", r_num(&interp, "chi2"));
    assert!((r_num(&interp, "p") - 0.1221435).abs() < 1e-5, "p={}", r_num(&interp, "p"));

    // rhs iid (Koenker N*R^2 on RHS regressors; Stata 18 MP ground truth from Issue #6)
    interp.exec_snippet("estat hettest, rhs iid").unwrap();
    assert_eq!(r_num(&interp, "df"), 2.0);
    assert!((r_num(&interp, "chi2") - 4.9451568).abs() < 1e-5, "chi2={}", r_num(&interp, "chi2"));
    assert!((r_num(&interp, "p") - 0.08436705).abs() < 1e-5, "p={}", r_num(&interp, "p"));

    // Unknown or conflicting options fail loudly with rc 198
    for bad in [
        "estat hettest, bogus",
        "estat hettest, iid normal",
        "estat hettest x1, rhs",
    ] {
        let err = interp.exec_snippet(bad).unwrap_err();
        assert_eq!(crate::errors::error_to_rc(&err), 198, "{bad}: {err}");
    }
}

#[test]
fn issue7_etable_showstars_matches_stata_18_two_level_default() {
    let dir = temp_dir("issue7_etable_stars");
    let txt_path = dir.join("t.txt");
    let xlsx_path = dir.join("t.xlsx");
    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            "clear\ninput y x1 x2\n1 1 2\n3 2 1\n2 3 5\n5 4 3\n4 5 9\n8 6 4\n7 7 8\n12 8 6\nend\n\
             regress y x1 x2\n\
             estimates store m1\n\
             etable, estimates(m1) showstars showstarsnote export(\"{}\", replace)\n\
             etable, estimates(m1) showstars showstarsnote export(\"{}\", replace)",
            txt_path.display(),
            xlsx_path.display()
        ))
        .unwrap();
    let txt = fs::read_to_string(&txt_path).unwrap();
    assert!(txt.contains("1.8430**"), "{txt}");
    assert!(txt.contains("-0.6184**"), "{txt}");
    assert!(!txt.contains("***"), "unexpected 3-star cutoff: {txt}");
    assert!(txt.contains("** p<.01, * p<.05"), "{txt}");
    assert!(!txt.contains("* p<.1"), "{txt}");

    // Verify exported .xlsx shared strings contain Stata's two-level note, not three-level
    let mut archive = zip::ZipArchive::new(fs::File::open(&xlsx_path).unwrap()).unwrap();
    let mut shared = String::new();
    for i in 0..archive.len() {
        let mut entry = archive.by_index(i).unwrap();
        if entry.name().ends_with("sharedStrings.xml") || entry.name().ends_with("sheet1.xml") {
            let mut s = String::new();
            std::io::Read::read_to_string(&mut entry, &mut s).unwrap();
            shared.push_str(&s);
        }
    }
    assert!(shared.contains("** p&lt;.01, * p&lt;.05") || shared.contains("** p<.01, * p<.05"), "{shared}");
    assert!(!shared.contains("***"), "unexpected 3-star in xlsx: {shared}");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn corpus_parity_stata_and_mata_features() {
    let dir = temp_dir("corpus_parity");
    let csv_path = dir.join("multiline.csv");
    fs::write(
        &csv_path,
        "id,note,val\n1,\"hello\nworld\",10\n2,\"quoted \"\"x\"\"\",20\n",
    )
    .unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r#"
import delimited "{}", bindquote(strict) clear
assert _N == 2
assert val[1] == 10 & val[2] == 20

* ds, discard, egen group(..., label), string(%td), invlogit/logit/scalar
ds val
assert "`r(varlist)'" == "val"
capture ds nope*
assert _rc == 111
egen g = group(id), label
assert g[1] == 1 & g[2] == 2
gen double d = td(05apr2026)
assert string(d[1], "%td") == "05apr2026"
scalar my_s = 7.5
assert scalar(my_s) == 7.5
assert abs(logit(invlogit(1.25)) - 1.25) < 1e-12

* local outer-quote stripping with inner quotes & global = expr
local a "foo"
local sep "_"
local expr "`a' + "`sep'" + `a'"
assert `"`expr'"' == `"foo + "_" + foo"'
global GVAL = 2 + 3
assert $GVAL == 5
assert c(rc) == 111
cap
assert c(rc) == 0

* if( without space, _assert, exit _rc propagation, syntax newvarname & anything(name=)
if(1 == 1){{
    local ok_if = 1
}}
assert `ok_if' == 1
_assert 1 == 1, msg("ok")

program define test_exit_rc
    cap confirm new variable id
    if _rc {{
        exit _rc
    }}
end
capture test_exit_rc
assert _rc == 110

program define test_syn
    syntax anything(name=myreq), [OPT(string)]
    c_local got_req "`myreq'"
end
test_syn hello world
assert "`got_req'" == "hello world"

program define test_newvar
    syntax newvarname
    gen `typlist' `varlist' = 42
end
test_newvar double mynew
assert mynew[1] == 42

* file write validates syntax
tempfile wf
tempname fh
file open `fh' using "`wf'", write replace
capture file write `fh' =
assert _rc == 198
file write `fh' `"ok"' _n
file close `fh'

* Mata: %21x hex floats, external globals, fullsvd, full qrd, norm, string repeat, extends, ustrregexm
mata:
    ext_val = 0
    void set_ext(real scalar v) {{
        external real scalar ext_val
        ext_val = v
    }}
    set_ext(99)
    assert(ext_val == 99)
    assert(abs(-1.205966f2b4f12X+005 - ln(epsilon(1))) < 1e-12)
    A = (1, 2, 3 \ 4, 5, 6)
    fullsvd(A, U, s, Vt)
    assert(rows(U) == 2 & cols(U) == 2 & rows(Vt) == 3 & cols(Vt) == 3)
    B = (1, 2 \ 3, 4 \ 5, 6)
    qrd(B, Q, R)
    assert(rows(Q) == 3 & cols(Q) == 3 & rows(R) == 3 & cols(R) == 2)
    assert(mreldif(Q * R, B) < 1e-12)
    assert(mreldif(Q' * Q, I(3)) < 1e-12)
    assert(abs(norm((3, 4)) - 5) < 1e-12)
    assert(3 * "ab" == "ababab")
    assert(ustrregexm("Hello123", "hello([0-9]+)", 1) == 1)
    assert(ustrregexs(1) == "123")
    class BaseCls {{
        real scalar x
        real scalar getx()
    }}
    real scalar BaseCls::getx() return(this.x)
    class SubCls extends BaseCls {{
        real scalar y
    }}
    sub = SubCls()
    sub.x = 17
    assert(sub.getx() == 17)
end
"#,
            csv_path.display()
        ))
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn unlocked_corpus_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-unlocked-parity-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    // Two ado files both defining a private subroutine `_helper` (must not collide).
    fs::write(
        dir.join("ado_alpha.ado"),
        r#"program define ado_alpha, rclass
    _helper
    return scalar v = r(v)
end
program define _helper, rclass
    return scalar v = 111
end
"#,
    )
    .unwrap();
    fs::write(
        dir.join("ado_beta.ado"),
        r#"program define ado_beta, rclass
    _helper
    return scalar v = r(v)
end
program define _helper, rclass
    return scalar v = 222
end
"#,
    )
    .unwrap();

    let ster_path = dir.join("saved.ster");
    let cat_path = dir.join("sample.txt");
    fs::write(&cat_path, "alpha\nbeta\n").unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r#"
clear
set obs 10
gen x = _n
gen y = 2 * x + mod(_n, 3)
gen g = cond(_n <= 5, 0, 1)
gen w = _n
gen cid = ceil(_n / 2)

* 1. Program-scoped tempvar / marksample auto-drop
program define mk_temp_and_exit
    syntax [if] [in]
    marksample touse
    tempvar extra
    gen `extra' = 99
    assert c(k) == 7
end
mk_temp_and_exit
assert c(k) == 5

* 2. Ado-file-private subroutines
adopath ++ "{ado_dir}"
ado_alpha
assert r(v) == 111
ado_beta
assert r(v) == 222
ado_alpha
assert r(v) == 111

* 3. Empty weight clause []
quietly regress y x []
assert e(N) == 10

* 4. Matrix equation slices
matrix M = (1, 2, 3, 4)
matrix colnames M = eq1:a eq1:b eq2:c eq2:d
matrix S1 = M[1, "eq1:"]
assert colsof(S1) == 2 & S1[1,1] == 1 & S1[1,2] == 2
matrix S2 = M[1, "eq2:"]
assert colsof(S2) == 2 & S2[1,1] == 3 & S2[1,2] == 4

* 5. replay() and _by() with non-empty dataset
program define chk_env, rclass
    return scalar is_rep = replay()
    return scalar is_by = _by()
end
chk_env
assert r(is_rep) == 1 & r(is_by) == 0
chk_env 123
assert r(is_rep) == 0 & r(is_by) == 0
bysort g: gen byte in_by_flag = _by()
assert in_by_flag[1] == 1 & in_by_flag[10] == 1
drop in_by_flag

* 6. ereturn local = expr, ereturn post esample(), ereturn repost, estimates save/use,
*    and clearing stale e_matrices on subsequent regress
program define my_est, eclass
    matrix b = (10, 20)
    matrix colnames b = a b
    matrix V = (1, 0 \ 0, 4)
    matrix colnames V = a b
    matrix rownames V = a b
    tempvar es
    gen byte `es' = _n <= 6
    ereturn post b V, esample(`es')
    ereturn local cmd = "my_est"
    ereturn local tag = "val_" + string(2 + 3)
    ereturn scalar N = 6
end
my_est
assert e(cmd) == "my_est" & e(tag) == "val_5"
count if e(sample)
assert r(N) == 6
estimates store m1
estimates save "{ster}", replace
matrix b2 = (30, 40)
matrix colnames b2 = a b
ereturn repost b = b2
matrix bc = e(b)
assert bc[1,1] == 30 & bc[1,2] == 40
estimates save "{ster}", append
ereturn clear
capture confirm matrix e(b)
assert _rc != 0
estimates restore m1
matrix br = e(b)
assert br[1,1] == 10 & br[1,2] == 20
estimates use "{ster}", number(2)
matrix bu = e(b)
assert bu[1,1] == 30 & bu[1,2] == 40
* Subsequent built-in regress must overwrite e(b)/e(sample) cleanly
quietly regress y x
matrix breg = e(b)
assert colsof(breg) == 2 & abs(breg[1,1] - _b[x]) < 1e-12
count if e(sample)
assert r(N) == 10

* 7. [R] mean (unweighted, over(), fweight, vce(cluster)) and ttesti
quietly mean x y
assert e(N) == 10 & e(df_r) == 9
matrix mb = e(b)
assert abs(mb[1,1] - 5.5) < 1e-12
quietly mean x y, over(g)
assert e(N_over) == 2
matrix mb_o = e(b)
assert colsof(mb_o) == 4 & abs(mb_o[1,1] - 3) < 1e-12 & abs(mb_o[1,2] - 8) < 1e-12
quietly mean x, vce(cluster cid)
assert e(N_clust) == 5 & e(df_r) == 4
quietly ttesti 10 5.5 2.0 5.0
assert abs(r(t) - (5.5 - 5.0) / (2.0 / sqrt(10))) < 1e-10
quietly ttesti 10 5.0 1.0 12 6.0 1.5, unequal
assert r(t) < 0 & r(df_t) > 10 & r(df_t) < 20

* 8. mkf and svmat e(...)
mkf extra_frame
frame extra_frame: assert c(N) == 0
frame drop extra_frame
quietly regress y x
svmat double e(b), names(bcol)
assert abs(bcol1[1] - _b[x]) < 1e-12

* 9. Mata parity: re-entrant stata(), rc preservation, ClassName(n), asarray_*,
*    blockdiag, editvalue, cat, rseed, runiformint, c(), mata drop fn(),
*    range-safe Jacobi SVD & scaled qrd/norm
mata:
    real scalar my_fn(real scalar a) return(a + 1)
    assert(my_fn(4) == 5)
    assert(_stata("mata: my_fn(1, 2)") == 3001)
    assert(_stata("capture mata: my_fn(1, 2)") == 0)
    assert(c("rc") == 3001)

    class Box {{
        real scalar v
    }}
    boxes = Box(3)
    assert(rows(boxes) == 1 & cols(boxes) == 3)
    boxes[1, 2].v = 77
    assert(boxes[1, 2].v == 77)

    A = asarray_create("string", 1)
    asarray(A, "k1", 10)
    asarray(A, "k2", 20)
    loc = asarray_first(A)
    tot = 0
    while (loc != NULL) {{
        tot = tot + asarray_contents(A, loc)
        loc = asarray_next(A, loc)
    }}
    assert(tot == 30)
    assert(eltype(A) == "struct")
    assert(isrealvalues((1, 2, 3)))
    assert(!isrealvalues(("a", "b")))

    BD = blockdiag((1, 2 \ 3, 4), (5))
    assert(rows(BD) == 3 & cols(BD) == 3 & BD[3,3] == 5 & BD[1,3] == 0)
    EV = editvalue((1, 2, 1), 1, 9)
    assert(EV == (9, 2, 9))
    lines = cat("{cat_file}")
    assert(rows(lines) == 2 & lines[1] == "alpha" & lines[2] == "beta")
    assert(strlen(c("tmpdir")) > 0)

    s0 = rseed()
    r1 = runiformint(1, 5, 1, 100)
    rseed(s0)
    r2 = runiformint(1, 5, 1, 100)
    assert(r1 == r2)
    assert(all(r1 :>= 1) & all(r1 :<= 100))

    // Range-safe SVD & QR on tiny (1e-170) and huge (1e155) matrices
    T = 1e-170 * (3, 1 \ 1, 3)
    svd(T, Ut, st, Vtt)
    assert(mreldif(st, 1e-170 * (4 \ 2)) < 1e-12)
    H = 1e155 * (3, 1 \ 1, 3)
    fullsvd(H, Uh, sh, Vth)
    assert(mreldif(sh, 1e155 * (4 \ 2)) < 1e-12)
    qrd(T, Qt, Rt)
    assert(mreldif(Qt * Rt, T) < 1e-12)
    assert(abs(norm(1e-170 * (3, 4)) - 5e-170) < 1e-182)
end
mata drop my_fn()
capture mata: my_fn(1)
assert _rc == 3499
"#,
            ado_dir = dir.display(),
            ster = ster_path.display(),
            cat_file = cat_path.display()
        ))
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave2_corpus_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-wave2-parity-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let csv_path = dir.join("grid.csv");
    fs::write(&csv_path, "hdr,a,b\nr1,10,20\nr2,30,40\nr3,50,60\n").unwrap();
    let log_path = dir.join("cap.log");
    let empty_dta = dir.join("empty.dta");

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r#"
* 1. import delimited rowrange/colrange
import delimited "{csv}", clear varnames(nonames) rowrange(2:3) colrange(2:3)
assert _N == 2 & v1[1] == 10 & v2[2] == 40

* 2. set matsize, rngstate, rmsg, sortseed; c(rngstate) round-trip
set matsize 800
set rmsg off
set sortseed 123
set seed 42
local s0 = c(rngstate)
local u1 = runiform()
set rngstate `s0'
local u2 = runiform()
assert abs(`u1' - `u2') < 1e-15

* 3. drawnorm, cov() and mkmat / putmata / getmata / matlist
matrix S = (1, 0.5 \ 0.5, 1)
drawnorm z1 z2, n(50) cov(S) clear double
assert _N == 50
mkmat z1 z2, matrix(ZMAT)
assert rowsof(ZMAT) == 50 & colsof(ZMAT) == 2
matlist S
matrix BAD = (-1, 0 \ 0, -1)
capture drawnorm b1 b2, n(5) cov(BAD) clear
assert _rc == 506

putmata Z=(z1 z2), replace
mata: Z2 = Z :* 2
getmata z2_out = Z2, force replace double
assert abs(z2_out1[1] - 2 * z1[1]) < 1e-12

* 4. cii (exact Clopper-Pearson proportion & mean t-CI)
quietly cii 100 50
assert abs(r(proportion) - 0.5) < 1e-12 & r(lb) > 0.39 & r(lb) < 0.41 & r(ub) > 0.59 & r(ub) < 0.61
quietly cii 25 10.0 2.0
assert abs(r(mean) - 10.0) < 1e-12 & abs(r(se) - 0.4) < 1e-12

* 5. RNG & distribution functions + strofreal()
clear
set obs 20
gen int ri = runiformint(3, 7)
assert ri >= 3 & ri <= 7
gen double rb = rbeta(2, 5)
assert rb > 0 & rb < 1
gen double rg = rgamma(3, 2)
assert rg > 0
gen int rp = rpoisson(4.5)
assert rp >= 0
assert abs(ibeta(2, 3, invibeta(2, 3, 0.35)) - 0.35) < 1e-10
assert abs(gammap(2.5, invgammap(2.5, 0.4)) - 0.4) < 1e-10
assert strofreal(123) == "123"

* 6. Extended macros (: copy, : r(matrices), : s(macros)) & display _dup() + log capture
local src "hello world"
local dst : copy local src
assert "`dst'" == "hello world"
local duped : display "-" _dup(3) "&" "-"
assert "`duped'" == "-&&&-"
quietly log using "{logf}", text replace name(tlog)
noisily display "LOG_CAPTURED_MARKER_99"
quietly log close tlog
mata: assert(any(strpos(cat("{logf}"), "LOG_CAPTURED_MARKER_99") :> 0))

* 7. in f/l, confirm variable exact, compound quotes in split_qualifiers, egen without spaces,
*    forvalues with spaces around /, recast rc 0 when lossy, datasignature, save emptyok, sum det
clear
set obs 4
gen double x = _n + 0.5
gen str8 s = "u" + string(_n)
replace s = `"a"b"' in f
replace s = "last" in l
assert s[1] == `"a"b"' & s[4] == "last"
capture confirm variable x, exact
assert _rc == 0
capture confirm variable xx, exact
assert _rc != 0
egen g=group(s)
assert g[1] >= 1
recast int x
assert abs(x[1] - 1.5) < 1e-12
quietly summarize x, det
assert !missing(r(p50))
quietly datasignature
local sig1 "`r(datasignature)'"
quietly datasignature
assert "`r(datasignature)'" == "`sig1'"
local acc = 0
forvalues k = 1 / 4 {{
    local acc = `acc' + `k'
}}
assert `acc' == 10
clear
save "{empty_dta}", replace emptyok

* 8. eclass ereturn post + test [eq]var, lincom, nlcom; regress/poisson e(cmdline)/e(offset)/e(wtype)
clear
set obs 20
gen double x = _n
gen double w = 1 + mod(_n, 3)
gen double y = 2 * x + 1 + mod(_n, 2)
gen int cnt = round(abs(x))
quietly regress y x [aw=w], noconstant
assert strpos("`e(cmdline)'", "noconstant") > 0 & "`e(wtype)'" == "aweight"
quietly poisson cnt x, exposure(w)
assert "`e(offset)'" == "ln(w)"

program define mk_e_cells, eclass
    matrix b = (1.5, 2.5)
    matrix colnames b = 2004:2006 2006:2006
    matrix V = (0.04, 0 \ 0, 0.09)
    matrix colnames V = 2004:2006 2006:2006
    matrix rownames V = 2004:2006 2006:2006
    ereturn post b V
end
mk_e_cells
quietly test [2004]2006 = [2006]2006
assert abs(r(chi2) - (1.0 / 0.13)) < 1e-10
quietly lincom _b[2004:2006] - _b[2006:2006]
assert abs(r(estimate) - (-1.0)) < 1e-12
quietly nlcom _b[2006:2006] / _b[2004:2006]
assert abs(el(r(b), 1, 1) - (2.5 / 1.5)) < 1e-10

* 9. simulate with spaces around `=`
program define sim_one, rclass
    return scalar a = 7
    return scalar b = 11
end
quietly simulate va = r(a) vb = r(b), reps(5) : sim_one
assert _N == 5 & va[1] == 7 & vb[5] == 11

* 10. Mata: whitespace after `.`, `mata : expr`, rank(), cond(), lnnormalden(), digamma/trigamma, strofreal(x, fmt)
mata : __sp = 42
mata:
    assert(__sp == 42)
    class SpDot {{
        real scalar v
    }}
    sd = SpDot()
    sd. v = 13
    assert(sd. v == 13)
    A = (1, 2 \ 2, 4)
    assert(rank(A) == 1)
    B = (3, 0 \ 0, 1)
    assert(rank(B) == 2 & abs(cond(B) - 3) < 1e-12)
    assert(abs(lnnormalden(0) - (-0.5 * ln(2 * pi()))) < 1e-12)
    assert(abs(lnnormalden(2, 2, 3) - (-0.5 * ln(2 * pi()) - ln(3))) < 1e-12)
    // digamma(1) = -gamma_Euler, trigamma(1) = pi^2 / 6
    assert(abs(digamma(1) - (-0.5772156649015329)) < 1e-12)
    assert(abs(trigamma(1) - (pi()^2 / 6)) < 1e-12)
    // strofreal(x, "%21.0g") preserves full double precision
    assert(abs(strtoreal(strofreal(15.1626121690225, "%21.0g")) - 15.1626121690225) < 1e-13)
end
"#,
            csv = csv_path.display(),
            logf = log_path.display(),
            empty_dta = empty_dta.display()
        ))
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave3_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!("dodo-wave3-{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let data_dta = dir.join("base.dta");
    let diff_dta = dir.join("diff.dta");
    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(&format!(
            r#"
* 1. Colon-less frame block (Stata 18+), c(frame), confirm [new] frame, Mata st_frameexists()
clear
set obs 3
gen double x = _n
assert c(frame) == "default"
confirm frame default
confirm new frame work
frame create work
confirm frame work
mata: assert(st_frameexists("work") == 1 & st_frameexists("nope") == 0)
frame work {{
    assert c(frame) == "work"
    set obs 2
    gen y = _n * 10
}}
assert c(frame) == "default" & _N == 3
frame work: assert _N == 2 & y[2] == 20
frame drop work

* 2. c(noisily) reflects quiet/noisily context (classroom_interpreter starts quiet)
assert c(noisily) == 0
noisily assert c(noisily) == 1
noisily {{
    assert c(noisily) == 1
    quietly assert c(noisily) == 0
}}

* 3. label define with compound double quotes & space-separated options; : label (varname) #
clear
set obs 2
gen byte g = _n
gen double x = _n
label define gl 1 `"First "quoted""' 2 `"Second"', modify nofix
label values g gl
assert `"`:label (g) 1'"' == `"First "quoted""'
assert `"`:label (g) 2'"' == "Second"
assert `"`:label gl 2'"' == "Second"

* 4. tabulate, gen() attaches variable labels; gen str auto-sizes; confirm <storage_type> variable
tab g, gen(gd)
assert `"`:variable label gd1'"' == `"g==First "quoted""'
assert `"`:variable label gd2'"' == "g==Second"
gen str s = "hello world"
assert s[1] == "hello world"
confirm double variable x
capture confirm double variable g
assert _rc == 7
confirm byte variable g

* 5. use varlist [in] using file, clear; append using after clear; cf; rcof
clear
set obs 5
gen id = _n
gen a = _n * 2
gen b = _n * 3
save "{base}", replace
use id a in 2/4 using "{base}", clear
assert _N == 3 & id[1] == 2 & id[3] == 4 & a[2] == 6
capture confirm variable b
assert _rc == 111
clear
append using "{base}"
assert _N == 5 & b[5] == 15
cf _all using "{base}"
replace b = 999 in 1
save "{diff}", replace
rcof `"cf _all using "{base}""' == 9
replace b = 777 in 2
rcof `"use "{base}""' == 4

* 6. Weighted collapse ([aw=w] & [fw=w]) matching official Stata [D] collapse formulas
clear
input g x w
1 10 1
1 20 3
1 30 0
2 40 2
2 . 5
end
preserve
collapse (mean) mx=x (sum) sx=x (rawsum) rsx=x (count) nx=x (p50) medx=x (iqr) iqrx=x [aw=w], by(g)
assert abs(mx[1] - 17.5) < 1e-12
assert abs(sx[1] - 35.0) < 1e-12
assert abs(rsx[1] - 30.0) < 1e-12
assert nx[1] == 2
assert abs(medx[1] - 20.0) < 1e-12
assert abs(mx[2] - 40.0) < 1e-12 & nx[2] == 1
restore
collapse (mean) mx=x (sum) sx=x (count) nx=x [fw=w], by(g)
assert abs(mx[1] - 17.5) < 1e-12 & abs(sx[1] - 70.0) < 1e-12 & nx[1] == 4

* 7. gsort missing-last semantics (even descending) vs , mfirst; forvalues a/b zero iterations when a > b
clear
input x
2
.
1
.a
end
gsort -x
assert x[1] == 2 & x[2] == 1 & x[3] == . & x[4] == .a
gsort -x, mfirst
assert x[1] == .a & x[2] == . & x[3] == 2 & x[4] == 1
local cnt = 0
forvalues i = 2/1 {{
    local ++cnt
}}
assert `cnt' == 0

* 8. xtset no-arg query & xtset, clear; predict e/u/ue/xbu
clear
input id t y x
1 1 2 1
1 2 4 2
2 1 5 1
2 2 7 2
end
xtset id t
summarize y, meanonly
xtset
assert "`r(panelvar)'" == "id" & "`r(timevar)'" == "t"
quietly xtreg y x, fe
predict double ehat, e
predict double uhat, u
assert abs(ehat[1]) < 1e-10 & abs(uhat[2] - uhat[1]) < 1e-10
xtset, clear
rcof "xtset" == 459

* 9. correlate, covariance & r(C); matrix invsym(); matrix L = ... precedence; compound quotes in matrix expr
clear
input x y
1 2
2 4
3 7
4 8
end
quietly correlate x y, covariance
matrix C = r(C)
assert abs(C[1,1] - (5.0 / 3.0)) < 1e-12
matrix Ci = invsym(C)
matrix I2 = C * Ci
assert abs(I2[1,1] - 1.0) < 1e-10 & abs(I2[1,2]) < 1e-10
matrix L = (1, (`"abc"' == `"abc"'))
assert L[1,1] == 1 & L[1,2] == 1

* 10. input compound quotes, hex floats, extended missings; _pi; strrpos; %12.0g format; return local : extfn; sclass nesting
clear
input str12 s double d byte a
`"hi there"' +1.921fb54442d18X+001 .a
`"ok"' 1.5 .z
end
assert s[1] == "hi there" & abs(d[1] - _pi) < 1e-15 & a[1] == .a & a[2] == .z
assert strrpos("a/b/c", "/") == 4
assert string(0.5684520591, "%12.0g") == ".5684520591"
assert string(1, "banana") == ""

program define _ret_w3, rclass
    local xs `"a "b c" d"'
    return local w2 : word 2 of `xs'
end
_ret_w3
assert "`r(w2)'" == "b c"

program define _sc_inner, sclass
    sreturn local payload "kept"
end
program define _sc_outer, sclass
    sreturn clear
    _sc_inner
end
_sc_outer
assert "`s(payload)'" == "kept"

* 11. Mata binomial/invchi2/qrsolve/st_sview/char/floatround/ext-missing strofreal/inline mata:
mata: a = 1; mata: b = 2
mata:
    assert(a == 1 & b == 2)
    assert(abs(binomial(10, 3, 0.5) - 0.171875) < 1e-12)
    assert(abs(binomialtail(10, 3, 0.5) - (1 - 0.0546875)) < 1e-12)
    assert(abs(binomialp(10, 3, 0.5) - (120 / 1024)) < 1e-12)
    assert(abs(invchi2tail(1, 0.05) - 3.841458820694124) < 1e-6)
    assert(abs(invchi2(2, 1 - exp(-2)) - 4) < 1e-8)
    X = (1, 1 \ 1, 2 \ 1, 3)
    y = (3 \ 5 \ 7)
    beta = qrsolve(X, y)
    assert(abs(beta[1] - 1) < 1e-12 & abs(beta[2] - 2) < 1e-12)
    assert(char((96, 96, 96)) == "```")
    assert(floatround(1/3) == floatround(1/3))
    st_sview(SV, ., "s")
    assert(rows(SV) == 2 & SV[1,1] == "hi there")
    assert(st_vartype(1) == "str12")
    assert(strofreal(.a) == ".a" & strofreal(.z, "%21x") == ".z")
end
"#,
            base = data_dta.display(),
            diff = diff_dta.display()
        ))
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave4_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!("dodo_wave4_test_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
* 1. Case-sensitive variable names ([U] 11.3) and set varabbrev on/off
clear
set obs 3
gen ID = _n
gen id = _n * 10
gen q4_manage = _n * 100
assert ID[2] == 2 & id[2] == 20
assert "`c(varabbrev)'" == "on"
set varabbrev off
assert "`c(varabbrev)'" == "off"
capture label variable q4 "wrong"
assert _rc == 111
local vl : variable label q4_manage
assert `"`vl'"' == ""
set varabbrev on
assert "`c(varabbrev)'" == "on"

* 2. c(changed) tracking across save/use/replace/clear
save "w4_base.dta", replace
assert c(changed) == 0
replace id = 99 in 1
assert c(changed) == 1
save "w4_base.dta", replace
assert c(changed) == 0
use "w4_base.dta"
assert c(changed) == 0

* 3. .dta-persisted char, notes, : char, and Mata st_global("target[cname]")
char define id[source] "src_a.csv"
char define _dta[tag] "wave4"
note id: first note on id
save "w4_chars.dta", replace
use "w4_chars.dta", clear
assert `"`: char id[source]'"' == "src_a.csv"
assert `"`: char _dta[tag]'"' == "wave4"
assert `"`: char id[note0]'"' == "1"
assert `"`: char id[note1]'"' == "first note on id"
mata:
    assert(st_global("id[source]") == "src_a.csv")
    assert(st_global("_dta[tag]") == "wave4")
    st_global("_dta[tag]", "updated")
end
assert `"`: char _dta[tag]'"' == "updated"

* 4. tabulate, sort matcell() matrow() and tabstat, save
clear
set obs 5
gen byte grp = 1 in 1/2
replace grp = 2 in 3/5
gen double x = _n * 2
qui tabulate grp, sort matcell(F) matrow(R)
assert F[1, 1] == 3 & R[1, 1] == 2
assert F[2, 1] == 2 & R[2, 1] == 1
qui tabstat x, by(grp) stat(mean min max) save
mat S1 = r(Stat1)
mat S2 = r(Stat2)
assert abs(S1[1, 1] - 3) < 1e-12 & abs(S2[1, 1] - 8) < 1e-12

* 5. putexcel + multi-sheet export excel, sheetreplace + import excel, describe
putexcel set "w4_book.xlsx", sheet("Overview") replace open
putexcel A1 = "Title", bold
putexcel B1 = 42
putexcel save
qui export excel using "w4_book.xlsx", sheet("Data") sheetreplace firstrow(variables)
import excel using "w4_book.xlsx", describe
assert r(N_worksheet) == 2
assert "`r(worksheet_1)'" == "Overview" & "`r(worksheet_2)'" == "Data"

* 6. merge storage-type widening (str1 + str5 -> str5)
clear
set obs 1
gen str1 code = ""
save "w4_m1.dta", replace
clear
set obs 2
gen str5 code = "k" + string(_n)
gen double val = _n * 5
save "w4_m2.dta", replace
u "w4_m1.dta", clear
qui merge 1:1 code using "w4_m2.dta", gen(_m)
sa "w4_merged.dta", replace
u "w4_merged.dta", clear
assert "`: type code'" == "str5"
assert _N == 3

* 7. destring percent/dpcomma, tostring usedisplayformat (u), %w.0g leading zero
clear
set obs 2
gen str10 p = "45%" in 1
replace p = "50%" in 2
destring p, replace percent
assert abs(p[1] - 0.45) < 1e-12 & abs(p[2] - 0.50) < 1e-12
gen double third = _n / 3
tostring third, replace force u
assert third[1] == ".33333333" & third[2] == ".66666667"

* 8. import delimited bindquote(strict|loose), encoding(latin1|windows-1252), auto-header, outfile/infile
file open h using "w4_l1.csv", write replace
file write h "name" _n "Pe" _char(241) "a" _n
file close h
import delimited using "w4_l1.csv", encoding(latin1) clear
assert name[1] == "Pe" + uchar(241) + "a"
file open h using "w4_ml.csv", write replace
file write h "id,txt" _n `"1,"a"' _n `"b""' _n "2,c" _n
file close h
import delimited using "w4_ml.csv", clear
assert _N == 3
import delimited using "w4_ml.csv", bindquote(strict) clear
assert _N == 2 & txt[1] == "a" + char(10) + "b"
file open h using "w4_num.csv", write replace
file write h "1,2" _n "3,4" _n
file close h
import delimited using "w4_num.csv", clear
assert _N == 2 & v1[1] == 1 & v2[2] == 4
outfile using "w4_out.raw", replace
infile double a double b using "w4_out.raw", clear
assert _N == 2 & a[1] == 1 & b[2] == 4

* 9. ustrregexm look-around, ustrtoname, hex float literals, out-of-range string subscript, syntax string asis
assert ustrregexm("enr_2021.csv", "(?<![0-9])((19|20)[0-9]{2})(?![0-9])") == 1
assert ustrregexs(1) == "2021"
assert ustrtoname("1st col!") == "_1st_col_"
assert abs(+1.0000000000000X+002 - 4) < 1e-12
clear
set obs 2
gen str5 s = "hi"
assert s[0] == "" & s[3] == ""
program define _w4_asis
    syntax [, SKIP(string asis)]
    assert `"`macval(skip)'"' == `""""'
end
_w4_asis, skip("")
discard
_w4_asis, skip("")

* 10. Mata fread raw bytes, strlen vs ustrlen, ascii rowvector, ustrinvalidcnt, strrpos, strtoname, invibeta, st_vlload, st_select, elementwise ustrregexm
clear
set obs 4
gen double x = _n
label define lbl 1 "one" 2 "two"
label values x lbl
mata:
    fh = fopen("w4_l1.csv", "r")
    buf = fread(fh, 1024)
    fclose(fh)
    assert(ustrinvalidcnt(buf) == 1)
    b = ascii(buf)
    assert(cols(b) == strlen(buf) & any(b :== 241))
    assert(strrpos("a/b/c", "/") == 4)
    assert(strtoname("1a b") == "_1a_b")
    assert(abs(invibeta(2, 3, 0.5) - 0.38572757) < 1e-5)
    assert(abs(invibetatail(2, 3, 0.5) - 0.38572757) < 1e-5)
    st_vlload("lbl", vals, txts)
    assert(rows(vals) == 2 & vals[2] == 2 & txts[2] == "two")
    st_view(X = ., ., "x")
    st_select(S = ., X, X :> 2)
    assert(rows(S) == 2 & S[1] == 3 & S[2] == 4)
    sv = ("a1" \ "bb" \ "c9")
    m = ustrregexm(sv, "[0-9]")
    assert(rows(m) == 3 & m[1] == 1 & m[2] == 0 & m[3] == 1)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave5_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-wave5-parity-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
* 1. tsset r(tdelta)/r(unit1), tsappend, tsreport, characteristic sync
clear
set obs 4
gen int id = cond(_n <= 2, 1, 2)
gen int t = cond(mod(_n, 2) == 1, 2020, 2021)
format t %ty
xtset id t
assert "`r(panelvar)'" == "id" & "`r(timevar)'" == "t" & r(tdelta) == 1 & "`r(unit1)'" == "y"
keep if id == 1
tsset t
tsset
assert "`r(panelvar)'" == "" & "`r(timevar)'" == "t" & r(tdelta) == 1
tsreport
assert r(N_gaps) == 0 & r(N_obs) == 2
tsappend, add(3)
assert _N == 5 & t[5] == 2024

* 2. split, levelsof matrow(), merge force, predict stdp, ereturn hidden
clear
set obs 4
gen str20 s = "a_1" in 1
replace s = "b_2" in 2
replace s = "c_3" in 3
replace s = "d_4" in 4
split s, parse("_") gen(part)
assert part1[1] == "a" & part2[4] == "4"
gen double x = _n
gen double y = 2 + 3 * x + cond(mod(_n, 2) == 0, 1, -1)
levelsof x, matrow(Mlev)
assert rowsof(Mlev) == 4 & Mlev[4, 1] == 4
regress y x
predict double se_xb, stdp
assert se_xb[1] > 0 & abs(se_xb[1] - se_xb[4]) < 1e-10
program define _w5_ehid, eclass
    ereturn post
    ereturn hidden scalar hs = 42
    ereturn hidden local hl "secret"
end
_w5_ehid
assert e(hs) == 42 & "`e(hl)'" == "secret"

* 3. margins expression(...) & post
clear
set obs 20
gen double x = _n / 5
gen double y = 1 + 0.5 * x + 0.05 * sin(_n)
regress y x
scalar fac = 1.2
margins, dydx(x) expression(exp(xb()) * scalar(fac)) post
assert abs(e(b)[1, 1] - r(b)[1, 1]) < 1e-12
assert e(b)[1, 1] > 0

* 4. Unquoted macro whitespace collapsing & $1/$2 global macro boundary
local spaced a   b    c
assert "`spaced'" == "a b c"
local quoted "a   b"
assert "`quoted'" == "a   b"
assert ustrregexra("2020q1", "^([0-9]{4})([q])([0-9]+)$", "$1-$2$3") == "2020-q1"

* 5. Multi-cell putexcel, formatting-only putexcel, import excel cellrange & ragged CSV
putexcel set "w5_multi.xlsx", replace
putexcel A1, bold
putexcel B2 = "id" C2 = 2020 D2 = 2021
putexcel B3 = "X" C3 = 10 D3 = 20
putexcel save
import excel using "w5_multi.xlsx", cellrange(B2:D3) allstring clear
assert _N == 2 & B[1] == "id" & D[2] == "20"
import excel using "w5_multi.xlsx", cellrange(:D3) allstring clear
assert _N == 2 & C[1] == "2020"
file open fh using "w5_ragged.csv", write replace
file write fh "Title" _n "a;b;c" _n "1;2;3" _n
file close fh
import delimited using "w5_ragged.csv", delimiters(";") varnames(nonames) stringcols(_all) clear
assert _N == 3 & v3[2] == "c" & v3[3] == "3"

* 6. Mata: st_view writeback, polyroots, transmorphic vec, date funcs, tokens(s, pchars), ustrfrom/ustrto, st_isname, st_dropobsif, st_sdata(.,.), fwrite, %t sprintf, select/selectindex empty
clear
set obs 4
gen double v = _n * 10
gen str10 sv = "r" + strofreal(_n)
mata:
    st_view(V = ., ., "v")
    V[., .] = V[4..1, .]
    assert(st_data(1, "v") == 40 & st_data(4, "v") == 10)
    r = polyroots((6, -5, 1))
    assert(cols(r) == 2 & abs(max(abs(r)) - 3) < 1e-10 & abs(min(abs(r)) - 2) < 1e-10)
    assert(rows(vec(("a", "b" \ "c", "d"))) == 4)
    d0 = mdy(1, 15, 2020)
    assert(year(d0) == 2020 & month(d0) == 1 & day(d0) == 15 & quarter(d0) == 1)
    assert(ym(2020, 3) == monthly("2020m3", "YM"))
    assert(yq(2020, 2) == quarterly("2020q2", "YQ"))
    assert(yh(2020, 2) == halfyearly("2020h2", "YH"))
    assert(sprintf("%tq", yq(2020, 2)) == "2020q2")
    assert(strofreal(d0, "%tdCCYY-NN-DD") == "2020-01-15")
    t = tokens("a b" + char(9) + "c", char(9))
    assert(cols(t) == 3 & t[1] == "a b" & t[2] == char(9) & t[3] == "c")
    assert(st_isname("ok_1") == 1 & st_isname("if") == 0 & st_isname("1bad") == 0)
    assert(rows(selectindex(0)) == 0 & cols(selectindex(0)) == 0)
    assert(rows(select(1, 0)) == 0 & cols(select(1, 0)) == 0)
    G = st_sdata(., .)
    assert(rows(G) == 4 & cols(G) == 2)
    st_dropobsif((1 \ 0 \ 0 \ 1))
    assert(st_nobs() == 2)
    raw = ustrto("café", "latin1", 1)
    assert(ustrfrom(raw, "latin1", 1) == "café")
    fo = fopen("w5_bin.txt", "w")
    fwrite(fo, raw)
    fclose(fo)
    fi = fopen("w5_bin.txt", "r")
    got = fread(fi, 64)
    fclose(fi)
    assert(ustrfrom(got, "latin1", 1) == "café")
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave6_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-wave6-parity-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
* 1. %0w.df zero-padding, %w.0g scientific/decimal precision, clock(), value-label literals
assert string(9, "%02.0f") == "09"
assert string(-5, "%04.0f") == "-005"
assert string(0.05142755061388016, "%12.0g") == ".0514275506"
assert string(2.104702389e-6, "%12.0g") == "2.10470e-06"
assert clock("01:02:03", "hms") == ((1 * 60 + 2) * 60 + 3) * 1000
assert clock("01jan1960 00:00:05", "DMYhms") == 5000

clear
set obs 2
gen int foreign = _n - 1
label define origin 0 "Domestic" 1 "Foreign"
label values foreign origin
count if foreign == "Domestic":origin
assert r(N) == 1
count if foreign == "Foreign":origin
assert r(N) == 1
assert "`: label origin 0, strict'" == "Domestic"
assert "`: label origin 99, strict'" == ""

* 2. label variable 80-char truncation, import excel firstrow variable labels
local longlbl = "a" * 100
label variable foreign "`longlbl'"
assert strlen("`: variable label foreign'") == 80
export excel using "w6_lbl.xlsx", firstrow(variables) replace
import excel using "w6_lbl.xlsx", firstrow clear
assert "`: variable label foreign'" == "foreign"

* 3. unab rc 111 on zero matches, tokenize parse(",") whitespace trimming, tostring default %12.0g & empty format()
capture unab nope : _cx*
assert _rc == 111
tokenize "a, b c, d", parse(",")
assert "`1'" == "a" & "`2'" == "," & "`3'" == "b c" & "`4'" == "," & "`5'" == "d"
clear
set obs 1
gen double z = 0.05142755061388016
tostring z, replace format()
assert z[1] == ".0514275506"

* 4. bracketed matrix literals, ereturn scalar name=val without spaces, ereturn matrix without '='
matrix B = [1, 2 \ 3, 4]
assert B[1, 1] == 1 & B[2, 2] == 4
program define _w6_eret, eclass
    matrix M = [10, 20]
    ereturn post
    ereturn scalar N_group= 7
    ereturn matrix M M
end
_w6_eret
assert e(N_group) == 7
matrix E = e(M)
assert E[1, 2] == 20

* 5. xtset r(balanced) & r(imin)/r(imax), ex abbreviation, cls, cscript
clear
set obs 4
gen int id = cond(_n <= 2, 1, 2)
gen int t = cond(mod(_n, 2) == 1, 2000, 2001)
xtset id t
assert "`r(balanced)'" == "strongly balanced" & r(imin) == 1 & r(imax) == 2
drop in 4
xtset id t
assert "`r(balanced)'" == "unbalanced"
cls
program define _w6_ex
    ex 0
end
_w6_ex

* 6. Mata: pathisabs, pathisurl, pathsplit, panelstats (1x4), st_data duplicate vars, uninitialized out-params
clear
set obs 4
gen double y = _n
gen double g = cond(_n <= 2, 1, 2)
mata:
    assert(pathisabs("/tmp/a.do") == 1 & pathisabs("rel/a.do") == 0)
    assert(pathisurl("https://example.com") == 1 & pathisurl("/tmp/x") == 0)
    pathsplit("/tmp/sub/file.do", d = "", f = "")
    assert(d == "/tmp/sub" & f == "file.do")
    D = st_data(., "y g g")
    assert(cols(D) == 3 & D[1, 2] == D[1, 3])
    info = panelsetup(D, 2)
    ps = panelstats(info)
    assert(rows(ps) == 1 & cols(ps) == 4 & ps[1, 1] == 2 & ps[1, 2] == 4 & ps[1, 3] == 2 & ps[1, 4] == 2)
    void _w6_out(real scalar a, real scalar b) {
        b = a * 3
    }
    _w6_out(7, out_uninit)
    assert(out_uninit == 21)
end
cscript w6_cert
"#,
        )
        .unwrap();
    assert!(interp.dataset.is_none());

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave7_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-wave7-parity-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
* 1. generate on 0-observation dataset after clear, compress [varlist], nocoalesce, order wildcards
clear
generate str20 text = ""
generate double num = .
assert _N == 0 & c(k) == 2 & c(width) == 28
set obs 3
replace text = "a" in 1
replace text = "bb" in 2
replace text = "ccc" in 3
replace num = _n
compress num, nocoalesce
assert "`: type num'" == "byte"
gen double key1 = _n
gen double key2 = _n * 10
order text key* num
desc, varlist
assert "`r(varlist)'" == "text key1 key2 num"

* 2. Stata 16-19 frames: frame put, frlink (1:1 & m:1), frget (varlist & new=old)
clear
set obs 4
gen int id = cond(_n <= 2, 1, 2)
gen int obs_id = _n
frame put id if _n == 1 | _n == 3, into(lookup)
frame lookup: gen str10 lbl = cond(id == 1, "Alpha", "Beta")
frame lookup: gen int _priv = id * 100
frlink m:1 id, frame(lookup) generate(lnk)
assert r(unmatched) == 0 & r(matched) == 4
frget lbl, from(lnk)
assert lbl[1] == "Alpha" & lbl[4] == "Beta"
frget priv_copy = _priv, from(lnk)
assert priv_copy[1] == 100 & priv_copy[3] == 200
frame drop lookup

* 3. matrix A[r, c] = B submatrix replacement
matrix M = J(2, 3, 0)
matrix M[2, 1] = (10, 20, 30)
assert M[2, 1] == 10 & M[2, 2] == 20 & M[2, 3] == 30

* 4. ustrnormalize (NFC/NFD/NFKC), ustrinvalidcnt, storage limit functions, set dp
assert ustrnormalize("e" + uchar(769), "nfc") == "é"
assert strlen(ustrnormalize("É", "nfd")) > strlen("É")
assert ustrnormalize("ﬁ", "nfkc") == "fi"
assert ustrinvalidcnt("ok") == 0
assert maxbyte() == 100 & minbyte() == -127 & maxlong() == 2147483620
set dp period
assert "`c(dp)'" == "period"

* 5. Case-sensitive `program Drop`, macro-prefixed blocks, `\\` macro escape ([U] 18.3.10)
program Drop
    args out
    c_local `out' "from_Drop"
end
Drop res_drop
assert "`res_drop'" == "from_Drop"
local qprefix "quietly"
local acc = 0
`qprefix' foreach k in 1 2 3 {
    local acc = `acc' + `k'
}
assert `acc' == 6
local tag "footnotesize"
local esc `"\\`tag' \`tag'"'
assert `"`esc'"' == "\footnotesize `tag'"

* 6. Mata: st_vlmap, udstrlen, %#uds sprintf
clear
set obs 2
gen int f = _n - 1
label define orig 0 "Dom" 1 "For"
label values f orig
mata:
    m = st_vlmap("orig", (0 \ 1 \ 9))
    assert(m[1] == "Dom" & m[2] == "For" & m[3] == "")
    assert(udstrlen("abc") == 3)
    assert(sprintf("%5uds", "hi") == "   hi")
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn query_born_stores_date_in_s1() {
    let dir = std::env::temp_dir().join(format!("dodo_query_born_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
qui query born
assert "$S_1" == "24064"
assert td(19nov2025) == 24064
assert cond($S_1 < td(16oct2019), 0, 1) == 1
global S_1 "old"
query born
assert "$S_1" == "24064"
qui query memory
assert "$S_1" == "24064"
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn mata_function_declared_with_organization_only() {
    let dir = std::env::temp_dir().join(format!("dodo_mata_org_return_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
mata:
matrix double_it(matrix X) {
    return(2 * X)
}
A = double_it((1,2))
assert(A == (2,4))
end
"#).unwrap();
    for org in ["matrix", "vector", "rowvector", "colvector", "scalar"] {
        interp.exec_snippet(&format!(
            "mata:\n{org} f(X) return(X)\nA = f(3)\nassert(A == 3)\nend"
        )).unwrap();
    }
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn windows_verbatim_prefix_stripped_from_pwd_and_paths() {
    assert_eq!(
        strip_windows_verbatim_prefix(PathBuf::from(r"\\?\C:\Users\me\proj")),
        PathBuf::from(r"C:\Users\me\proj")
    );
    assert_eq!(
        strip_windows_verbatim_prefix(PathBuf::from(r"\\?\C:\Users\me\proj/sub/child.do")),
        PathBuf::from(r"C:\Users\me\proj/sub/child.do")
    );
    assert_eq!(
        strip_windows_verbatim_prefix(PathBuf::from(r"\\?\UNC\server\share\dir")),
        PathBuf::from(r"\\server\share\dir")
    );
    assert_eq!(
        strip_windows_verbatim_prefix(PathBuf::from(r"\\?\Volume{123}\foo")),
        PathBuf::from(r"\\?\Volume{123}\foo")
    );
    assert_eq!(
        strip_windows_verbatim_prefix(PathBuf::from("/tmp/proj")),
        PathBuf::from("/tmp/proj")
    );

    let dir = std::env::temp_dir().join(format!("dodo_pwd_verbatim_{}", std::process::id()));
    let sub = dir.join("sub");
    fs::create_dir_all(&sub).unwrap();
    fs::write(sub.join("child.do"), "global ran_child 1\n").unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
global root "`c(pwd)'"
assert strpos("$root", "\\?\") != 1
do "$root/sub/child.do"
assert "$ran_child" == "1"
"#,
        )
        .unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn regress_collinearity_omission_order_matches_stata_hierarchy() {
    let dir = std::env::temp_dir().join(format!("dodo_reg_collin_order_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 48
gen g = 1 + mod(_n-1, 2)
gen p = 1 + mod(floor((_n-1)/2), 2)
gen id = 1 + mod(_n-1, 12)
replace g = 1 + (id > 6)
gen v = mod(_n*7, 11) + 2*(g==2)
gen y = mod(_n*13, 17) + v
regress y i.p#i.g i.id v, vce(cluster id)
assert abs(e(r2) - 0.3870) < 1e-3
assert abs(_b[v] - 0.8507822) < 1e-6
assert _b[1.p#2.g] == 0
assert _se[1.p#2.g] == 0
assert _b[2.p#1.g] == 0
assert _se[2.p#1.g] == 0
assert _b[2.p#2.g] == 0
assert _se[2.p#2.g] == 0
forvalues k = 2/12 {
    assert _se[`k'.id] > 0
}

// Plain left-to-right order is still preserved among main effects.
clear
set obs 20
gen x1 = _n
gen x2 = x1
gen y = 2*x1 + mod(_n, 3)
regress y x1 x2
assert _se[x1] > 0
assert _b[x2] == 0
assert _se[x2] == 0

// With constant and bn.g, the last level is omitted.
clear
set obs 20
gen g = 1 + mod(_n, 2)
gen x = _n
gen y = x + g + mod(_n, 3)
regress y x bn.g
assert _se[1.g] > 0
assert _b[2.g] == 0
assert _se[2.g] == 0
"#,
        )
        .unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn twoway_same_var_for_y_and_x() {
    let dir = std::env::temp_dir().join(format!("dodo_twoway_same_var_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 5
gen x = _n
gen y = _n + 1
twoway (scatter x x), name(x, replace)
graph combine x
twoway (line x x)
twoway (connected x x)
twoway (rcap y x x)
"#,
        )
        .unwrap();
    assert!(interp.named_graphs.contains_key("x"));
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn gui_noop_graph_combine_registers_placeholders_and_skips_missing() {
    let dir = std::env::temp_dir().join(format!("dodo_gui_noop_gc_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut noop_interp = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: true,
        username: "tester".to_string(),
        quiet: false,
        stata_version: StataVersion::V19,
        allow_gui_noop: true,
        sandbox: false,
        max_obs: 100_000,
        max_loop_iters: 100_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: true,
    });
    noop_interp
        .exec_snippet(
            r#"
clear
set obs 20
gen x = _n
gen y = mod(_n, 7)
foreach v in x y {
  twoway (rcap y x x) (connected y x), title("`v'") name(`v', replace)
}
graph combine x y
twoway (pcarrow y x y x), name(g1, replace)
graph combine g1
graph combine nonexistent
"#,
        )
        .unwrap();
    assert!(noop_interp.named_graphs.contains_key("x"));
    assert!(noop_interp.named_graphs.contains_key("y"));
    assert!(noop_interp.named_graphs.contains_key("g1"));

    let mut strict_interp = classroom_interpreter(dir.clone());
    let err = strict_interp
        .exec_snippet("graph combine nonexistent")
        .unwrap_err();
    assert_eq!(crate::errors::error_to_rc(&err), 111, "unexpected error: {err}");
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn dasp_and_poverty_compatibility_issue39() {
    let dir = std::env::temp_dir().join(format!("dodo_issue39_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
// 1. svy: ratio (with and without over() and subpop()), verified against
//    direct Taylor-linearized PSU scores.
clear
set obs 40
gen psu = ceil(_n / 4)
gen s = 1 + (psu > 6)
gen w = 1 + mod(_n * 3, 5)
gen double y = mod(_n * 7, 13) + _n / 10
gen double x = 1 + mod(_n * 5, 7)
gen g = 1 + (_n > 20)
svyset psu [pweight = w], strata(s)

svy: ratio y/x
assert "`e(cmd)'" == "ratio"
assert "`e(prefix)'" == "svy"
assert "`e(wvar)'" == "w"
assert "`e(wtype)'" == "pweight"
assert "`e(wexp)'" == "= w"
assert "`e(vce)'" == "linearized"
assert e(N) == 40
assert e(N_strata) == 2
assert e(N_psu) == 10
assert e(df_r) == 8
scalar r_est = e(b)[1,1]
scalar r_se = sqrt(e(V)[1,1])
assert abs(r_est - _b[_ratio_1]) < 1e-12
assert abs(r_se - _se[_ratio_1]) < 1e-12

// Verify ratio point estimate against svy: total y and svy: total x.
qui svy: total y
scalar ty = e(b)[1,1]
qui svy: total x
scalar tx = e(b)[1,1]
assert abs(r_est - ty / tx) < 1e-10

// Verify ratio with named spec, over(), and subpop().
svy: ratio (myrat: y/x), over(g)
assert colsof(e(b)) == 2
assert "`e(over)'" == "g"
assert e(N_over) == 2
assert "`e(namelist)'" == "myrat"
assert abs(e(V)[1,2] - e(V)[2,1]) < 1e-12
scalar rg2 = e(b)[1,2]

svy, subpop(if g == 2): ratio (myrat: y/x)
assert colsof(e(b)) == 1
assert abs(e(b)[1,1] - rg2) < 1e-10
assert e(N_sub) == 20

// 2. set tracedepth and c(tracedepth)
set tracedepth 5
assert c(tracedepth) == 5
set traceexpand on
set tracesep off
set traceindent on
set tracenumber on
set tracehilite "hello"

// 3. Extended macro functions (data label, label maxlength, permname,
//    constraint, sysdir, adosubdir, all, properties, colnumb, tsnorm, list scope)
label data "Synthetic poverty survey"
local dlabel : data label
assert "`dlabel'" == "Synthetic poverty survey"
label define grplbl 1 "Rural" 2 "Urban area"
label values g grplbl
local ml1 : label grplbl maxlength
local ml2 : label (g) maxlength
assert `ml1' == 10
assert `ml2' == 10
local ml3 : la grplbl 1
assert "`ml3'" == "Rural"
local pn : permname y
assert "`pn'" == "y1"
local pn8 : permname verylongvarnamehere, length(8)
assert "`pn8'" == "verylong"
constraint define 1 x = 0
local c1 : constraint 1
assert "`c1'" != ""
local cdir : constraint dir
assert "`cdir'" == "1"
local adir : adosubdir "ifgt.ado"
assert "`adir'" == "i"
local sdir : sysdir PLUS
assert "`sdir'" != ""
local prop : properties regress
assert strpos("`prop'", "svyr") > 0
global DODO_TEST_G1 "abc"
local ag : all globals "DODO_TEST_*"
assert "`ag'" == "DODO_TEST_G1"
scalar dodo_s1 = 42
scalar dodo_s2 = "hi"
local ans : all numeric scalars "dodo_s*"
local ass : all string scalars "dodo_s*"
assert "`ans'" == "dodo_s1"
assert "`ass'" == "dodo_s2"
matrix M = (1, 2 \ 3, 4)
matrix colnames M = c1 c2
matrix rownames M = r1 r2
local cn : colnumb M c2
local rn : rownumb M r2
assert `cn' == 2
assert `rn' == 2
local ts1 : tsnorm l.ldl.y, varname
assert "`ts1'" == "L3D.y"
local ulen : ustrlen local dlabel
assert `ulen' == 24
local la "a b a c"
local lb "c b a"
local lu : list uniq local la
assert "`lu'" == "a b c"
local lpos : list posof "c" in local lu
assert `lpos' == 3
local leq : list lu == lb
local leq_strict : list lu === lb
assert `leq' == 1
assert `leq_strict' == 0
assert `: isalias y' == 0

// 4. Single-line prefixed `if` (povdeco, bygroup() pattern)
capture unknown_cmd_xyz
qui if _rc != 0 local caught_rc = 1
assert "`caught_rc'" == "1"
qui if 1 == 1 display "hidden"
qui if 1 == 0 if 1 == 1 local should_not = 1
assert "`should_not'" == ""

// 5. Stata 5 `parse` command syntax parsing (poverty.ado pattern)
capture program drop my_pov_test
program define my_pov_test, rclass
    version 5.0
    local varlist "req ex min(1) max(1)"
    loc if "opt"
    loc in "opt"
    loc weight "fweight aweight"
    loc options "Line(real -1) All"
    parse "`*'"
    return local varlist "`varlist'"
    return local line "`line'"
    return local all "`all'"
    return local weight "`weight'"
    return local if "`if'"
end
my_pov_test y if g == 1, line(5.5) all
assert "`r(varlist)'" == "y"
assert abs(`r(line)' - 5.5) < 1e-10
assert "`r(all)'" == "all"
"#,
        )
        .unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn import_sas_error_handling() {
    let dir = std::env::temp_dir().join(format!("dodo_import_sas_err_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
capture import sas using "does_not_exist.sas7bdat", clear
assert _rc == 601
capture import sas using "does_not_exist.sas7bdat"
assert _rc == 4
capture import sas using "does_not_exist.sas7bdat", clear case(bogus)
assert _rc == 198
capture import sas using "does_not_exist.sas7bdat", clear bcat(labels)
assert _rc == 601
"#,
        )
        .unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn wave8_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo-wave8-parity-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
* 1. mata which <fn>() (found -> rc 0, missing -> rc 111), _st_varindex("") -> missing scalar, strmatch(), tokenqchars()
clear
set obs 4
gen double y = _n
gen double x = _n * 2
gen double z = _n * 3
label define ylbl 1 "One" 2 "Two"
label values y ylbl
assert "`: value l y'" == "ylbl"
assert _bylastcall() == 1 & _byindex() == 1

mata:
    real scalar _w8_fn(real scalar a) return(a + 1)
end
mata mata which _w8_fn()
capture mata mata which _w8_does_not_exist()
assert _rc == 111

mata:
    w = _st_varindex("")
    assert(rows(w) == 1 & cols(w) == 1 & missing(w) == 1)
    assert(strmatch("hello_world", "hello*") == 1 & strmatch("hello", "world*") == 0)
    t = tokeninit(" ", ",", (`""""', "''"))
    assert(cols(tokenqchars(t)) == 2)
    tokenqchars(t, (`""""'))
    assert(cols(tokenqchars(t)) == 1)
end

* 2. _iv_parse, fvexpand, fvrevar, _rmcollright, marksample nov, _qreg alias
_iv_parse y x (z = x) if y > 0, robust
assert "`s(lhs)'" == "y" & "`s(exog)'" == "x" & "`s(endog)'" == "z" & "`s(inst)'" == "x"
fvexpand y c.x
assert "`r(varlist)'" == "y c.x" & "`r(fvops)'" == "true"
fvrevar c.x z
assert "`r(varlist)'" == "x z"
_rmcollright x z
program define _w8_ms
    syntax varlist
    marksample touse, nov
    assert `touse'[1] == 1
end
_w8_ms y x

clear
set obs 20
gen double x = _n
gen double y = 2 + 3 * x + cond(mod(_n, 2) == 0, 1, -1)
_qreg y x, quantile(0.5)
assert abs(_b[x] - 3) < 0.2
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave9_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!("dodo_wave9_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());

    interp
        .exec_snippet(
            r#"
clear
set obs 10
gen double x = _n
gen byte g = _n > 5

* 1. Case-sensitive programs (foo vs FOO), prog abbreviation, capt n prefix
prog _w9_case, rclass
    return scalar v = 1
end
prog _W9_CASE, rclass
    return scalar v = 2
end
_w9_case
assert r(v) == 1
_W9_CASE
assert r(v) == 2
capt n assert 1 == 1
assert _rc == 0
capt n assert 1 == 2
assert _rc == 9

* 2. gettoken remainder preserves leading whitespace, c() creturns & d(...) literals
local s "extract x y"
gettoken cmd rest : s, parse(", ")
assert "`cmd'" == "extract"
assert "`rest'" == " x y"
assert c(maxiter) == 300
assert c(max_matsize) == 11000
assert d(13jul2021) < d(`c(born_date)')

* 3. _get_eformopts, _vce_parserun, _nobs, _fv_check_depvar, total, return list
_get_eformopts, eformopts(or extraopt)
assert "`s(opt)'" == "or" & "`s(options)'" == "extraopt"
_vce_parserun regress : x, robust
assert "`s(exit)'" == ""
_nobs g, min(1)
assert r(N) == 5
_fv_check_depvar x
capture _fv_check_depvar i.g
assert _rc == 198
total x
assert abs(_b[x] - 55) < 1e-10
return list

* 4. Matrix extended macro abbreviations (rown/coln)
matrix M = (1, 2 \ 3, 4)
matrix rownames M = r1 r2
matrix colnames M = c1 c2
local rn : rown M
local cn : coln M
assert "`rn'" == "r1 r2" & "`cn'" == "c1 c2"

* 5. Mata: findexternal("fn()"), convolve(), factorial(), st_subview(), st_tempname(n),
*    numeric selectvar in st_data(), nested tokeninit(" ", "", "()") + independent tokenset,
*    compound quotes in tokens(), J(r, c, PMat), makesymmetric/_makesymmetric, _editvalue, optimize()
mata:
    real scalar _w9_add1(real scalar a) return(a + 1)
    assert(findexternal("_w9_add1()") != NULL)
    assert(findexternal("_w9_no_such_fn()") == NULL)
    assert((*findexternal("_w9_add1()"))(41) == 42)

    assert(convolve((1 \ 2 \ 3), (4 \ 5)) == (4 \ 13 \ 22 \ 15))
    assert(factorial(5) == 120)
    assert(cols(st_tempname(3)) == 3)

    // Numeric selectvar in st_data()
    y_hi = st_data(., "x", st_varindex("g"))
    assert(rows(y_hi) == 5 & sum(y_hi) == 40)

    // st_subview
    st_view(V, ., "x")
    st_subview(Vs, V, (2 \ 4 \ 6), .)
    assert(rows(Vs) == 3 & sum(Vs) == 12)

    // Nested tokeninit(" ", "", "()") & independent tokenset
    t1 = t2 = tokeninit(" ", "", "()")
    tokenset(t1, "(a b) x")
    tokenset(t2, "(a b(1)) (c d(2))")
    assert(tokenget(t1) == "(a b)")
    assert(tokenget(t1) == "x")
    assert(tokenget(t2) == "(a b(1))")
    assert(tokenget(t2) == "(c d(2))")

    // tokens() strips compound double quotes
    tk = tokens(`"`"price mpg"' weight"')
    assert(cols(tk) == 2 & tk[1] == "price mpg" & tk[2] == "weight")

    // J() on PMat, makesymmetric/_makesymmetric, _editvalue
    P = (&y_hi, &Vs)
    PJ = J(1, 2, P)
    assert(cols(PJ) == 4)
    A = (1, 9 \ 2, 3)
    _makesymmetric(A)
    assert(A[1,2] == 2)
    _editvalue(A, 2, 7)
    assert(A[1,2] == 7 & A[2,1] == 7)

    // optimize() d2 minimization of (p - 3)^2
    void _w9_quad(real scalar todo, real rowvector p, real scalar target, real scalar v, real rowvector g, real matrix H) {
        real scalar d
        d = p[1] - target
        v = d * d
        if (todo >= 1) g = 2 * d
        if (todo >= 2) H = 2
    }
    S = optimize_init()
    optimize_init_which(S, "min")
    optimize_init_evaluatortype(S, "d2")
    optimize_init_evaluator(S, &_w9_quad())
    optimize_init_params(S, (0))
    optimize_init_argument(S, 1, 3.5)
    pstar = optimize(S)
    assert(abs(pstar[1] - 3.5) < 1e-8 & optimize_result_converged(S) == 1)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave10_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave10_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 10
gen id = _n
gen g = cond(_n <= 5, 1, 2)
gen x = _n * 2
gen y = 3 * x + g

* 1. c(type), plural(), Ftail(), lookahead regex, : set type, : sortedby (0-based), gsort + sortpreserve
assert "`c(type)'" == "float"
local ty : set type
assert "`ty'" == "float"
assert plural(1, "horse") == "horse"
assert plural(3, "horse") == "horses"
assert plural(-1, "horse") == "horse"
assert plural(2, "glass", "+es") == "glasses"
assert plural(2, "abcdefg", "-efg") == "abcd"
assert plural(1, "group", "groups") == "group"
assert plural(3, "group", "groups") == "groups"
assert abs(Ftail(2, 10, 4.102821) - 0.05) < 1e-4
assert regexm("* require 2.50", "^\* require (?=[0-9])(.*)$") == 1
assert regexs(1) == "2.50"

sort id
local sb : sortedby
assert "`sb'" == "id"
sort g id
local sb2 : sortedby
assert "`sb2'" == "g id"

program define _w10_sp, sortpreserve
    gsort -x
    local inner_sb : sortedby
    assert "`inner_sb'" == ""
    assert x[1] == 20
end
_w10_sp
assert x[1] == 2
local sb_after : sortedby
assert "`sb_after'" == "g id"

* 2. Adjacent options without whitespace, tab after else, empty macro `'
program define _w10_adj
    syntax, First(integer) Second(integer)
    assert `first' == 7 & `second' == 9
end
_w10_adj, first(7)second(9)
if (0) {
    assert 0
}
else	local tab_ok = 1
assert `tab_ok' == 1
local empty_ref = "`'"
assert "`empty_ref'" == ""

* 3. opts_exclusive, unopvarlist, _ms_parse_parts, _ms_findomitted, : rowsof / : colsof, matrix accum
opts_exclusive "a "
capture opts_exclusive "a b"
assert _rc == 184
unopvarlist i.g c.x
assert "`r(varlist)'" == "g x"
_ms_parse_parts 2b.g
assert "`r(type)'" == "factor" & "`r(name)'" == "g" & r(base) == 1
matrix M = (1, 2, 3 \ 4, 5, 6)
local nr : rowsof M
local nc : colsof M
assert `nr' == 2 & `nc' == 3
matrix accum A = x y if g == 1, nocon
assert r(N) == 5
assert abs(A[1,1] - (4 + 16 + 36 + 64 + 100)) < 1e-8

* 4. Class arrays (.arr = {}, .Arrpush, .arrnels, [i]) and sreturn list
.w10a = {}
.w10a.Arrpush alpha
.w10a.Arrpush beta = 2
assert `.w10a.arrnels' == 2
assert "`.w10a[1]'" == "alpha"
assert "`.w10a[2]'" == "beta = 2"
.w10a.Arrpop
assert `.w10a.arrnels' == 1
.w10a.Arrdropall
assert `.w10a.arrnels' == 0

* 5. Mata: rename, inheritance super.method(), swap(X=., y), [|2x1|] range, edittozerotol, diag0cnt, strproper
mata:
    _w10_orig = (10 \ 20 \ 30 \ 40)
    box = (2 \ 3)
    sub = _w10_orig[|box|]
    assert(rows(sub) == 2 & cols(sub) == 1 & sub[1] == 20 & sub[2] == 30)

    assert(edittozerotol((1e-12, 0.5), 1e-9) == (0, 0.5))
    assert(diag0cnt((1, 0 \ 0, 0)) == 1)
    assert(strproper("hello world") == "Hello World")

    class _W10Base {
        real scalar val
        real scalar calc()
    }
    real scalar _W10Base::calc() return(val + 1)
    class _W10Child extends _W10Base {
        real scalar calc()
    }
    real scalar _W10Child::calc() return(super.calc() * 10)
    c = _W10Child()
    c.val = 4
    assert(c.calc() == 50)

    Y = (7 \ 8)
    swap(X=., Y)
    assert(rows(X) == 2 & X[2] == 8)
end
mata: mata rename _w10_orig _w10_moved
mata: assert(rows(_w10_moved) == 4 & _w10_moved[4] == 40)
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave11_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave11_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 10
gen x = _n
gen g = cond(_n <= 5, 1, 2)
gen y = 2 * x + 3 * g + 1

* 1. trunc(), ustrcompare(), scalar(expr), c(alpha)/c(ALPHA), stray quote after string
assert trunc(3.9) == 3 & trunc(-3.9) == -3
assert ustrcompare("a", "b") == -1 & ustrcompare("b", "b") == 0 & ustrcompare("c", "b") == 1
assert "`c(alpha)'" == "a b c d e f g h i j k l m n o p q r s t u v w x y z"
assert "`c(ALPHA)'" == "A B C D E F G H I J K L M N O P Q R S T U V W X Y Z"
qui sum x
assert scalar(r(N)) == 10
local tag m
if "`tag'"'=="m" {
    local stray_ok = 1
}
assert `stray_ok' == 1

* 2. Standalone { ... } block, _assert(...), pause, set maxiter/checksum, timer
{
    local blk = 42
}
assert `blk' == 42
_assert(1), msg("ok")
pause
set maxiter 100
set checksum off
timer clear
timer on 1
local tsum = 0
forvalues i = 1/10 {
    local tsum = `tsum' + `i'
}
timer off 1
timer list 1
assert r(nt1) == 1 & r(t1) >= 0

* 3. : results <cmd>, : list local a - b, : word count(...), : r(functions), syntax real(.)
local rcls : results summarize
local ecls : results regress
assert "`rcls'" == "rclass" & "`ecls'" == "eclass"
local a "x y z"
local b "y"
local diff : list local a - b
assert "`diff'" == "x z"
local wc : word count(y)
assert `wc' == 1
local rfn : r(functions)
assert "`rfn'" == ""

program define _w11_real, rclass
    syntax, [val(real 0)]
    return local v "`val'"
end
_w11_real, val(.)
assert "`r(v)'" == "."

* 4. regress, depname(), areg with empty [], _ms_omit_info r(omit) matrix, ereturn post depname()
regress y x, depname(custom_y)
assert "`e(depvar)'" == "custom_y"
areg y x [], absorb(g)
assert abs(_b[x] - 2) < 1e-8
matrix B = (1, 0, 2)
matrix colnames B = x o.z _cons
_ms_omit_info B
assert r(k_omit) == 1
matrix OM = r(omit)
assert OM[1,1] == 0 & OM[1,2] == 1 & OM[1,3] == 0

program define _w11_ep, eclass
    matrix b0 = (1, 2)
    matrix colnames b0 = x _cons
    ereturn post b0, depname()
end
_w11_ep
assert _b[x] == 1

* 5. Mata: meanvariance(), correlation(), chi2den(), 3-arg hash1()
mata:
    X = (1, 2 \ 2, 4 \ 3, 6 \ 4, 9)
    mv = meanvariance(X)
    assert(rows(mv) == 3 & cols(mv) == 2)
    assert(abs(mv[1,1] - 2.5) < 1e-10 & abs(mv[1,2] - 5.25) < 1e-10)
    assert(abs(mv[2,1] - variance(X)[1,1]) < 1e-10)
    C = correlation(X)
    assert(abs(C[1,1] - 1) < 1e-10 & C[1,2] > 0.99)
    // chi2(2) density at x=2 is 0.5 * exp(-1)
    assert(abs(chi2den(2, 2) - 0.5 * exp(-1)) < 1e-10)
    // 3-arg hash1 case-insensitive vs case-sensitive
    assert(hash1("AbC", 1000, 0) == hash1("abc", 1000, 0))
    assert(hash1("abc", ., 1) >= 1)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave12_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave12_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let lbl_file = dir.join("saved_lbl.do");

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r#"
* 1. [expr] brackets, det(), trace(), corr(), matrix == tolerance, legacy display in-color
matrix M = (4, 2 \ 2, 3)
assert abs(det(M) - 8) < 1e-10
assert abs(trace(M) - 7) < 1e-10
matrix R = corr(M)
assert abs(R[1,1] - 1) < 1e-10 & abs(R[1,2] - 2/sqrt(12)) < 1e-10
assert [1 + 2] * [3 + 4] == 21
matrix M[1,1]== 5
assert M[1,1] == 5

* 2. label dir, label save, cumul, replace sum(), tabdisp, tabstat cv/variance
clear
set obs 6
gen x = _n
gen g = (_n > 3)
gen y = (_n == 2 | _n == 4 | _n == 5)
label define glbl 0 "low" 1 "high"
label values g glbl
label dir
assert "`r(names)'" == "glbl"
label save glbl using "{}", replace
cumul x, generate(cx) equal
assert abs(cx[1] - 1/6) < 1e-6 & abs(cx[6] - 1) < 1e-6
gen cs = .
replace cs = sum(x)
assert cs[6] == 21
tabdisp g if _n <= 2, c(x) format(%9.2f)
tabstat x, stats(mean sd cv variance) save
matrix S = r(StatTotal)
assert abs(S[3,1] - S[2,1]/S[1,1]) < 1e-10
assert abs(S[4,1] - S[2,1]^2) < 1e-10

* 3. sort[preserve] _sortindex, end <label>, end mata, no-space single-line if, clear mata/results
program define _w12_sp, sort rclass
    assert "`_sortindex'" != ""
    sort g
    return scalar n = _N
end _w12_sp
_w12_sp
assert r(n) == 6 & x[1] == 1 & x[6] == 6
local flag = 0
if 1==1{{local flag = 7}}
assert `flag' == 7
clear mata
assert _N == 6
clear results
assert _N == 6

* 4. Factor-variable markout/summarize/fvexpand/logit, predict score, test [#1], _regress, mlopts, _vce_parse
summarize 1.g, meanonly
assert abs(r(mean) - 0.5) < 1e-10
fvexpand i.g
assert "`r(varlist)'" == "1.g"
logit_10 y 1.g, noheader notable
predict double sc, score
assert abs(sc[1] - (y[1] - 1/(1 + exp(-(_b[_cons]))))) < 1e-6
test [#1]
assert r(df) == 1 & r(chi2) >= 0
_regress x g
assert abs(_b[g] - 3) < 1e-8
mlopts ml_out, iterate(20)
assert "`ml_out'" == "iterate(20)"
_vce_parse g, optlist(Robust) argoptlist(CLuster) : , robust
assert "`r(vce)'" == "robust"

* 5. Mata: st_data/st_view on factor token, string panelsetup, by-ref view flush, deriv()
mata:
    X = st_data(., "1.g")
    assert(rows(X) == 6 & colsum(X) == 3)
    S = ("eq1", "a" \ "eq1", "b" \ "eq2", "c")
    ps = panelsetup(S, 1)
    assert(rows(ps) == 2 & ps[1,1] == 1 & ps[1,2] == 2 & ps[2,1] == 3 & ps[2,2] == 3)

    void _w12_fill(real matrix V) {{
        V[.,.] = J(rows(V), cols(V), 42)
    }}
    void _w12_run_fill() {{
        real matrix V
        st_view(V=., ., st_addvar("double", "w12_out"))
        _w12_fill(V)
    }}
    _w12_run_fill()

    void _w12_f(real vector p, real scalar k, v) {{
        v = (p[1]^2 + k * p[2], p[1] * p[2])
    }}
    D = deriv_init()
    deriv_init_evaluator(D, &_w12_f())
    deriv_init_evaluatortype(D, "t")
    deriv_init_params(D, (3, 4))
    deriv_init_argument(D, 1, 5)
    J = deriv(D, 1)
    assert(rows(J) == 2 & cols(J) == 2)
    assert(abs(J[1,1] - 6) < 1e-5 & abs(J[1,2] - 5) < 1e-5)
    assert(abs(J[2,1] - 4) < 1e-5 & abs(J[2,2] - 3) < 1e-5)
end mata
assert w12_out[1] == 42 & w12_out[6] == 42
"#,
            lbl_file.display()
        ))
        .unwrap();

    assert!(lbl_file.exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave13_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave13_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let xlsx_file = dir.join("w13.xlsx");

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r#"
clear
set obs 12
gen x = _n
gen g = (_n > 6)
gen y = mod(_n, 2)
gen z = 2 * x + 5 * g

* 1. xtile n() alias, 2-way tabulate matcell/matrow/matcol + chi2 r(p), scalar-context var[1]
xtile q4 = x, n(4)
assert q4[1] == 1 & q4[12] == 4
tabulate g y, matcell(C) matrow(R) matcol(K) chi2
assert C[1,1] == 3 & C[1,2] == 3 & C[2,1] == 3 & C[2,2] == 3
assert R[1,1] == 0 & R[2,1] == 1 & K[1,1] == 0 & K[1,2] == 1
assert abs(r(chi2)) < 1e-10 & abs(r(p) - 1) < 1e-10
local first_x = x
assert `first_x' == 1

* 2. predict xbd & d on areg, tabstat with empty [], putexcel close, ereturn post addcons, collapse wildcard
areg z x, absorb(g)
predict double zhat, xbd
predict double fe_hat, d
assert abs(zhat[1] - z[1]) < 1e-8 & abs(zhat[12] - z[12]) < 1e-8
assert abs((fe_hat[12] - fe_hat[1]) - 5) < 1e-8
tabstat x [] if g == 1, stats(mean) save
assert abs(r(StatTotal)[1,1] - 9.5) < 1e-10
putexcel set "{}", replace
putexcel A1 = "ok"
putexcel close
program define _w13_ep, eclass
    matrix b0 = (1, 2)
    matrix colnames b0 = x _cons
    ereturn post b0, addcons
end
_w13_ep
assert _b[x] == 1

* 3. Inline `m {{ ... }}` Mata block, open-ended range subscript `1...`, general `eigensystem()`, `rpoisson()`, vector `st_varname()`
m {{
    A = (4, 1 \ 2, 3)
    eigensystem(A, V=., L=.)
    // Eigenvalues of [[4,1],[2,3]] are 5 and 2
    assert(abs(L[1,1] - 5) < 1e-10 & abs(L[1,2] - 2) < 1e-10)
    // Verify A * V[,1] == 5 * V[,1] and A * V[,2] == 2 * V[,2]
    assert(max(abs(A * V[.,1] - 5 * V[.,1])) < 1e-10)
    assert(max(abs(A * V[.,2] - 2 * V[.,2])) < 1e-10)
    M = (1, 2, 3 \ 4, 5, 6 \ 7, 8, 9)
    sub = M[2..., 2..3]
    assert(rows(sub) == 2 & cols(sub) == 2 & sub[1,1] == 5 & sub[2,2] == 9)
    rp = rpoisson(20, 1, 5)
    assert(rows(rp) == 20 & min(rp) >= 0)
    vn = st_varname((1..3))
    assert(cols(vn) == 3 & vn[1,1] == "x" & vn[1,2] == "g")
}}

* 4. collapse with wildcard `h_*` + st_addvar on empty workspace after `clear`
gen h_0 = _n
gen h_1 = _n * 2
collapse h_*, by(g)
assert _N == 2 & abs(h_0[1] - 3.5) < 1e-10 & abs(h_1[2] - 19) < 1e-10
clear
mata:
    st_addvar("double", ("a", "b"))
    st_addobs(3)
    st_store(., ("a", "b"), (1, 2 \ 3, 4 \ 5, 6))
end
assert _N == 3 & a[3] == 5 & b[3] == 6
"#,
            xlsx_file.display()
        ))
        .unwrap();

    assert!(xlsx_file.exists());
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave14_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave14_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
* 1. gl abbreviation, datasignature set/confirm/clear, levelsof miss, describe varl, confirm str var
gl W14_TAG "ok"
assert "$W14_TAG" == "ok"
clear
set obs 12
gen id = ceil(_n / 4)
bysort id: gen t = _n
gen x = _n + 0.5 * mod(_n, 3)
gen y = 2.5 * x + 3 * id + 0.4 * sin(_n)
gen str6 s = cond(_n <= 6, "alpha", "beta")
gen m = cond(mod(_n, 3) == 0, ., x)

datasig set, reset
datasig confirm
datasig clear
levelsof m, miss local(mlv)
assert "`mlv'" != ""
describe, varl
assert strpos("`r(varlist)'", "id") > 0
confirm str var s

* 2. Compound inline running sum(...) / sum(...) and user-written _g<func> egen delegation
gen double rmean = sum(m) / sum(m != .)
assert abs(rmean[3] - (m[1] + m[2]) / 2) < 1e-10
program define _gw14sum
    syntax newvarname =/exp [if] [in], [by(varlist)]
    local g `varlist'
    local ty `typlist'
    tempvar touse s
    mark `touse' `if' `in'
    sort `touse' `by'
    by `touse' `by': gen double `s' = sum(`exp') if `touse' == 1
    by `touse' `by': gen `ty' `g' = `s'[_N] if `touse' == 1
end
egen double gsum = w14sum(x), by(id)
assert abs(gsum[1] - (x[1] + x[2] + x[3] + x[4])) < 1e-10

* 3. xtdescribe, xtreg i(panel), xtregar fe, xtgls panels(correlated) corr(ar1) igls
xtset id t
xtdescribe
assert r(N) == 3 & r(min) == 4 & r(max) == 4
xtreg y x, fe i(id)
assert abs(_b[x] - 2.5) < 0.25
xtregar y x, fe
assert e(N) == 9 & e(N_g) == 3
xtgls y x, panels(heteroskedastic) corr(ar1) igls
assert e(N) == 12 & e(N_g) == 3

* 4. Mata isview()
mata:
    st_view(V=., ., "x")
    M = st_data(., "x")
    assert(isview(V) == 1)
    assert(isview(M) == 0)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave15_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave15_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 12
gen id = ceil(_n / 4)
gen t = mod(_n - 1, 4) - 1
gen x = _n / 4
gen y = 2 * x + 1 + mod(_n, 3) * 0.2

* 1. comb(), factorial(), lnfactorial(), lngamma()
assert comb(5, 2) == 10
assert comb(10, 0) == 1 & comb(10, 10) == 1
assert missing(comb(5, 6)) & missing(comb(-1, 2))
assert factorial(5) == 120
assert abs(lnfactorial(5) - ln(120)) < 1e-10
assert abs(lngamma(6) - ln(120)) < 1e-10

* 2. generate rejects invalid variable names with '-' (rc 198)
capture gen Bias-corrected = .
assert _rc == 198

* 3. syntax allows empty optional varname opt()
program define _w15_opt
    syntax varlist [, keepbal(varname)]
    assert "`keepbal'" == ""
end
_w15_opt x, keepbal()

* 4. [R] xi with char var[omit] and prefix()
char t[omit] -1
xi i.t, pref(_lf)
assert _lft_2[2] == 1 & _lft_2[1] == 0
assert _lft_3[3] == 1 & _lft_4[4] == 1
capture confirm variable _lft_1
assert _rc != 0

* 5. r(level) returned after regress and xtreg, empty [] weight stripped on xtreg
regress y x
assert r(level) == 95
xtset id t
xtreg y x [] , fe
assert r(level) == 95

* 6. _ms_lf_info & _predict on posted e(b)
program define _w15_post, eclass
    matrix b0 = (2.0, 1.0)
    matrix colnames b0 = x _cons
    matrix V0 = (0.04, 0 \ 0, 0.01)
    matrix colnames V0 = x _cons
    matrix rownames V0 = x _cons
    ereturn post b0 V0
end
_w15_post
_ms_lf_info
assert r(k_lf) == 1 & r(k1) == 2 & r(cons1) == 1 & "`r(varlist1)'" == "x"
_predict double xb_hat, xb nolabel
_predict double se_hat, stdp nolabel
assert abs(xb_hat[4] - (2 * x[4] + 1)) < 1e-10
assert abs(se_hat[4] - sqrt(0.04 * x[4]^2 + 0.01)) < 1e-10

* 7. _estimates hold ..., restore auto-unholds on program exit
program define _w15_hold
    tempname h
    _estimates hold `h', restore
    regress y x
end
_w15_post
_w15_hold
assert abs(_b[x] - 2.0) < 1e-10 & abs(_b[_cons] - 1.0) < 1e-10

* 8. fracreg logit + name-based predict re-resolution after rename/gen
gen p = 1 / (1 + exp(-(0.5 + 0.8 * x)))
fracreg logit p x
assert "`e(cmd)'" == "fracreg" & abs(_b[x] - 0.8) < 1e-5 & abs(_b[_cons] - 0.5) < 1e-5
rename x x_orig
gen double x = 0
predict double p0
assert abs(p0[1] - (1 / (1 + exp(-0.5)))) < 1e-5
drop x
rename x_orig x

* 9. Mata st_store((1, k), ...) and st_data((a, b), ...) 1x2 range vectors + real numlist
gen double z1 = .
gen double z2 = .
mata:
    st_store((1, 4), ("z1", "z2"), (10, 20 \ 30, 40 \ 50, 60 \ 70, 80))
    M = st_data((2, 4), ("z1", "z2"))
    assert(rows(M) == 3 & cols(M) == 2 & M[1,1] == 30 & M[3,2] == 80)
end
assert z1[1] == 10 & z2[4] == 80 & missing(z1[5])
local rsum = 0
foreach rv of numlist 0.5(0.5)1.5 2.4 {
    local rsum = `rsum' + `rv'
}
assert abs(`rsum' - 5.4) < 1e-10
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave16_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave16_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 10
gen id = ceil(_n / 5)
gen t = mod(_n - 1, 5) + 1
gen x1 = _n
gen x2 = _n * 2
gen x3 = _n * 3
gen y = 1 + 2 * x1 + id

* 1. split_weight_clause skips subscripts before [] and correlate strips []
matrix M = (1)
summarize y if x1 >= M[1,1] [ ]
assert r(N) == 10
correlate y x1 [] if x1 > 0
assert r(N) == 10

* 2. return/ereturn visible, syntax opt(varlist), novarabbrev, nested single-line if, break prefix
program define _w16_sub, rclass
    syntax varlist [, mix(varlist)]
    local cnt = 0
    if 1 == 1 if 2 == 2 local cnt = 7
    capture noisily break local cnt = `cnt' + 1
    return visible scalar cnt = `cnt'
    return visible local expanded "`mix'"
end
novarabbrev _w16_sub y, mix(x1-x3)
assert r(cnt) == 8 & "`r(expanded)'" == "x1 x2 x3"

* 3. xtreg sets e(ivar), e(tvar), e(cmdline)
xtset id t
xtreg y x1, fe
assert "`e(ivar)'" == "id" & "`e(tvar)'" == "t"

* 4. fmtwidth(), tukeyprob(), invtukeyprob()
assert fmtwidth("%9.0g") == 9 & fmtwidth("%-12.3f") == 12
assert abs(tukeyprob(3, 30, 3.486452) - 0.95) < 1e-4
assert abs(invtukeyprob(3, 30, 0.95) - 3.486452) < 1e-3

* 5. quietly mata{ ... }, _st_data/_st_store, st_dir, subinword, _strtoreal, cvpermute, string colshape
local w16_alpha = 1
local w16_beta = 2
quietly mata{
    v = _st_data(3, st_varindex("x1"))
    assert(v == 3)
    _st_store(3, st_varindex("x1"), 99)
    assert(_st_data(3, st_varindex("x1")) == 99)
    _st_store(3, st_varindex("x1"), 3)
    loc_hits = st_dir("local", "macro", "w16_*")
    assert(rows(loc_hits) == 2)
    assert(subinword("x1 x10 x1", "x1", "z", 1) == "z x10 x1")
    assert(subinword("x1 x10 x1", "x1", "z", .) == "z x10 z")
    rc1 = _strtoreal("42.5", out1=.)
    rc2 = _strtoreal("welch", out2=.)
    assert(rc1 == 0 & out1 == 42.5 & rc2 == 1 & missing(out2))
    info = cvpermutesetup((1 \ 1 \ 0))
    nperm = 0
    while ((p = cvpermute(info)) != J(0, 1, .)) {
        nperm = nperm + 1
    }
    assert(nperm == 3)
    sm = ("a", "b", "c", "d")
    cs = colshape(sm, 2)
    assert(rows(cs) == 2 & cols(cs) == 2 & cs[2,1] == "c" & cs[2,2] == "d")
    GM = (10, 20 \ 30, 40)
}
getmata (gm1 gm2)=GM, force replace double
assert gm1[1] == 10 & gm2[2] == 40
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave17_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave17_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let sig_file = dir.join("test_sig.dtasig");

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(&format!(
            r##"
clear
set obs 4
gen a = _n
gen c = _n * 10

* 1. generate ..., after(var) and before(var)
gen b = _n * 2, after(a)
gen z = 0, before(a)
describe, varlist
assert "`r(varlist)'" == "z a b c"

* 2. reverse() / strreverse() and date-time conversion functions + # skip mask
assert reverse("stata") == "atats" & strreverse("dodo") == "odod"
assert hours(7200000) == 2 & minutes(180000) == 3 & seconds(5000) == 5
assert msofhours(2) == 7200000 & msofminutes(3) == 180000 & msofseconds(5) == 5000
local tc = clock("12may1998 14:35:15", "DMYhms")
assert dofc(`tc') == date("12may1998", "DMY")
assert hh(`tc') == 14 & mm(`tc') == 35 & abs(ss(`tc') - 15) < 1e-6
local tc_skip = clock("Mon Nov 02 15:20:00 UTC 2020", "#MDhms#Y")
assert dofc(`tc_skip') == mdy(11, 2, 2020)
assert hh(`tc_skip') == 15 & mm(`tc_skip') == 20 & abs(ss(`tc_skip')) < 1e-6
assert missing(clock("Mon Nov 02 15:20:00 UTC 2020", "MDhmsY"))
local tc_rev = clock("08:30:25 UTC 01252016", "hms#MDY")
assert dofc(`tc_rev') == mdy(1, 25, 2016) & hh(`tc_rev') == 8 & mm(`tc_rev') == 30

* 3. datasignature set, saving(...) + confirm using ...
datasignature set, saving("{}", replace) reset
datasignature confirm using "{}", strict
replace a = 999 in 1
capture datasignature confirm using "{}", strict
assert _rc == 9

* 4. confirm file "<dir>/nul" directory existence idiom
confirm file "{}/nul"
capture confirm file "{}/definitely_missing_dir_w17/nul"
assert _rc != 0

* 5. xpose, clear varname and anova
clear
set obs 4
gen g = cond(_n <= 2, 1, 2)
gen y = _n * 2 + g * 5
anova y g
assert "`e(cmd)'" == "anova" & e(df_m) == 1 & e(df_r) == 2 & e(F) > 0
xpose, clear varname
assert _N == 2 & _varname[1] == "g" & _varname[2] == "y"
assert v1[1] == 1 & v4[1] == 2 & v1[2] == 7 & v4[2] == 18

* 6. _estimates drop cancels _estimates hold ..., restore on program exit
clear
set obs 10
gen x = _n
gen y = 2 * x + 1
capture program drop _test_hold_drop
program define _test_hold_drop
    tempname prev
    _estimates hold `prev', nullok restore
    quietly regress y x
    _estimates drop `prev'
end
_test_hold_drop
assert abs(_b[x] - 2) < 1e-8 & abs(_b[_cons] - 1) < 1e-8

* 7. Mata _unlink() returns 0 when file does not exist
mata:
    assert(_unlink("{}/nonexistent_w17.tmp") == 0)
end
"##,
            sig_file.display(),
            sig_file.display(),
            sig_file.display(),
            dir.display(),
            dir.display(),
            dir.display()
        ))
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave18_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave18_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set scheme stcolor
set obs 20
gen m = tm(2018m1) + _n - 1
tsset m, monthly
gen x = mod(_n * 7, 11)
gen y = 1 + 2 * x + cond(_n > 1, 0.5 * mod((_n - 1) * 5, 7), 0)

* 1. tin() with monthly date literals and whitespace after comma
count if tin(2018m8, 2018m10)
assert r(N) == 3

* 2. estat bgodfrey, lags(1) nomiss0 matches manual auxiliary regression N*R2 and populates r(p) matrix
regress y x
predict double res, residuals
estat bgodfrey, lags(1) nomiss0
scalar bg_chi2 = r(chi2)
scalar bg_p = el(r(p), 1, 1)
quietly regress res x L.res
assert abs(bg_chi2 - e(N) * e(r2)) < 1e-8
assert abs(bg_p - chi2tail(1, bg_chi2)) < 1e-8

* 3. hausman m1 ., sigmamore using active estimation '.'
clear
set obs 40
gen id = ceil(_n / 4)
gen t = mod(_n - 1, 4) + 1
xtset id t
gen x = id * 0.5 + mod(_n * 3, 7)
gen y = 2 * x + id * 1.5 + mod(_n * 5, 3)
xtreg y x, fe
estimates store fe_m
xtreg y x, re
hausman fe_m ., sigmamore
assert r(df) == 1 & r(chi2) >= 0 & r(p) >= 0

* 4. syntax varlist (fv ts) with whitespace before '(' + bare else on next line
capture program drop _w18_fv_else
program define _w18_fv_else, rclass
    syntax varlist (fv ts)
    if 0 ///
        local ans 1
    else
        local ans 2
    return local vl "`varlist'"
    return scalar ans = `ans'
end
_w18_fv_else y i.id
assert r(ans) == 2

* 5. loca, table, mixed vce(robust), estat icc, _nostrl, Mata _symeigensystem
loca k_val 42
assert `k_val' == 42
_nostrl y x
table id, stat(count y) stat(mean y) nformat(%9.2f)
mixed y x || id:, vce(robust)
assert e(N) == 40 & e(N_g) == 10 & _se[x] > 0
estat icc
assert r(icc) >= 0 & r(icc) <= 1
mata:
    A = (4, 1 \ 1, 3)
    _symeigensystem(A, V=., L=.)
    assert(abs(L[1] + L[2] - 7) < 1e-10)
end

* 6. summarize ibn.var + separator(), :length loc, ds has(t strL), numlist missingokay, confirm new f, Mata struct-matrix .field
local empty_m ""
assert `:length loc empty_m' == 0
numlist "0 .b", missingokay
assert "`r(numlist)'" == "0 .b"
ds id y x, has(t strL)
assert "`r(varlist)'" == ""
summarize ibn.id, separator(0)
assert r(N) == 40
confirm new f "w18_nonexistent_tmp.csv"
regress y i.id
contrast id
assert el(r(df), 1, 1) == 9 & el(r(F), 1, 1) >= 0
mata:
    struct w18_s {
        real scalar v
    }
    sp = w18_s(3)
    sp[1].v = 10; sp[2].v = 20; sp[3].v = 30
    assert(sp.v == 10 & sp[3].v == 30)
end

* 7. Stata matrix & scalar extended missings (.a-.z) round-trip through Mata st_matrix()/st_numscalar()
matrix _w18_m = (1 \ . \ .a \ .b)
assert matmissing(_w18_m) == 1
assert _w18_m[2,1] == . & _w18_m[3,1] == .a & _w18_m[4,1] == .b
assert !(_w18_m[4,1] < .b)
mata:
    M = st_matrix("_w18_m")
    assert(M[2,1] == . & M[3,1] == .a & M[4,1] == .b)
    assert(!(M[4,1] < .b))
    st_matrix("_w18_m2", M)
    st_numscalar("_w18_sc", .b)
end
assert _w18_m2[3,1] == .a & _w18_m2[4,1] == .b
assert el(_w18_m2, 4, 1) == .b & scalar(_w18_sc) == .b

* 8. Mata poly* functions, st_dropvar, st_matrixrowstripe space stripping, staged return() in expressions, nested compound quotes
mata:
    p = polymult((1, 2), (3, 4))
    assert(p == (3, 10, 8))
    assert(polyadd((1, 2), (3, 4, 5)) == (4, 6, 5))
    assert(polyderiv((3, 10, 8), 1) == (10, 16))
    assert(abs(polyeval((3, 10, 8), 2) - 55) < 1e-12)
    st_matrix("_w18_st", (1 \ 2))
    st_matrixrowstripe("_w18_st", (("", "Beta (short)") \ ("", "Beta (medium)")))
end
assert _w18_st["Beta(medium)", 1] == 2
gen _w18_dropme = 1
mata: st_dropvar("_w18_dropme")
capture confirm variable _w18_dropme
assert _rc != 0
capture program drop _w18_ret_expr
program define _w18_ret_expr, rclass
    return scalar val = 7
    if return(val) == 7 {
        return scalar ok = 1
    }
end
_w18_ret_expr
assert r(ok) == 1
local _w18_nested `"fn(`"abc"') opt(1)"'
local _w18_wrapped "`_w18_nested'"
assert `"`_w18_wrapped'"' == `"fn(`"abc"') opt(1)"'
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave19_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave19_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
* 1. _N == 0 without dataset in memory & overflow-to-missing arithmetic
assert _N == 0
assert missing(1e200 * 1e200)
assert missing(1 / 1e-310)

* 2. Full double-precision invnormal()
assert abs(invnormal(0.975) - 1.959963984540054) < 1e-13
assert abs(invnormal(0.025) + 1.959963984540054) < 1e-13

* 3. Saving and reloading a dataset containing a strL variable
set obs 2
gen strL note = "hello world"
replace note = "second row" in 2
save "strl_test.dta", replace
use "strl_test.dta", clear
assert _N == 2 & note[1] == "hello world" & note[2] == "second row"

* 4. Mata rnormal(1, 1, mu_vec, sd_vec) matrix broadcasting
mata:
    rseed(12345)
    z = rnormal(1, 1, (100 \ -50), (0.01 \ 0.01))
    assert(rows(z) == 2 & cols(z) == 1)
    assert(abs(z[1] - 100) < 0.5 & abs(z[2] + 50) < 0.5)
end

* 5. Stata %w.dg/%w.dgc significant digits and [D] move directional placement
assert string(3019.459, "%9.3gc") == "3,019"
assert string(21.297, "%9.3gc") == "21.3"
assert string(5.786, "%9.3gc") == "5.79"
clear
set obs 1
gen a = 1
gen b = 2
gen c = 3
move a c
ds
assert "`r(varlist)'" == "b c a"
move a b
ds
assert "`r(varlist)'" == "a b c"
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave20_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave20_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
version 19.5
set processors `c(processors_max)'
assert c(processors) >= 1

* 1. egen cut() with at() & icodes, inspect, describe wildcards, reshape default j(_j)
clear
set obs 10
gen x = _n * 10
egen xc = cut(x), at(0, 30, 70, 110) icodes
assert xc[1] == 0 & xc[3] == 1 & xc[7] == 2 & xc[10] == 2
inspect x
assert r(N) == 10 & r(N_pos) == 10 & r(N_unique) == 10
gen y1 = _n
gen y2 = _n + 100
describe y*
assert r(k) == 4
preserve
keep x y1 y2
reshape long y, i(x)
assert _N == 20 & _j[1] == 1 & _j[2] == 2
restore

* 2. logistic, probit asis, bsample idcluster, syntax varlist(fv), matrix transpose in rowsof()
clear
set obs 20
gen g = _n > 10
gen y = (mod(_n, 3) == 0) | (_n > 14)
gen y_sep = (_n > 14)
logistic y g
assert "`e(cmd)'" == "logistic"
probit y_sep g, asis
assert e(converged) == 1 & e(N) == 20
gen cid = ceil(_n / 2)
bsample 10, cluster(cid) idcluster(newcid)
assert _N == 20
summarize newcid, meanonly
assert r(min) == 1 & r(max) == 10
matrix M = (1, 2, 3 \ 4, 5, 6)
assert rowsof(M') == 3 & colsof(M') == 2

* 3. Survival suite: stdes, stsum, strate, sts list, sts test trend, stmh, stsplit, lrtest, estat phtest
clear
set obs 20
gen id = _n
gen t = _n
gen fail = mod(_n, 2)
gen trt = (_n > 10) + 1
gen grp = mod(_n, 3)
stset t, fail(fail) id(id)
stdes
assert r(N_sub) == 20 & r(N_fail) == 10
stsum
assert abs(r(risk) - 210) < 1e-8
strate trt, per(100)
sts list, at(5 10)
sts test grp, trend
assert r(df) == 2 & r(chi2) >= 0 & r(df_tr) == 1 & r(chi2_tr) >= 0
stmh trt, compare(2, 1)
assert r(rr) > 0
stcox i.trt i.grp
estimates store m_full
estat phtest, detail
assert r(df) == 3 & r(chi2) >= 0
stcox i.trt
estimates store m_red
lrtest m_full m_red
assert r(df) == 2 & r(chi2) >= 0
stsplit per, at(10)
assert _N == 30

* 4. Mata _diag, logisticden, binormal, rngstate, st_frame*, st_dropobsin
mata:
    A = J(3, 3, 1)
    _diag(A, (10, 20, 30))
    assert(A[1,1] == 10 & A[2,2] == 20 & A[3,3] == 30 & A[1,2] == 1)
    assert(abs(logisticden(0) - 0.25) < 1e-14)
    assert(abs(binormal(0, 0, 0) - 0.25) < 1e-12)
    assert(abs(binormal(0, 0, 0.5) - (0.25 + asin(0.5)/(2*pi()))) < 1e-12)
    assert(abs(binormal(0, 0, 0.98) - (0.25 + asin(0.98)/(2*pi()))) < 1e-10)
    st0 = rngstate()
    u1 = runiform(1, 1)
    rngstate(st0)
    u2 = runiform(1, 1)
    assert(u1 == u2)
    st_framecreate("_w20_tmp")
    assert(st_frameexists("_w20_tmp") == 1)
    st_framecurrent("_w20_tmp")
    assert(st_framecurrent() == "_w20_tmp")
    st_addobs(5)
    st_dropobsin((4, 5))
    assert(st_nobs() == 3)
    st_framecurrent("default")
    st_framedrop("_w20_tmp")
    assert(st_frameexists("_w20_tmp") == 0)

    // Dynamic virtual dispatch on inherited Mata classes
    class _w20_base {
        real scalar run()
        virtual real scalar val()
    }
    real scalar _w20_base::run() { return(val()) }
    real scalar _w20_base::val() { return(1) }
    class _w20_sub extends _w20_base {
        virtual real scalar val()
    }
    real scalar _w20_sub::val() { return(super.val() + 41) }
    sub_obj = _w20_sub()
    assert(sub_obj.run() == 42)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave21_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave21_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set graphics off
set obs 12
gen id = ceil(_n / 3)
gen yr = mod(_n - 1, 3) + 1
gen g = mod(_n - 1, 3) + 1
gen x1 = _n
gen x2 = _n * _n
gen x3 = mod(_n, 4)
gen w = cond(_n <= 10, _n, 0)
gen y = 2 + 3 * g + 0.5 * x1 + 0.1 * x3

* 1. Positional `*` macro after tokenize & macro shift + confirm integer n
tokenize "a b c d"
assert "`*'" == "a b c d"
macro shift 2
assert "`*'" == "c d"
macro shift 2
assert "`*'" == ""
confirm integer n 42
capture confirm var
assert _rc == 100

* 2. ibn. / bn. / ib(last). factor specs, noc..noconstant, dash-range varlists, predict stdf, t(df,x), irecode(), recode()
regress y ibn.g x1-x3, nocon
assert colsof(e(b)) == 6
predict double se_f, stdf
assert se_f[1] > e(rmse)
assert abs(t(10, 0) - 0.5) < 1e-12
assert irecode(5, 1, 3, 5, 10) == 2
assert recode(5, 1, 3, 5, 10) == 5
assert c(macrolen) > 100000 & "`c(rng_current)'" == "mt64"

* 3. forvalue / forva abbreviations, collapse (skewness/kurtosis/range), _pctile [pweight=]
local s = 0
forvalue k = 1/4 {
    local s = `s' + `k'
}
assert `s' == 10
preserve
collapse (skewness) sk=x1 (kurtosis) ku=x1 (range) rg=x1
assert abs(sk[1]) < 1e-10 & rg[1] == 11 & ku[1] > 1.5 & ku[1] < 2.0
restore
_pctile x1 [pweight=w], p(50)
assert r(r1) == 7

* 4. svyset query + r(), preserve/restore svy_design, zero-weight PSU inclusion, svy: mean e(b)/e(V)
svyset id [pweight=w], strata(yr)
svyset
assert "`r(su1)'" == "id" & "`r(strata1)'" == "yr" & "`r(wvar)'" == "w" & "`r(wtype)'" == "pweight"
preserve
svyset, clear
svyset
assert "`r(su1)'" == ""
restore
svyset
assert "`r(su1)'" == "id"
svy: mean x1
assert abs(e(b)[1,1] - 7) < 1e-10 & e(V)[1,1] > 0

* 5. xtdescribe i() t() r(sum), _xt, _getcovcorr, fvrevar tempvars, ereturn post e()/o()/dep()/prop()
xtset id yr
_xt, trequired
xtdescribe, i(id) t(yr)
assert r(sum) == 12
matrix C = (2, 0.5 \ 0.5, 2)
_getcovcorr C, check(pd)
capture program drop _w21_post
program define _w21_post, eclass
    fvrevar 2.g
    assert "`r(varlist)'" != ""
    matrix b = (1.5, 2.5)
    matrix colnames b = x1 _cons
    matrix V = (0.04, 0 \ 0, 0.09)
    matrix colnames V = x1 _cons
    matrix rownames V = x1 _cons
    tempvar es
    gen byte `es' = 1
    ereturn post b V, e(`es') o(12) dep(y) prop(b V)
end
_w21_post
assert e(N) == 12 & "`e(depvar)'" == "y" & abs(_b[x1] - 1.5) < 1e-12

* 6. Mata fast Householder qrsolve, jumble, st_tsrevar, and mata mosave/mlib/set skipping
mata:
    A = (1, 1 \ 1, 2 \ 1, 3 \ 1, 4 \ 1, 5)
    b = (3 \ 5 \ 7 \ 9 \ 11)
    sol = qrsolve(A, b)
    assert(abs(sol[1] - 1) < 1e-12 & abs(sol[2] - 2) < 1e-12)
    v = (1 \ 2 \ 3 \ 4 \ 5)
    j = jumble(v)
    assert(rows(j) == 5 & sum(j) == 15)
    ts = st_tsrevar(("x1", "L.x1"))
    assert(cols(ts) == 2 & ts[1] > 0 & ts[2] > 0)
    mata set matastrict off
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn wave22_stata_and_mata_parity_features() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_wave22_parity_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = classroom_interpreter(dir.clone());
    interp
        .exec_snippet(
            r#"
clear
set obs 20
gen x1 = _n
gen x2 = mod(_n * 7, 11)
gen x3 = mod(_n * 3, 5)
gen y = 1 + 2 * x1 + 3 * x2 - 0.5 * x3

* 1. normalden() 1/2/3-arg forms
assert abs(normalden(0) - 1 / sqrt(2 * _pi)) < 1e-14
assert abs(normalden(2, 2) - normalden(1) / 2) < 1e-14
assert abs(normalden(5, 3, 2) - normalden(1) / 2) < 1e-14

* 2. if with tab separator, mixed-case lowercase-initial syntax option, syntax numlist sort expansion
capture program drop _w22_syn
program define _w22_syn, rclass
    syntax , KPRE(numlist integer >=0 sort) [ minT0(integer 5) ]
    local hit = 0
    if	`minT0' == 5 {
        local hit = 1
    }
    else {
        local hit = 2
    }
    return local kpre "`kpre'"
    return scalar hit = `hit'
    return scalar mt = `minT0'
end
_w22_syn, kpre(3 1/2)
assert "`r(kpre)'" == "1 2 3" & r(hit) == 1 & r(mt) == 5

* 3. Parenthesized and scaled lincom linear combinations
regress y x1 x2 x3
lincom (_b[x1] + _b[x2] + _b[x3]) / 3
assert abs(r(estimate) - (2 + 3 - 0.5) / 3) < 1e-10
lincom 2 * (x1 - x2) + 4 * x3
assert abs(r(estimate) - (2 * (2 - 3) + 4 * (-0.5))) < 1e-10

* 4. egen cut(..., group(#)) codes 0..g-1 (matching Stata [D] egen)
egen long g4 = cut(x1), group(4)
summarize g4, meanonly
assert r(min) == 0 & r(max) == 3

* 5. estimates store / dir / est_expand for ereturn post eclass commands
capture program drop _w22_epost
program define _w22_epost, eclass
    matrix b = (4, 5)
    matrix colnames b = x1 _cons
    matrix V = (0.25, 0 \ 0, 0.25)
    matrix colnames V = x1 _cons
    matrix rownames V = x1 _cons
    ereturn post b V, obs(20)
    ereturn local cmd "_w22_epost"
end
estimates clear
_w22_epost
estimates store m_user
estimates dir
assert strpos("`r(names)'", "m_user") > 0
est_expand "m_user"
assert "`r(names)'" == "m_user"

* 6. Mata eltype/structname, _hqrdp / hqrdmultq1t / hqrdq1 / _solveupper / solveupper / _solvelower
mata:
    struct _w22_st {
        real scalar val
    }
    class _w22_cl {
        real scalar val
    }
    s = _w22_st()
    c = _w22_cl()
    assert(eltype(s) == "struct" & structname(s) == "_w22_st")
    assert(eltype(c) == "class" & classname(c) == "_w22_cl" & structname(c) == "")

    // Pivoted Householder QR least squares: X * b = y
    X = (1, 1 \ 1, 2 \ 1, 3 \ 1, 4 \ 1, 5)
    y = (3 \ 5 \ 7 \ 9 \ 11)
    _hqrdp(H = X, tau = ., R = ., p = .)
    Q1 = hqrdq1(H, tau)
    assert(mreldif(Q1' * Q1, I(2)) < 1e-12)
    assert(mreldif(Q1 * R, X[., p]) < 1e-12)
    qty = hqrdmultq1t(H, tau, y)
    sing = _solveupper(R, qty)
    b = qty[invorder(p), .]
    assert(sing == 0 & abs(b[1] - 1) < 1e-12 & abs(b[2] - 2) < 1e-12)

    // Lower triangular solver
    L = (2, 0 \ 3, 4)
    rhs = (4 \ 14)
    x_lo = solvelower(L, rhs)
    assert(abs(x_lo[1] - 2) < 1e-12 & abs(x_lo[2] - 2) < 1e-12)
end
"#,
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn snapshot_dta_preserves_dirty_flag_and_state() {
    let dir = std::env::temp_dir().join(format!("dodo_snapshot_test_{}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();

    let mut interp = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "dodo".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 1000,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    let snap = dir.join("snap.dta");
    let snap_str = snap.to_str().unwrap();

    // No dataset loaded -> Ok(false) and no file created.
    assert!(!interp.snapshot_dta(snap_str).unwrap());
    assert!(!snap.exists());

    // Load data, save a reference copy, then mutate data and call snapshot_dta.
    let ref_dta = dir.join("ref.dta");
    interp
        .exec_snippet(&format!(
            "clear\nset obs 3\ngen x = _n\nsave \"{}\", replace\nreplace x = x * 10\nsummarize x",
            ref_dta.to_str().unwrap()
        ))
        .unwrap();
    let s_fn_before = interp.globals.get("S_FN").cloned();
    assert!(interp.data_changed);

    assert!(interp.snapshot_dta(snap_str).unwrap());
    assert!(snap.exists());
    assert!(interp.data_changed, "snapshot_dta must not clear data_changed");
    assert_eq!(interp.globals.get("S_FN").cloned(), s_fn_before);

    // Dirty flag must still guard `use` without `, clear`.
    let err = interp
        .exec_snippet(&format!("use \"{}\"", ref_dta.to_str().unwrap()))
        .unwrap_err();
    assert!(
        err.contains("dataset in memory has changed"),
        "unexpected error: {err}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn pr11_review_regression_fixes() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_pr11_review_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "dodo".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 1000,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    // 1. `input` with existing variable name must error with r(110) and preserve data.
    interp
        .exec_snippet("input x y\n1 10\n2 20\nend\n")
        .unwrap();
    let err = interp
        .exec_snippet("input x z\n99 999\nend\n")
        .unwrap_err();
    assert!(err.contains("already defined"), "unexpected error: {err}");
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 2);
    assert_eq!(interp.dataset.as_ref().unwrap().variables.len(), 2);

    // 5. `input` appending rows clears sort_order.
    interp.exec_snippet("sort x\n").unwrap();
    assert!(!interp.dataset.as_ref().unwrap().sort_order.is_empty());
    interp.exec_snippet("input\n0 5\nend\n").unwrap();
    assert!(interp.dataset.as_ref().unwrap().sort_order.is_empty());
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 3);

    // 2. `list`, `summarize`, and `describe, numbers` abbreviating non-ASCII names ending in an accent must not panic.
    interp
        .exec_snippet("gen taux_d_activité = 1\nlist taux_d_activité in 1\nsummarize taux_d_activité\ndescribe taux_d_activité, numbers\n")
        .unwrap();

    // 4. Zero-row `input` with existing variables must preserve existing variables and add the new one.
    interp
        .exec_snippet("clear\ngen double existing_var = .\ninput z\n10\n20\nend\nassert existing_var == . in 1\nassert z == 10 in 1\nassert z == 20 in 2\n")
        .unwrap();
    let ds_zero = interp.dataset.as_ref().unwrap();
    assert_eq!(ds_zero.variables.len(), 2);
    assert_eq!(ds_zero.row_count(), 2);

    // 6b. `import delimited` treats `Country name,2019,2020` as a header row, not data.
    let ctry_csv = dir.join("country_years.csv");
    fs::write(&ctry_csv, "Country name,2019,2020\nFrance,10,20\nBelgium,30,40\n").unwrap();
    interp
        .exec_snippet("import delimited using country_years.csv, clear\n")
        .unwrap();
    let ds_c = interp.dataset.as_ref().unwrap();
    assert_eq!(ds_c.row_count(), 2);
    assert_eq!(ds_c.variables.len(), 3);
    assert!(!matches!(
        ds_c.variables[1].storage_type,
        VariableType::FixedString(_) | VariableType::LongString
    ));

    // 4. `egen ends(), last` returns the whole word for single-word strings.
    interp
        .exec_snippet(
            r#"clear
input str12 word
"solo"
"two words"
end
egen lastw = ends(word), last
assert lastw == "solo" in 1
assert lastw == "words" in 2
"#,
        )
        .unwrap();

    // 3. Tab-delimited `infile` respects `_skip()`.
    let tsv_path = dir.join("tab_skip.raw");
    fs::write(&tsv_path, "1\t999\t42\n2\t888\t43\n").unwrap();
    interp
        .exec_snippet("clear\ninfile a _skip b using tab_skip.raw, clear\nassert a == 1 & b == 42 in 1\nassert a == 2 & b == 43 in 2\n")
        .unwrap();

    // 6. `import delimited` treats `id,2019,2020` as a header row, not data.
    let yr_csv = dir.join("years.csv");
    fs::write(&yr_csv, "id,2019,2020\n1,10,20\n2,30,40\n").unwrap();
    interp
        .exec_snippet("import delimited using years.csv, clear\n")
        .unwrap();
    let ds = interp.dataset.as_ref().unwrap();
    assert_eq!(ds.row_count(), 2);
    assert_eq!(ds.variables.len(), 3);
    assert!(!matches!(
        ds.variables[1].storage_type,
        VariableType::FixedString(_) | VariableType::LongString
    ));

    // 7. `xtile` and `pctile` reject unknown options; `altdef` is implemented and rejects weights.
    let e1 = interp
        .exec_snippet("clear\nset obs 5\ngen x = _n\nxtile q = x, bogusopt\n")
        .unwrap_err();
    assert!(e1.contains("not implemented"), "unexpected error: {e1}");
    interp.exec_snippet("xtile q = x, altdef\n").unwrap();
    interp.exec_snippet("pctile p = x, altdef\n").unwrap();
    let e2 = interp
        .exec_snippet("xtile qw = x [fw=x], altdef\n")
        .unwrap_err();
    assert!(e2.contains("weights not allowed"), "unexpected error: {e2}");
    let e3 = interp
        .exec_snippet("pctile pw = x [fw=x], altdef\n")
        .unwrap_err();
    assert!(e3.contains("weights not allowed"), "unexpected error: {e3}");

    // 8. `changeeol` refuses to overwrite an existing different destination without `force`.
    let src_eol = dir.join("src.txt");
    let dst_eol = dir.join("dst.txt");
    fs::write(&src_eol, "a\nb\n").unwrap();
    fs::write(&dst_eol, "keep\n").unwrap();
    let e_eol = interp
        .exec_snippet("changeeol src.txt dst.txt, eol(windows)\n")
        .unwrap_err();
    assert!(e_eol.contains("already exists"), "unexpected error: {e_eol}");
    assert_eq!(fs::read_to_string(&dst_eol).unwrap(), "keep\n");

    // 9. `zipfile *, saving(all.zip, replace)` must not include itself.
    interp
        .exec_snippet("zipfile *, saving(all.zip, replace)\n")
        .unwrap();
    let zf = fs::File::open(dir.join("all.zip")).unwrap();
    let mut za = zip::ZipArchive::new(zf).unwrap();
    for i in 0..za.len() {
        let name = za.by_index(i).unwrap().name().to_string();
        assert_ne!(name, "all.zip", "zipfile must not archive itself");
    }

    // 10. Round-3 review: `corr2data ..., clear` without `n()` must preserve data in memory.
    interp
        .exec_snippet("clear\ninput a b\n1 2\n3 4\nend\n")
        .unwrap();
    let e_c2d = interp
        .exec_snippet("matrix M = (0, 0)\nmatrix V = (1, 0 \\ 0, 1)\ncorr2data u v, cov(V) means(M) clear\n")
        .unwrap_err();
    assert!(e_c2d.contains("n(#)"), "unexpected error: {e_c2d}");
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 2);

    // 11. Round-3 review: `vl set` puts negative integers in vlcontinuous and honors varlist.
    interp
        .exec_snippet("clear\ninput neg pos extra\n-1 0 5\n1 1 6\nend\nvl set neg pos\n")
        .unwrap();
    let vl_cont = interp.globals.get("vlcontinuous").cloned().unwrap_or_default();
    let vl_cat = interp.globals.get("vlcategorical").cloned().unwrap_or_default();
    assert!(vl_cont.split_whitespace().any(|v| v == "neg"), "vlcontinuous={vl_cont}");
    assert!(vl_cat.split_whitespace().any(|v| v == "pos"), "vlcategorical={vl_cat}");
    assert!(!vl_cat.split_whitespace().any(|v| v == "extra"), "extra should not be classified");
    assert!(!vl_cont.split_whitespace().any(|v| v == "extra"), "extra should not be classified");

    // 12. Round-3 review: `vl move` rejects misspelled system list target.
    let e_vlm = interp.exec_snippet("vl move neg vlcontinous\n").unwrap_err();
    assert!(e_vlm.contains("invalid system variable list"), "unexpected error: {e_vlm}");

    // 13. Round-3 review: `infix` rejects unrecognized tokens.
    let inf_path = dir.join("inf.raw");
    fs::write(&inf_path, "12345\n").unwrap();
    let e_inf = interp
        .exec_snippet("infix bogus_tok a 1-2 using inf.raw, clear\n")
        .unwrap_err();
    assert!(e_inf.contains("unrecognized"), "unexpected error: {e_inf}");

    // 14. Round-3/4 review: `monthly()`/`quarterly()`/`halfyearly()`/`weekly()` month names & century prefixes,
    // `age()` / `age_frac()` default to Stata's "01mar" convention (matching `birthday()`), with "28feb" override.
    interp
        .exec_snippet(
            r#"clear
set obs 1
assert monthly("Jan 2010", "MY") == tm(2010m1)
assert monthly("9/94", "M19Y") == tm(1994m9)
assert quarterly("3/94", "Q19Y") == (1994 - 1960) * 4 + 2
assert halfyearly("2/94", "H19Y") == (1994 - 1960) * 2 + 1
assert weekly("10/94", "W19Y") == (1994 - 1960) * 52 + 9
assert age(mdy(2, 29, 2000), mdy(2, 28, 2001)) == 0
assert age_frac(mdy(2, 29, 2000), mdy(2, 28, 2001)) < 1
assert age(mdy(2, 29, 2000), mdy(2, 28, 2001), "01mar") == 0
assert age(mdy(2, 29, 2000), mdy(2, 28, 2001), "28feb") == 1
assert age_frac(mdy(2, 29, 2000), mdy(2, 28, 2001), "28feb") == 1
"#,
        )
        .unwrap();

    // 15. Round-4 review: `infix` dictionary with inline data starts on the line AFTER `}` (not the empty remainder).
    let dct_path = dir.join("inline_test.dct");
    fs::write(
        &dct_path,
        "infix dictionary {\n  * comment line\n  2 lines\n  1: id 1-2\n  2: val 1-3\n}\n11\n101\n22\n202\n",
    )
    .unwrap();
    interp
        .exec_snippet("clear\ninfix using inline_test.dct, clear\nassert id == 11 & val == 101 in 1\nassert id == 22 & val == 202 in 2\n")
        .unwrap();
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 2);

    // 16. Round-5: `dyngen` supports line-level `if`/`in` and block-level `} if ...` qualifiers.
    interp
        .exec_snippet(
            r#"clear
set obs 5
gen time = _n
gen double x = 10
gen byte flag = (_n != 4)
dyngen {
    update x = x[_n-1] + 1 if flag == 1
} if time >= 3
assert x == 10 in 1
assert x == 10 in 2
assert x == 11 in 3
assert x == 10 in 4
assert x == 11 in 5
"#,
        )
        .unwrap();

    // 17. Round-5: `fralias add` returns not implemented instead of making a silent one-time copy.
    let e_fa = interp
        .exec_snippet("fralias add x, from(other)\n")
        .unwrap_err();
    assert!(e_fa.contains("not implemented"), "unexpected error: {e_fa}");

    // 18. Round-6: `copy` refuses copying a file onto itself (including via `.`).
    let copy_src = dir.join("selfcopy.txt");
    fs::write(&copy_src, "important data\n").unwrap();
    let e_cp = interp
        .exec_snippet("copy selfcopy.txt ., replace\n")
        .unwrap_err();
    assert!(e_cp.contains("onto itself"), "unexpected error: {e_cp}");
    assert_eq!(fs::read_to_string(&copy_src).unwrap(), "important data\n");

    // 19. Round-6: `frames use` rejects missing frame names without dropping existing frames.
    interp
        .exec_snippet("clear\ninput a\n1\n2\nend\nframes save fs_test, replace\n")
        .unwrap();
    let e_fu = interp
        .exec_snippet("frames use fs_test, frames(nonexistent) clear\n")
        .unwrap_err();
    assert!(e_fu.contains("not found"), "unexpected error: {e_fu}");
    assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 2);

    // 20. Round-6: `notes` preserves braced text `{a, b}`.
    interp
        .exec_snippet("notes: set {a, b}\n")
        .unwrap();
    let stored_note = interp
        .dataset
        .as_ref()
        .unwrap()
        .characteristics
        .iter()
        .find(|c| c.name() == "note1")
        .map(|c| c.value().to_string())
        .unwrap_or_default();
    assert_eq!(stored_note, "set {a, b}");

    // 21. Round-6: `frval(linkvar, var, unm)` uses 3rd arg as unmatched fallback, and `frval(frame, var, i)` works.
    interp
        .exec_snippet(
            r#"clear
frames reset
frame create lk
frame lk {
    input id val
    1 100
    2 200
    end
}
input id
1
99
end
frlink m:1 id, frame(lk)
frame create frm2
frame frm2 {
    input id val
    1 100
    2 200
    end
}
gen v_unm = frval(lk, val, -1)
gen v_direct = frval(frm2, val, 2)
assert v_unm == 100 in 1
assert v_unm == -1 in 2
assert v_direct == 200 in 1
"#,
        )
        .unwrap();

    // 22. Round-6: `bcal` rejects unrecognised rules instead of silently dropping them.
    let bad_cal = dir.join("badcal.stbcal");
    fs::write(
        &bad_cal,
        "range 01jan2020 31dec2020\nomit dowinmonth +1 th 11\n",
    )
    .unwrap();
    assert!(crate::expression::load_stbcal_from_dir("badcal", &dir).is_none());

    // 23. Deep review P1: `bcal create` persists `.stbcal` and rejects path traversal names.
    interp
        .exec_snippet("clear\ninput double d\n20000\n20002\nend\nbcal create mycal, from(d) purpose(\"test\") replace\n")
        .unwrap();
    assert!(dir.join("mycal.stbcal").exists());
    let loaded = crate::expression::load_stbcal_from_dir("mycal", &dir).unwrap();
    assert_eq!(loaded.included_days.len(), 2);
    assert!(crate::expression::load_stbcal_from_dir("../mycal", &dir).is_none());
    let other_dir = dir.join("other_ws");
    fs::create_dir_all(&other_dir).unwrap();
    assert!(crate::expression::load_stbcal_from_dir("mycal", &other_dir).is_none());

    // 24. Deep review P1: `zipfile`/`unzipfile` reject symlinks pointing outside workdir.
    #[cfg(unix)]
    {
        let secret = std::env::temp_dir().join(format!("dodo_secret_{}.txt", std::process::id()));
        fs::write(&secret, "secret").unwrap();
        let sym = dir.join("leak.txt");
        let _ = std::os::unix::fs::symlink(&secret, &sym);
        interp
            .exec_snippet("zipfile leak.txt, saving(safe.zip, replace)\n")
            .unwrap();
        let zf = fs::File::open(dir.join("safe.zip")).unwrap();
        let za = zip::ZipArchive::new(zf).unwrap();
        assert_eq!(za.len(), 0, "zipfile must not archive symlink target");
        let _ = fs::remove_file(&secret);
    }

    // 25. Deep review P1: `cross` and `contract, zero` enforce `max_obs`.
    let mut small_interp = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "dodo".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 10,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    small_interp
        .exec_snippet("clear\ninput a b\n1 10\n2 20\n3 30\n4 40\nend\nsave u_cross.dta, replace\n")
        .unwrap();
    let e_cross = small_interp
        .exec_snippet("cross using u_cross.dta\n")
        .unwrap_err();
    assert!(e_cross.contains("max_obs"), "unexpected error: {e_cross}");
    assert_eq!(small_interp.dataset.as_ref().unwrap().row_count(), 4);
    let e_con = small_interp
        .exec_snippet("contract a b, zero\n")
        .unwrap_err();
    assert!(e_con.contains("max_obs"), "unexpected error: {e_con}");

    // 26. Deep review P2: `%tC` accounts for leap seconds (2016-12-31 23:59:60 vs %tc).
    let tc_val = crate::expression::evaluate("tC(31dec2016 23:59:60)", &interp.scalar_env())
        .unwrap()
        .as_number()
        .unwrap();
    let fmt_big = crate::expression::format_with_stata_fmt(tc_val, "%tC");
    assert_eq!(fmt_big, "31dec2016 23:59:60");
    let fmt_small = crate::expression::format_with_stata_fmt(tc_val, "%tc");
    assert_ne!(fmt_small, fmt_big);

    // 27. Deep review P2: `splitsample split()` rejects NaN / inf; `corr2data` rejects asymmetric & ignored options.
    let e_ss_nan = interp
        .exec_snippet("clear\nset obs 10\nsplitsample, gen(s) split(0.5 .)\n")
        .unwrap_err();
    assert!(e_ss_nan.contains("invalid") || e_ss_nan.contains("finite"));
    let e_c2d_opt = interp
        .exec_snippet("matrix V = (1, 0 \\ 0, 1)\ncorr2data x y, n(10) cov(V) forcepsd clear\n")
        .unwrap_err();
    assert!(e_c2d_opt.contains("not implemented"));
    let e_c2d_asym = interp
        .exec_snippet("matrix V = (1, 0.5 \\ 0, 1)\ncorr2data x y, n(10) cov(V) clear\n")
        .unwrap_err();
    assert!(e_c2d_asym.contains("not symmetric"));

    // 28. Re-review P1: `bcal create ... replace` must not overwrite an external symlink target.
    #[cfg(unix)]
    {
        let bcal_sym_dir = dir.join("bcal_sym");
        fs::create_dir_all(&bcal_sym_dir).unwrap();
        let ext_cal = dir.join("ext_target.stbcal");
        fs::write(&ext_cal, "original sentinel\n").unwrap();
        let sym_cal = bcal_sym_dir.join("evil.stbcal");
        let _ = fs::remove_file(&sym_cal);
        std::os::unix::fs::symlink(&ext_cal, &sym_cal).unwrap();
        let mut ia_sym = Interpreter::new(RunOptions {
            workdir: bcal_sym_dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: true,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ia_sym
            .exec_snippet("clear\ninput td\n20000\n20001\nend\n")
            .unwrap();
        let e_sym = ia_sym
            .exec_snippet("bcal create evil, from(td) replace\n")
            .unwrap_err();
        assert!(
            e_sym.contains("symlink") || e_sym.contains("outside"),
            "unexpected bcal symlink error: {e_sym}"
        );
        assert_eq!(fs::read_to_string(&ext_cal).unwrap(), "original sentinel\n");
    }

    // 29. Re-review P1: `%tb` formatting uses the active working directory, never another dir's cache.
    {
        let dir_x = dir.join("tb_x");
        let dir_y = dir.join("tb_y");
        fs::create_dir_all(&dir_x).unwrap();
        fs::create_dir_all(&dir_y).unwrap();
        fs::write(
            dir_x.join("sharedcal.stbcal"),
            "version 19.5\ndateformat dmy\nrange 01jan2020 10jan2020\ncenterdate 01jan2020\n",
        )
        .unwrap();
        fs::write(
            dir_y.join("sharedcal.stbcal"),
            "version 19.5\ndateformat dmy\nrange 01feb2020 10feb2020\ncenterdate 01feb2020\n",
        )
        .unwrap();
        let mut ix = Interpreter::new(RunOptions {
            workdir: dir_x.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        let mut iy = Interpreter::new(RunOptions {
            workdir: dir_y.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ix.exec_snippet("bcal load sharedcal\n").unwrap();
        iy.exec_snippet("bcal load sharedcal\n").unwrap();
        assert_eq!(
            crate::expression::format_with_stata_fmt_in_dir(0.0, "%tbsharedcal", Some(&dir_x)),
            "01jan2020"
        );
        assert_eq!(
            crate::expression::format_with_stata_fmt_in_dir(0.0, "%tbsharedcal", Some(&dir_y)),
            "01feb2020"
        );
        // Without a dir context, %tb must not arbitrarily pick a cached calendar.
        assert_eq!(
            crate::expression::format_with_stata_fmt(0.0, "%tbsharedcal"),
            "0"
        );
    }

    // 30. Re-review P2: Business calendar range cap in both `bcal create` and `parse_stbcal`.
    {
        assert!(crate::expression::parse_stbcal(
            "huge",
            "version 19.5\ndateformat dmy\nrange 01jan1000 01jan3000\ncenterdate 01jan2000\n",
            "huge.stbcal"
        )
        .is_none());
        let mut ib = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ib.exec_snippet("clear\ninput td\n0\n300000\nend\n").unwrap();
        let e_rng = ib
            .exec_snippet("bcal create hugecal, from(td) replace\n")
            .unwrap_err();
        assert!(
            e_rng.contains("maximum") && e_rng.contains("days"),
            "unexpected huge bcal error: {e_rng}"
        );
        assert!(!dir.join("hugecal.stbcal").exists());
    }

    // 31. Re-review P2: `bcal create` with conflicting gen() must not leave a `.stbcal` file behind.
    {
        let mut ib = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ib.exec_snippet("clear\ninput td\n20000\n20001\nend\n").unwrap();
        let e_gen = ib
            .exec_snippet("bcal create atomiccal, from(td) gen(td) replace\n")
            .unwrap_err();
        assert!(e_gen.contains("already defined"), "unexpected error: {e_gen}");
        assert!(!dir.join("atomiccal.stbcal").exists());
    }

    // 32. Re-review P2: `splitsample` uses Int for >100 groups and caps excessive nsplit().
    {
        interp
            .exec_snippet("clear\nset obs 200\nsplitsample, nsplit(120) gen(sg) rseed(1)\n")
            .unwrap();
        let ds = interp.dataset.as_ref().unwrap();
        let sg_col = ds.variable_index("sg").unwrap();
        assert_eq!(ds.variables[sg_col].storage_type, VariableType::Int);
        let max_g = ds
            .rows
            .iter()
            .filter_map(|r| r[sg_col].as_number())
            .fold(0.0_f64, f64::max);
        assert_eq!(max_g, 120.0);
        let e_big = interp
            .exec_snippet("splitsample, nsplit(20000) gen(sg2)\n")
            .unwrap_err();
        assert!(e_big.contains("maximum"), "unexpected nsplit error: {e_big}");
    }

    // 33. Re-review P2: `insobs` checks overflow with `checked_add`.
    {
        interp.exec_snippet("clear\nset obs 5\n").unwrap();
        let e_ovf = interp
            .exec_snippet(&format!("insobs {}\n", usize::MAX))
            .unwrap_err();
        assert!(
            e_ovf.contains("observation limit"),
            "unexpected insobs overflow error: {e_ovf}"
        );
        assert_eq!(interp.dataset.as_ref().unwrap().row_count(), 5);
    }

    // 34. Re-review P2: `corr2data` validates finite means and finite nonnegative sds.
    {
        let e_m = interp
            .exec_snippet("corr2data x y, n(10) means(NaN 0) clear\n")
            .unwrap_err();
        assert!(e_m.contains("finite"), "unexpected means error: {e_m}");
        let e_sd = interp
            .exec_snippet("corr2data x y, n(10) sds(-1 1) clear\n")
            .unwrap_err();
        assert!(e_sd.contains("nonnegative"), "unexpected sds error: {e_sd}");
        let e_sd_inf = interp
            .exec_snippet("corr2data x y, n(10) sds(inf 1) clear\n")
            .unwrap_err();
        assert!(e_sd_inf.contains("finite"), "unexpected sds inf error: {e_sd_inf}");
    }

    // 35. Re-review P3: `%tc` and `%tC` truncate fractional milliseconds (`.sss`).
    {
        let fmt_ms = crate::expression::format_with_stata_fmt(tc_val + 987.0, "%tCDDmonCCYY_HH:MM:SS.sss");
        assert_eq!(fmt_ms, "31dec2016 23:59:60.987");
        let fmt_ms_small = crate::expression::format_with_stata_fmt(1234.0, "%tcDDmonCCYY_HH:MM:SS.sss");
        assert_eq!(fmt_ms_small, "01jan1960 00:00:01.234");
        let fmt_ms_trunc = crate::expression::format_with_stata_fmt(1239.0, "%tcDDmonCCYY_HH:MM:SS.ss");
        assert_eq!(fmt_ms_trunc, "01jan1960 00:00:01.23");
    }

    // 36. Re-review: `bofd()` over a large dataset uses cached calendar (and invalidates on edit).
    {
        let cal_dir = dir.join("bcal_cache_perf");
        fs::create_dir_all(&cal_dir).unwrap();
        let cal_path = cal_dir.join("perfcal.stbcal");
        fs::write(
            &cal_path,
            "version 19.5\ndateformat dmy\nrange 01jan2020 31dec2025\ncenterdate 01jan2020\n",
        )
        .unwrap();
        let mut ic = Interpreter::new(RunOptions {
            workdir: cal_dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 10000,
            max_loop_iters: 10000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ic.exec_snippet(
            "clear\nset obs 5000\ngen td = td(01jan2020) + mod(_n - 1, 1000)\ngen bd = bofd(\"perfcal\", td)\n",
        )
        .unwrap();
        let ds = ic.dataset.as_ref().unwrap();
        let bd_col = ds.variable_index("bd").unwrap();
        assert_eq!(ds.rows[0][bd_col].as_number(), Some(0.0));
        assert_eq!(ds.rows[10][bd_col].as_number(), Some(10.0));
        assert_eq!(ds.rows[4999][bd_col].as_number(), Some(999.0));
        // Overwrite calendar with a shifted centerdate and verify cache invalidates.
        fs::write(
            &cal_path,
            "version 19.5\ndateformat dmy\nrange 01jan2020 31dec2025\ncenterdate 02jan2020\nomit date 01jan2020\n",
        )
        .unwrap();
        ic.exec_snippet("gen bd2 = bofd(\"perfcal\", td)\n").unwrap();
        let ds2 = ic.dataset.as_ref().unwrap();
        let bd2_col = ds2.variable_index("bd2").unwrap();
        assert_eq!(ds2.rows[0][bd2_col].as_number(), None);
        assert_eq!(ds2.rows[1][bd2_col].as_number(), Some(0.0));
    }

    // 37. Re-review: `unzipfile, replace` preserves existing file if zip entry is corrupt.
    {
        let udir = dir.join("unzip_atomic");
        fs::create_dir_all(&udir).unwrap();
        let target = udir.join("keep.txt");
        fs::write(&target, "original content").unwrap();
        let zip_path = udir.join("corrupt.zip");
        // Build a valid zip archive, then corrupt a byte inside the compressed payload / CRC.
        {
            let zf = fs::File::create(&zip_path).unwrap();
            let mut zw = zip::ZipWriter::new(zf);
            let opts = zip::write::SimpleFileOptions::default()
                .compression_method(zip::CompressionMethod::Deflated);
            zw.start_file("keep.txt", opts).unwrap();
            std::io::Write::write_all(&mut zw, b"new content that should not overwrite on failure!!").unwrap();
            zw.finish().unwrap();
        }
        let mut bytes = fs::read(&zip_path).unwrap();
        // Flip a byte inside the compressed payload (right after the 30-byte local header + "keep.txt")
        // so decompression / CRC verification fails while reading the entry.
        bytes[30 + "keep.txt".len()] ^= 0xFF;
        fs::write(&zip_path, &bytes).unwrap();
        let mut iu = Interpreter::new(RunOptions {
            workdir: udir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        let err = iu.exec_snippet("unzipfile corrupt.zip, replace\n").unwrap_err();
        assert!(err.contains("zip") || err.contains("checksum") || err.contains("CRC"), "unexpected error: {err}");
        assert_eq!(fs::read_to_string(&target).unwrap(), "original content");
        let leftovers: Vec<_> = fs::read_dir(&udir)
            .unwrap()
            .filter_map(|e| e.ok())
            .filter(|e| e.file_name().to_string_lossy().contains(".dodo_unzip_"))
            .collect();
        assert!(leftovers.is_empty(), "leftover temp files found: {leftovers:?}");
    }

    // 38. Re-review: `codebook` handles many continuous values without quadratic slowdown.
    {
        let mut icb = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 20_000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        icb.exec_snippet("clear\nset obs 15000\ngen cont = _n * 1.25\ncodebook cont\n")
            .unwrap();
    }

    // 39. Re-review: `merge, update` and `joinby, update` update master `.a` to using `.` (_merge == 4).
    {
        let mut im = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        im.exec_snippet(
            "clear\ninput id x\n1 .\nend\nsave extmiss_using.dta, replace\nclear\ninput id x\n1 .a\nend\nmerge 1:1 id using extmiss_using.dta, update\n",
        )
        .unwrap();
        let ds = im.dataset.as_ref().unwrap();
        let x_col = ds.variable_index("x").unwrap();
        let m_col = ds.variable_index("_merge").unwrap();
        assert!(matches!(ds.rows[0][x_col], Cell::Missing), "expected '.', got {:?}", ds.rows[0][x_col]);
        assert_eq!(ds.rows[0][m_col].as_number(), Some(4.0));

        im.exec_snippet(
            "clear\ninput id x\n1 .a\nend\njoinby id using extmiss_using.dta, update unmatched(both)\n",
        )
        .unwrap();
        let ds2 = im.dataset.as_ref().unwrap();
        let x2_col = ds2.variable_index("x").unwrap();
        let m2_col = ds2.variable_index("_merge").unwrap();
        assert!(matches!(ds2.rows[0][x2_col], Cell::Missing), "joinby expected '.', got {:?}", ds2.rows[0][x2_col]);
        assert_eq!(ds2.rows[0][m2_col].as_number(), Some(4.0));
    }

    // 40. Re-review: `vl set ..., update` preserves already-classified variables and classifies new ones.
    {
        let mut ivl = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        ivl.exec_snippet(
            "clear\ninput a\n1\n2\n3\nend\nvl set, categorical(10)\nreplace a = 1.5 in 1\ngen b = _n\nvl set, update\n",
        )
        .unwrap();
        assert_eq!(ivl.globals.get("vlcategorical").map(String::as_str), Some("a b"));
        assert_eq!(ivl.globals.get("vlcontinuous").map(String::as_str), Some(""));
    }

    // 41. Re-review: `merge 1:m` keeps master rows in the upper-left corner, followed by extra matches and using-only rows.
    {
        let mut im = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        im.exec_snippet(
            "clear\ninput id seq\n1 1\n1 2\n2 1\n2 2\n10 1\nend\nsave m1m_using.dta, replace\nclear\ninput id bar\n1 11\n2 12\n20 18\nend\nmerge 1:m id using m1m_using.dta\n",
        )
        .unwrap();
        let ds = im.dataset.as_ref().unwrap();
        let id_col = ds.variable_index("id").unwrap();
        let seq_col = ds.variable_index("seq").unwrap();
        let ids: Vec<Option<f64>> = ds.rows.iter().map(|r| r[id_col].as_number()).collect();
        let seqs: Vec<Option<f64>> = ds.rows.iter().map(|r| r[seq_col].as_number()).collect();
        assert_eq!(ids, vec![Some(1.0), Some(2.0), Some(20.0), Some(1.0), Some(2.0), Some(10.0)]);
        assert_eq!(seqs, vec![Some(1.0), Some(1.0), None, Some(2.0), Some(2.0), Some(1.0)]);
    }

    // 42. `merge 1:1 _n` and `merge m:m` semantics + `_n` validation.
    {
        let mut im = Interpreter::new(RunOptions {
            workdir: dir.clone(),
            ignore_cd: false,
            username: "dodo".to_string(),
            quiet: true,
            stata_version: StataVersion::V19,
            allow_gui_noop: false,
            sandbox: false,
            max_obs: 1000,
            max_loop_iters: 1000,
            timeout_secs: None,
            adopath: Vec::new(),
        no_profile: false,
        });
        // 1:1 _n with using longer and overlapping column update (x1 overlaps and conflicts; ov updates)
        im.exec_snippet(
            "clear\ninput x1 ov\n7 100\n2 200\n1 300\nend\nsave seq_ov_u.dta, replace\nclear\ninput x1 ov\n10 .\n2 999\nend\nmerge 1:1 _n using seq_ov_u.dta, update\n",
        )
        .unwrap();
        let ds = im.dataset.as_ref().unwrap();
        let x1_col = ds.variable_index("x1").unwrap();
        let ov_col = ds.variable_index("ov").unwrap();
        let m_col = ds.variable_index("_merge").unwrap();
        assert_eq!(ds.rows.len(), 3);
        assert_eq!(ds.rows[0][x1_col].as_number(), Some(10.0));
        assert_eq!(ds.rows[0][ov_col].as_number(), Some(100.0));
        assert_eq!(ds.rows[0][m_col].as_number(), Some(5.0)); // x1 conflicts (10 vs 7) while ov updates
        assert_eq!(ds.rows[1][ov_col].as_number(), Some(999.0));
        assert_eq!(ds.rows[1][m_col].as_number(), Some(5.0));
        assert_eq!(ds.rows[2][ov_col].as_number(), Some(300.0));
        assert_eq!(ds.rows[2][m_col].as_number(), Some(2.0));

        // 1:1 _n with pure missing update (_merge == 4)
        im.exec_snippet(
            "clear\ninput x2 ov\n7 100\n2 200\nend\nsave seq_ov_u2.dta, replace\nclear\ninput x1 ov\n10 .\n30 200\nend\nmerge 1:1 _n using seq_ov_u2.dta, update\n",
        )
        .unwrap();
        let ds_u4 = im.dataset.as_ref().unwrap();
        let ov_c4 = ds_u4.variable_index("ov").unwrap();
        let m_c4 = ds_u4.variable_index("_merge").unwrap();
        assert_eq!(ds_u4.rows[0][ov_c4].as_number(), Some(100.0));
        assert_eq!(ds_u4.rows[0][m_c4].as_number(), Some(4.0));
        assert_eq!(ds_u4.rows[1][ov_c4].as_number(), Some(200.0));
        assert_eq!(ds_u4.rows[1][m_c4].as_number(), Some(3.0));

        // 1:1 _n with master longer
        im.exec_snippet(
            "clear\ninput y\n5\nend\nsave seq_short_u.dta, replace\nclear\ninput x\n1\n2\nend\nmerge 1:1 _n using seq_short_u.dta\n",
        )
        .unwrap();
        let ds_ml = im.dataset.as_ref().unwrap();
        let y_col = ds_ml.variable_index("y").unwrap();
        let m_col2 = ds_ml.variable_index("_merge").unwrap();
        assert_eq!(ds_ml.rows.len(), 2);
        assert_eq!(ds_ml.rows[0][y_col].as_number(), Some(5.0));
        assert_eq!(ds_ml.rows[0][m_col2].as_number(), Some(3.0));
        assert_eq!(ds_ml.rows[1][y_col].as_number(), None);
        assert_eq!(ds_ml.rows[1][m_col2].as_number(), Some(1.0));

        // _n rejected outside `merge 1:1 _n`
        let e1 = im.exec_snippet("merge m:1 _n using seq_short_u.dta\n").unwrap_err();
        assert!(e1.contains("_n only allowed with merge 1:1 _n"), "unexpected error: {e1}");
        let e2 = im.exec_snippet("merge 1:1 _n x using seq_short_u.dta\n").unwrap_err();
        assert!(e2.contains("_n only allowed with merge 1:1 _n"), "unexpected error: {e2}");

        // merge m:m with both a > b and a < b groups + update
        im.exec_snippet(
            "clear\ninput id uv ov\n1 100 10\n1 200 20\n2 300 30\n2 400 40\n2 500 50\n4 600 60\nend\nsave mm_u.dta, replace\nclear\ninput id mv ov\n1 10 .\n1 20 20\n1 30 99\n2 40 .\n2 50 40\n3 60 60\nend\nmerge m:m id using mm_u.dta, update\n",
        )
        .unwrap();
        let dsm = im.dataset.as_ref().unwrap();
        let id_c = dsm.variable_index("id").unwrap();
        let mv_c = dsm.variable_index("mv").unwrap();
        let uv_c = dsm.variable_index("uv").unwrap();
        let ov_c = dsm.variable_index("ov").unwrap();
        let mc = dsm.variable_index("_merge").unwrap();
        type MergeRow = (Option<f64>, Option<f64>, Option<f64>, Option<f64>, Option<f64>);
        let rows: Vec<MergeRow> = dsm
            .rows
            .iter()
            .map(|r| {
                (
                    r[id_c].as_number(),
                    r[mv_c].as_number(),
                    r[uv_c].as_number(),
                    r[ov_c].as_number(),
                    r[mc].as_number(),
                )
            })
            .collect();
        assert_eq!(
            rows,
            vec![
                (Some(1.0), Some(10.0), Some(100.0), Some(10.0), Some(4.0)),
                (Some(1.0), Some(20.0), Some(200.0), Some(20.0), Some(3.0)),
                (Some(1.0), Some(30.0), Some(200.0), Some(99.0), Some(5.0)),
                (Some(2.0), Some(40.0), Some(300.0), Some(30.0), Some(4.0)),
                (Some(2.0), Some(50.0), Some(400.0), Some(40.0), Some(3.0)),
                (Some(3.0), Some(60.0), None, Some(60.0), Some(1.0)),
                (Some(2.0), Some(50.0), Some(500.0), Some(40.0), Some(5.0)),
                (Some(4.0), None, Some(600.0), Some(60.0), Some(2.0)),
            ]
        );
    }

    // 43. P3 nits: `contract` duplicate name check, `xtile altdef` on all-missing, `egen ends()` dirty flag.
    {
        interp
            .exec_snippet("clear\ninput g\n1\n2\nend\n")
            .unwrap();
        let ec1 = interp.exec_snippet("contract g, freq(g)\n").unwrap_err();
        assert!(ec1.contains("already defined"), "unexpected error: {ec1}");
        let ec2 = interp
            .exec_snippet("contract g, percent(p) cpercent(p)\n")
            .unwrap_err();
        assert!(ec2.contains("already defined"), "unexpected error: {ec2}");
        assert_eq!(interp.dataset.as_ref().unwrap().variables.len(), 1);

        interp
            .exec_snippet("clear\ninput x\n.\n.\nend\nxtile q = x, nq(4) altdef\n")
            .unwrap();
        let dsx = interp.dataset.as_ref().unwrap();
        let qc = dsx.variable_index("q").unwrap();
        assert!(dsx.rows.iter().all(|r| r[qc].as_number().is_none()));

        interp
            .exec_snippet("clear\ninput str10 s\n\"foo bar\"\nend\n")
            .unwrap();
        interp.data_changed = false;
        interp.exec_snippet("egen e = ends(s)\n").unwrap();
        assert!(interp.data_changed, "egen ends() must mark dataset dirty");
    }

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn pr12_review_regressions() {
    let dir = temp_dir("pr12-review");
    let _ = fs::create_dir_all(&dir);
    let mut interp = classroom_interpreter(dir.clone());

    // 1. regress y i.a#i.b, noconstant keeps all 6 cells and matches saturated fit.
    interp
        .exec_snippet(
            r#"
clear
input a b y
0 0 1
0 0 2
0 1 3
0 1 4
0 2 5
0 2 6
1 0 7
1 0 8
1 1 9
1 1 10
1 2 11
1 2 12
end
regress y i.a#i.b, noconstant
assert colsof(e(b)) == 6
assert e(r2) > 0.99
regress y i.a#i.b
assert colsof(e(b)) == 6
"#,
        )
        .unwrap();

    // 2. collect: by / bysort fixes (existing if, within-group sort list + gen, unsorted r(5)).
    interp
        .exec_snippet(
            r#"
clear
input id t x
2 20 1
2 10 5
1 20 3
1 10 4
end
collect clear
collect: bysort id: summarize x if x > 2
collect: bysort id (t): generate f = t[1]
assert f[1] == 10 & f[2] == 10 & f[3] == 10 & f[4] == 10
"#,
        )
        .unwrap();

    interp
        .exec_snippet(
            r#"
clear
input id x
2 1
1 2
end
"#,
        )
        .unwrap();
    let err_unsorted = interp
        .exec_snippet("collect: by id: summarize x\n")
        .unwrap_err();
    assert!(
        err_unsorted.contains("not sorted") || crate::errors::split_rc(&err_unsorted).1 == Some(5),
        "expected r(5) for unsorted collect: by, got: {err_unsorted}"
    );

    // 3. collect export overwrite protection & format validation.
    let precious = dir.join("precious.csv");
    fs::write(&precious, "keep,me\n1,2\n").unwrap();
    let err_csv = interp
        .exec_snippet("collect export precious.csv\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_csv).1,
        Some(198),
        "expected r(198) for unsupported csv export, got: {err_csv}"
    );
    assert_eq!(fs::read_to_string(&precious).unwrap(), "keep,me\n1,2\n");

    let existing_txt = dir.join("existing.txt");
    fs::write(&existing_txt, "do not overwrite").unwrap();
    let err_exists = interp
        .exec_snippet("collect export existing.txt\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_exists).1,
        Some(602),
        "expected r(602) without replace, got: {err_exists}"
    );
    assert_eq!(fs::read_to_string(&existing_txt).unwrap(), "do not overwrite");

    // 4. Stale e() results must not leak into collect: summarize / display.
    interp
        .exec_snippet(
            r#"
clear
input x y
1 2
2 5
3 7
4 10
end
regress y x
scalar orig_r2 = e(r2)
collect create clean_sum
collect: summarize x
collect levelsof result
local lvs = s(levels)
assert strpos("`lvs'", "_r_b") == 0
assert strpos("`lvs'", "rmse") == 0
assert strpos("`lvs'", "mean") > 0
assert abs(e(r2) - scalar(orig_r2)) < 1e-12
collect create clean_disp
collect: display 1
collect levelsof result
local lvs2 = s(levels)
assert strpos("`lvs2'", "_r_b") == 0
assert strpos("`lvs2'", "rmse") == 0
"#,
        )
        .unwrap();

    // 5. Misspelled collect subcommands return r(198).
    for bad in [
        "collect stlye row stack\n",
        "collect bogus\n",
        "collect style bogus\n",
        "collect label bogus\n",
        "collect composite bogus\n",
        "collect query bogus\n",
    ] {
        let err = interp.exec_snippet(bad).unwrap_err();
        assert_eq!(
            crate::errors::split_rc(&err).1,
            Some(198),
            "expected r(198) for `{bad}`, got: {err}"
        );
    }

    // 6. collect save / use round-trip preserves cell nformat, composites, stars, header styles.
    interp
        .exec_snippet(
            r#"
collect clear
collect: regress y x
collect style cell result[_r_b], nformat(%9.4f)
collect composite define bse = _r_b _r_se, delimiter(±) trim
collect stars _r_p 0.05 "**" 0.1 "*", attach(_r_b)
collect save roundtrip.stjson, replace
collect clear
collect use roundtrip.stjson
"#,
        )
        .unwrap();
    let rt_json = fs::read_to_string(dir.join("roundtrip.stjson")).unwrap();
    assert!(rt_json.contains("\"%9.4f\""));
    assert!(rt_json.contains("\"bse\""));
    assert!(rt_json.contains("\"stars_spec\""));
    let rt_coll = table_collect::deserialize_collection_json(&rt_json).unwrap();
    assert_eq!(
        rt_coll.dim_level_nformat.get(&("result".to_string(), "_r_b".to_string())).map(String::as_str),
        Some("%9.4f")
    );
    assert!(rt_coll.composites.contains_key("bse"));
    assert!(rt_coll.stars_spec.is_some());

    // 7. UTF-8 invalid format returns r(120) without panic; %9.2e prints Stata exponent.
    let err_fmt = interp
        .exec_snippet("collect style cell, nformat(%9.2é)\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_fmt).1,
        Some(120),
        "expected r(120) for invalid UTF-8 format, got: {err_fmt}"
    );
    assert_eq!(table_collect::apply_nformat("%9.2e", 7.5), "7.50e+00");
    assert_eq!(table_collect::apply_nformat("%9.2e", -0.0), "0.00e+00");

    // 8. Deeply nested .stjson returns r(610) instead of overflowing the stack.
    let deep = format!("{}{}", "[".repeat(500), "]".repeat(500));
    let err_deep = table_collect::deserialize_collection_json(&deep).unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_deep).1,
        Some(610),
        "expected r(610) for deep JSON, got: {err_deep}"
    );

    // 9. PDF export uses WinAnsiEncoding, octal escapes, and multi-page pagination.
    let mut big_text = String::from("Résumé ± 1–2\n");
    for i in 1..=65 {
        big_text.push_str(&format!("line {i}\n"));
    }
    let pdf = String::from_utf8_lossy(&table_collect::render_collection_pdf(&big_text)).into_owned();
    assert!(pdf.contains("/Encoding /WinAnsiEncoding"));
    assert!(pdf.contains("/Count 2"));
    assert!(pdf.contains("\\351")); // é
    assert!(pdf.contains("\\261")); // ±
    assert!(pdf.contains("\\226")); // –

    // 10. echo is no longer a built-in command.
    let err_echo = interp.exec_snippet("echo 11\n").unwrap_err();
    assert!(
        err_echo.to_ascii_lowercase().contains("unknown")
            || err_echo.to_ascii_lowercase().contains("not implemented")
            || crate::errors::split_rc(&err_echo).1 == Some(199),
        "expected unknown command error for echo, got: {err_echo}"
    );

    // 11. collect: margins (without post) collects r(table) without leaking stale e() scalars.
    interp
        .exec_snippet(
            r#"
clear
input y x a
1 2 0
3 4 0
2 3 1
5 6 1
4 5 1
6 7 0
end
regress y x i.a
collect create marg_clean
collect: margins a
collect levelsof result
local mlvs = s(levels)
assert strpos("`mlvs'", "_r_b") > 0
assert strpos("`mlvs'", "r2") == 0
assert strpos("`mlvs'", "rmse") == 0
collect levelsof program_class
assert s(levels) == "rclass"
"#,
        )
        .unwrap();

    // 12. collect: bysort evaluates _n within each group and supports quietly/abbreviated generate.
    interp
        .exec_snippet(
            r#"
clear
input id t x
1 20 100
1 10 10
2 30 200
2 5  20
end
collect create by_n
collect: bysort id: summarize x if _n == 1
collect layout (id) (result[N mean])
collect query row
collect: bysort id (t): quietly generate f1 = t[1]
collect: bysort id (t): gene f2 = t[1]
assert f1[1] == 10 & f1[2] == 10 & f1[3] == 5 & f1[4] == 5
assert f2[1] == 10 & f2[2] == 10 & f2[3] == 5 & f2[4] == 5
"#,
        )
        .unwrap();

    // 13. collect style use does not wipe existing composites, stars_spec, or autolevels.
    let style_only = dir.join("minimal_style.stjson");
    fs::write(&style_only, r#"{"name":"s","global_nformat":"%9.3f","autolevels":{"result":["N"]}}"#).unwrap();
    interp
        .exec_snippet(
            r#"
clear
input y x
1 2
2 5
3 7
4 10
end
collect create su_keep
collect: regress y x
collect style autolevels result _r_b _r_se
collect composite define mybse = _r_b _r_se, delimiter(±) trim
collect stars _r_p 0.05 "**" 0.1 "*", attach(_r_b)
collect style use minimal_style.stjson
"#,
        )
        .unwrap();
    let kept_json = {
        interp.exec_snippet("collect save su_kept.stjson, replace\n").unwrap();
        fs::read_to_string(dir.join("su_kept.stjson")).unwrap()
    };
    let kept_coll = table_collect::deserialize_collection_json(&kept_json).unwrap();
    assert!(kept_coll.composites.contains_key("mybse"));
    assert!(kept_coll.stars_spec.is_some());
    assert!(kept_json.contains("\"_r_b\", \"_r_se\""));

    // 14. collect save/use restores cmdset_counter, is_zero_count, var_labels, extra_table_rows,
    //     and collect use without replace errors with r(110) if collection already exists.
    let rich_json = r#"{
  "name": "rich",
  "cmdset_counter": 3,
  "var_labels": {"x": "My X"},
  "extra_table_rows": ["Pearson chi2 = 1.23"],
  "items": [
    {"tags": {"cmdset": "1", "result": "mean"}, "value": 42.0, "str_value": null, "is_zero_count": true, "result_kind": "mean"}
  ]
}"#;
    fs::write(dir.join("rich.stjson"), rich_json).unwrap();
    interp
        .exec_snippet("collect clear\ncollect use rich.stjson\n")
        .unwrap();
    let err_dup = interp
        .exec_snippet("collect use rich.stjson\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_dup).1,
        Some(110),
        "expected r(110) when overwriting in-memory collection without replace, got: {err_dup}"
    );
    interp
        .exec_snippet(
            r#"
collect: summarize x
collect save rich_after.stjson, replace
"#,
        )
        .unwrap();
    let rich_after_json = fs::read_to_string(dir.join("rich_after.stjson")).unwrap();
    assert!(rich_after_json.contains("\"cmdset_counter\": 4"));
    assert!(rich_after_json.contains("\"is_zero_count\": true"));
    assert!(rich_after_json.contains("\"My X\""));
    assert!(rich_after_json.contains("\"Pearson chi2 = 1.23\""));
    assert!(rich_after_json.contains("\"cmdset\": \"1\""));
    assert!(rich_after_json.contains("\"cmdset\": \"4\""));

    // 15. ib2.a#ib2.b omits 2.a#2.b rather than 1.a#1.b.
    interp
        .exec_snippet(
            r#"
clear
input y a b
10 1 1
12 1 2
14 2 1
20 2 2
11 1 1
13 1 2
15 2 1
21 2 2
end
regress y ib2.a#ib2.b
matrix bb = e(b)
local cols : colnames bb
assert strpos("`cols'", "1.a#1.b") > 0
assert strpos("`cols'", "2.a#2.b") == 0
"#,
        )
        .unwrap();

    // 16. collect export rejects .xls (r(198)) and escapes '|' in Markdown export.
    let err_xls = interp
        .exec_snippet("collect export bad.xls, replace\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_xls).1,
        Some(198),
        "expected r(198) for unsupported .xls export, got: {err_xls}"
    );
    assert!(!dir.join("bad.xls").exists());
    interp
        .exec_snippet(
            r#"
collect clear
collect: regress y a
collect label levels colname a "Pipe | Label", modify
collect layout (colname) (result[_r_b])
collect export pipe.md, replace
"#,
        )
        .unwrap();
    let md_out = fs::read_to_string(dir.join("pipe.md")).unwrap();
    assert!(
        md_out.contains(r"Pipe \| Label"),
        "expected escaped pipe in markdown export, got:\n{md_out}"
    );

    // 17. collect: bysort rejects non-byable commands like predict with r(190).
    let err_by_pred = interp
        .exec_snippet("collect: bysort a: predict p\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_by_pred).1,
        Some(190),
        "expected r(190) for collect: bysort predict, got: {err_by_pred}"
    );

    // 18. poisson honors ib2.a#ib2.b requested base when constant is present,
    //     and keeps all 4 cells under noconstant.
    interp
        .exec_snippet(
            r#"
clear
input y a b
1 1 1
2 1 2
3 2 1
5 2 2
2 1 1
3 1 2
4 2 1
6 2 2
end
poisson y ib2.a#ib2.b
matrix pb = e(b)
local pcols : colnames pb
assert strpos("`pcols'", "1.a#1.b") > 0
assert strpos("`pcols'", "2.a#2.b") == 0
poisson y ib2.a#ib2.b, noconstant
matrix pb_nc = e(b)
local pcols_nc : colnames pb_nc
assert strpos("`pcols_nc'", "1.a#1.b") > 0
assert strpos("`pcols_nc'", "1.a#2.b") > 0
assert strpos("`pcols_nc'", "2.a#1.b") > 0
assert strpos("`pcols_nc'", "2.a#2.b") > 0
"#,
        )
        .unwrap();

    // 19. collect drop _all leaves an empty default that collect use can overwrite without replace,
    //     while overwriting the now non-empty default still returns r(110).
    let def_json = r#"{"name":"default","items":[{"tags":{"cmdset":"1","result":"mean"},"value":7.0,"str_value":null,"is_zero_count":false,"result_kind":"mean"}]}"#;
    fs::write(dir.join("def_saved.stjson"), def_json).unwrap();
    interp
        .exec_snippet("collect drop _all\ncollect use def_saved.stjson\n")
        .unwrap();
    let err_def_dup = interp
        .exec_snippet("collect use def_saved.stjson\n")
        .unwrap_err();
    assert_eq!(
        crate::errors::split_rc(&err_def_dup).1,
        Some(110),
        "expected r(110) when overwriting non-empty default, got: {err_def_dup}"
    );

    // 20. collect style use without replace preserves non-default row_stack/showbase
    //     and deduplicates cell_rules when applied twice.
    let style_rule = r#"{
  "name": "rule_style",
  "cell_rules": [{"factors": [["result", ["_r_b"]]], "nformat": "%8.3f", "sformat": null, "cidelimiter": null, "minimum": null, "maximum": null}]
}"#;
    fs::write(dir.join("rule_style.stjson"), style_rule).unwrap();
    interp
        .exec_snippet(
            r#"
collect clear
collect: poisson y a
collect style row stack
collect style showbase off
collect style use rule_style.stjson
collect style use rule_style.stjson
collect save merged_style.stjson, replace
"#,
        )
        .unwrap();
    let merged_json = fs::read_to_string(dir.join("merged_style.stjson")).unwrap();
    assert!(merged_json.contains("\"row_stack\": true"));
    assert!(merged_json.contains("\"showbase\": \"off\""));
    assert_eq!(
        merged_json.matches("\"%8.3f\"").count(),
        1,
        "expected deduplicated cell_rules, got:\n{merged_json}"
    );

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn review_round_premerge_fixes() {
    let dir = temp_dir("review-premerge-fixes");
    fs::create_dir_all(&dir).unwrap();

    // 1. REPL `.run` enforces `--sandbox` and `.do` fallback.
    let outside = std::env::temp_dir().join(format!("dodo_outside_{}.do", std::process::id()));
    fs::write(&outside, "scalar leaked = 1\n").unwrap();
    fs::write(dir.join("inside.do"), "scalar ok_inside = 42\n").unwrap();
    let mut sandboxed = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "dodo".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 1000,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    assert!(sandboxed.run_repl_do(outside.to_str().unwrap()).is_err());
    assert!(!sandboxed.scalars.contains_key("leaked"));
    sandboxed.run_repl_do("inside").unwrap();
    assert_eq!(sandboxed.scalars.get("ok_inside").and_then(Cell::as_number), Some(42.0));
    let _ = fs::remove_file(&outside);

    // 2. Multi-line `/* ... */` directly after a token still works.
    sandboxed
        .exec_snippet("clear\nset obs 1\ngen x = 1/*\ndisplay \"must not run\"\nerror 999\n*/ + 2\nassert x == 3\n")
        .unwrap();

    // 3. `Cofc()` (%tc -> %tC) and `cofC()` (%tC -> %tc) are inverses across leap seconds.
    sandboxed
        .exec_snippet(
            "scalar tc0 = tc(01jan2017 00:00:00)\n\
             scalar tC0 = Cofc(scalar(tc0))\n\
             assert scalar(tC0) - scalar(tc0) == 27000\n\
             assert cofC(scalar(tC0)) == scalar(tc0)\n",
        )
        .unwrap();

    // 4. `.dtas` rejects unsafe manifest frame names.
    let bad_dtas = dir.join("bad.dtas");
    {
        let f = fs::File::create(&bad_dtas).unwrap();
        let mut zw = zip::ZipWriter::new(f);
        let opts = zip::write::SimpleFileOptions::default();
        zw.start_file("frames.manifest", opts).unwrap();
        std::io::Write::write_all(&mut zw, b"../escape\n").unwrap();
        zw.finish().unwrap();
    }
    let err_dtas = sandboxed.exec_snippet("frames use bad.dtas, clear\n").unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_dtas).1, Some(610));

    // 5. `infix` range parser does not panic on multi-byte UTF-8 before digits.
    fs::write(dir.join("utf8_infix.raw"), "1234\n").unwrap();
    let _ = sandboxed.exec_snippet("infix é1-é2 1-4 using utf8_infix.raw, clear\n");

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn review_round_second_tier_fixes() {
    let dir = temp_dir("review-second-tier");
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());

    // 1. %tb<cal>:<detail>, yearly() century mask, clip() validation, 2-letter weekday.
    fs::write(
        dir.join("simple.stbcal"),
        "version 19.5\ndateformat dmy\nrange 01nov2011 30nov2011\ncenterdate 01nov2011\nomit dayofweek (Sa Su)\n",
    )
    .unwrap();
    interp
        .exec_snippet(
            r#"clear
set obs 1
assert string(3, "%tbsimple:CCYY.NN.DD") == "2011.11.04"
assert yearly("94", "19Y") == 1994
assert clip(5, 1, 10) == 5
assert missing(clip(5, ., 10))
assert missing(clip(5, 10, 2))
assert firstweekdayofmonth(1, 2000, "Mo") == td(03jan2000)
"#,
        )
        .unwrap();
    assert_eq!(
        crate::errors::split_rc(
            &interp
                .exec_snippet("scalar _bad_clip = clip(\"a\", 1, 2)\n")
                .unwrap_err()
        )
        .1,
        Some(109)
    );

    // 2. input str10(a b), egen ends() multi-char punct() & by: rejection, assertnested precision.
    interp
        .exec_snippet(
            r#"clear
input str10(first last) double(parent child)
"Jane" "Doe,Jr;III" 1000000000001 1
"John" "Smith;Sr,IV" 1000000000002 1
end
egen p1 = ends(last), punct(",;")
assert p1 == "Doe" in 1
assert p1 == "Smith" in 2
"#,
        )
        .unwrap();
    assert!(interp.data_changed);
    assert_eq!(
        crate::errors::split_rc(
            &interp
                .exec_snippet("bysort first: egen p2 = ends(last)\n")
                .unwrap_err()
        )
        .1,
        Some(190)
    );
    assert_eq!(
        crate::errors::split_rc(
            &interp
                .exec_snippet("assertnested parent child\n")
                .unwrap_err()
        )
        .1,
        Some(459)
    );

    // 3. Multi-panel `collect export` (.tex & .md) + LaTeX `~` / `^` escaping + matrix hcat user names.
    interp
        .exec_snippet(
            r#"clear
input g x y
1 1 2
1 2 5
2 1 3
2 2 7
end
collect clear
collect: bysort g: summarize y
collect title "Caret ^ and Tilde ~ test"
collect layout (result[N mean]) () (g)
collect export panels.tex, tableonly replace
collect export panels.md, replace
matrix A = (1, 2)
matrix colnames A = c1 c5
matrix B = (3)
matrix colnames B = c9
matrix C = A, B
local cn : colnames C
assert "`cn'" == "c1 c5 c9"
"#,
        )
        .unwrap();
    let tex = fs::read_to_string(dir.join("panels.tex")).unwrap();
    assert!(tex.contains("\\textasciicircum{}"));
    assert!(tex.contains("\\textasciitilde{}"));
    assert_eq!(tex.matches("\\begin{tabular}").count(), 2);
    let md = fs::read_to_string(dir.join("panels.md")).unwrap();
    assert_eq!(md.matches("| --- |").count(), 2);

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn review_round_deep_pass_fixes() {
    let dir = temp_dir("review-deep-pass");
    fs::create_dir_all(&dir).unwrap();

    // 1. `infile` dictionary `using` path enforces `--sandbox`.
    let outside_raw = std::env::temp_dir().join(format!("dodo_outside_{}.raw", std::process::id()));
    fs::write(&outside_raw, "1 2\n").unwrap();
    fs::write(
        dir.join("escape.dct"),
        format!("infile dictionary using \"{}\" {{\n  a b\n}}\n", outside_raw.display()),
    )
    .unwrap();
    let mut sandboxed = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "dodo".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 1000,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    let err_dct = sandboxed.exec_snippet("infile using escape.dct, clear\n").unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_dct).1, Some(603));
    let _ = fs::remove_file(&outside_raw);

    // 2. `import excel <name>` probes `.xlsx` when extension is omitted, and sets `data_changed`.
    sandboxed
        .exec_snippet(
            "clear\ninput a b\n1 10\n2 20\nend\nexport excel mybook.xlsx, firstrow(variables) replace\n\
             clear\nimport excel mybook, firstrow clear\nassert a == 1 & b == 10 in 1\n",
        )
        .unwrap();
    assert!(sandboxed.data_changed);

    // 3. `infix` reversed and zero column ranges return r(198) without underflow panic.
    fs::write(dir.join("sample.raw"), "1234567890\n").unwrap();
    let err_rev = sandboxed
        .exec_snippet("infix x 10-5 using sample.raw, clear\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_rev).1, Some(198));
    let err_zero = sandboxed
        .exec_snippet("infix x 0 using sample.raw, clear\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_zero).1, Some(198));

    // 4. `insobs` rejects `after(0)` and `before(1)` on 0-obs datasets.
    let err_b0 = sandboxed
        .exec_snippet("clear\ninsobs 2, before(1)\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_b0).1, Some(198));
    let err_a0 = sandboxed
        .exec_snippet("clear\nset obs 3\ninsobs 2, after(0)\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_a0).1, Some(198));

    // 5. `splitsample` preserves exact double precision in `cluster()` and `xpose` rejects invalid `_varname`.
    sandboxed
        .exec_snippet(
            "clear\ninput double cid\n1000000000001\n1000000000002\n1000000000003\n1000000000004\nend\n\
             splitsample, gen(s) cluster(cid) nsplit(2) rseed(42)\n\
             tabulate s\nassert r(r) == 2\n",
        )
        .unwrap();
    let err_xp = sandboxed
        .exec_snippet("clear\ninput x str10 _varname\n1 \"bad name\"\nend\nxpose, clear\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_xp).1, Some(198));

    // 6. `frval(frame, var, obs)` Form 2 works even when active frame has a non-link variable named `frame`,
    //    and unadjusted `tc()` returns `.` on `:60` leap seconds while `tC()` parses it.
    sandboxed
        .exec_snippet(
            "clear\nframes reset\nframe create other\nframe other {\n  input z\n  77\n  88\n  end\n}\n\
             input other\n1\nend\n\
             gen got = frval(other, z, 2)\nassert got == 88 in 1\n\
             assert missing(tc(31dec2016 23:59:60))\n\
             assert !missing(tC(31dec2016 23:59:60))\n",
        )
        .unwrap();

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn deep_review_pr12_final_regressions() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_deep_review_final_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);
    let sub = dir.join("subdir");
    let _ = fs::create_dir_all(&sub);
    fs::write(sub.join("a.dta"), b"stub").unwrap();
    fs::write(sub.join("b.txt"), b"stub").unwrap();

    // 1. Lexer preserves shell globs with /*/*/ and does not treat `shellcmd` as shell.
    let lines_bang = crate::lexer::prepare_lines("!rm -rf build/*/*/");
    assert_eq!(lines_bang[0], "!rm -rf build/*/*/");
    let lines_shell = crate::lexer::prepare_lines("shell ls a/*/*/");
    assert_eq!(lines_shell[0], "shell ls a/*/*/");
    let lines_shellcmd = crate::lexer::prepare_lines("shellcmd /* comment\n*/ x");
    assert_eq!(lines_shellcmd.len(), 1);
    assert_eq!(lines_shellcmd[0].trim(), "shellcmd x");

    // 2. Two Interpreters on the same thread have independent collections & collect settings.
    let mut i1 = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 100_000,
        max_loop_iters: 100_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    i1.exec_snippet("collect create c1\nset collect_double off\n").unwrap();
    let mut i2 = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 100_000,
        max_loop_iters: 100_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    i2.exec_snippet("assert c(collect_double) == \"on\"\n").unwrap();
    i1.exec_snippet("collect set c1\nassert c(collect_double) == \"off\"\n").unwrap();

    // 3. Mata `pinv()` handles rank-deficient, zero, tall, wide, and empty matrices.
    i1.exec_snippet(
        "mata:\n\
         A = (1, 2 \\ 2, 4)\n\
         P = pinv(A)\n\
         assert(mreldif(A * P * A, A) < 1e-10)\n\
         Z = J(3, 3, 0)\n\
         assert(all(pinv(Z) :== 0))\n\
         T = (1, 0 \\ 0, 2 \\ 1, 2)\n\
         PT = pinv(T)\n\
         assert(mreldif(T * PT * T, T) < 1e-10)\n\
         W = T'\n\
         PW = pinv(W)\n\
         assert(mreldif(W * PW * W, W) < 1e-10)\n\
         E = J(0, 3, .)\n\
         PE = pinv(E)\n\
         assert(rows(PE) == 3 & cols(PE) == 0)\n\
         end\n",
    )
    .unwrap();

    // 4. `collect export` refuses to overwrite a dangling symlink.
    #[cfg(unix)]
    {
        let dangling = dir.join("dangling.md");
        let _ = std::os::unix::fs::symlink(dir.join("nonexistent_target.md"), &dangling);
        i1.exec_snippet("clear\ninput x\n1\n2\nend\ncollect: summarize x\n").unwrap();
        let err = i1.exec_snippet("collect export dangling.md, replace\n").unwrap_err();
        assert!(err.contains("symlink") || err.contains("603"), "got: {err}");
    }

    // 5. `%td`/`%tc` format tokens (`Dayname`, `dayname`, `Day`, `day`, `am`/`AM`) and `clock()` vs `Clock()`.
    let d_wed = crate::expression::format_with_stata_fmt(21915.0, "%tdDayname"); // 2020-01-01 (Wednesday)
    assert_eq!(d_wed, "Wednesday");
    assert_eq!(crate::expression::format_with_stata_fmt(21915.0, "%tddayname"), "wednesday");
    assert_eq!(crate::expression::format_with_stata_fmt(21915.0, "%tdDay"), "Wed");
    assert_eq!(crate::expression::format_with_stata_fmt(21915.0, "%tdday"), "wed");
    let tc_pm = 21915.0 * 86_400_000.0 + 15.0 * 3_600_000.0; // 15:00
    assert_eq!(crate::expression::format_with_stata_fmt(tc_pm, "%tcDayname_HH:MM_AM"), "Wednesday 15:00 PM");
    i1.exec_snippet(
        "assert missing(clock(\"31dec2016 23:59:60\", \"DMYhms\"))\n\
         assert !missing(Clock(\"31dec2016 23:59:60\", \"DMYhms\"))\n",
    )
    .unwrap();

    // 6. `dir subdir/*.dta` works and sandbox rejects `dir ../*`.
    i1.exec_snippet("dir subdir/*.dta\n").unwrap();
    let err_dir = i1.exec_snippet("dir ../*\n").unwrap_err();
    assert!(err_dir.contains("sandbox violation"), "got: {err_dir}");

    // 7. Sort-order invalidation for in-place `recode`, `mvdecode`, `mvencode`, `dyngen`, `splitsample, replace`.
    for cmd in [
        "recode x (1 = 99)",
        "mvdecode x, mv(1 = .a)",
        "mvencode x, mv(. = 99)",
        "splitsample, gen(x, replace) nsplit(2) rseed(1)",
    ] {
        i1.exec_snippet(&format!(
            "clear\ninput x\n1\n2\n3\n.\nend\nsort x\n{cmd}\n"
        ))
        .unwrap();
        let ds = i1.dataset.as_ref().unwrap();
        assert!(ds.sort_order.is_empty(), "expected sort_order cleared after `{cmd}`");
    }
    i1.exec_snippet(
        "clear\ninput x\n1\n2\n3\nend\nsort x\n\
         quietly dyngen {\n  update x = 10 - x\n}\n",
    )
    .unwrap();
    assert!(i1.dataset.as_ref().unwrap().sort_order.is_empty());

    // 8. `range` accepts spaced expressions and sets `c(changed) == 1`.
    i1.exec_snippet(
        "clear\nrange theta 0 (2 * _pi) 5\n\
         assert _N == 5\n\
         assert c(changed) == 1\n\
         assert abs(theta[5] - 2 * _pi) < 1e-5\n",
    )
    .unwrap();

    // 9. `bysort id: dyngen { ... }` sets `_n` within each `id` group.
    i1.exec_snippet(
        "clear\ninput id x\n1 10\n1 20\n2 100\n2 200\nend\n\
         bysort id: dyngen {\n  update x = _n\n}\n\
         assert x[1] == 1\nassert x[2] == 2\nassert x[3] == 1\nassert x[4] == 2\n",
    )
    .unwrap();

    // 10. `set level 90` flows into collected CI label.
    i1.exec_snippet(
        "clear\ninput y x\n1 1\n2 2\n3 4\n4 5\n5 7\nend\n\
         set level 90\n\
         collect create ci90\n\
         collect: regress y x\n\
         collect label list result _r_ci, all\n\
         set level 95\n",
    )
    .unwrap();
    assert!(i1.collections.collections.get("ci90").is_some_and(|c| (c.ci_level - 90.0).abs() < 1e-9));

    // 11. `notes` precedence with a variable named `dta`, `notes renumber`, and unknown subcmd error.
    i1.exec_snippet(
        "clear\ninput dta\n1\nend\n\
         notes dta: var note 1\n\
         notes dta: var note 2\n\
         notes dta: var note 3\n\
         notes drop dta in 2\n\
         notes renumber dta\n",
    )
    .unwrap();
    let ds = i1.dataset.as_ref().unwrap();
    assert!(
        ds.characteristics
            .iter()
            .any(|c| c.target().as_variable_name() == "dta" && c.name() == "note2" && c.value() == "var note 3")
    );
    let err_notes = i1.exec_snippet("notes boguscmd\n").unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_notes).1, Some(198));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn post_pr12_review_regressions() {
    let dir = std::env::temp_dir().join(format!(
        "dodo_post_pr12_review_{}",
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let _ = fs::create_dir_all(&dir);
    let mut it = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 50,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    // 1. `dyngen` expands local/global macros in `by_prefix`, body `update`, and `} if ...`.
    it.exec_snippet(
        "clear\n\
         input id t x\n1 1 10\n1 2 0\n2 1 20\n2 2 0\nend\n\
         local g id\n\
         local v x\n\
         local rho 2\n\
         local t0 2\n\
         bysort `g': dyngen {\n\
           update `v' = `rho' * `v'[_n-1]\n\
         } if t >= `t0'\n\
         assert x[1] == 10\n\
         assert x[2] == 20\n\
         assert x[3] == 20\n\
         assert x[4] == 40\n",
    )
    .unwrap();

    // 2. `range` enforces `max_obs`, rejects non-finite bounds, and clears string `sort_order`.
    let err_max = it.exec_snippet("clear\nrange x 0 1 100\n").unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_max).1, Some(901));
    for bad in ["NaN", "inf", "-inf"] {
        let e1 = it
            .exec_snippet(&format!("clear\nrange x {bad} 1 5\n"))
            .unwrap_err();
        assert_eq!(crate::errors::split_rc(&e1).1, Some(198));
        let e2 = it
            .exec_snippet(&format!("clear\nrange x 0 {bad} 5\n"))
            .unwrap_err();
        assert_eq!(crate::errors::split_rc(&e2).1, Some(198));
    }
    it.exec_snippet(
        "clear\ninput str4 s\n\"b\"\n\"c\"\nend\nsort s\nrange x 0 1 5\n",
    )
    .unwrap();
    assert!(it.dataset.as_ref().unwrap().sort_order.is_empty());

    // 3. `collect` renders `"90% CI"` header after `set level 90` and uses Student-t p-value when `e(df_r)` is set.
    it.exec_snippet(
        "clear\ninput y x\n1 1\n2 2\n3 4\n4 5\n5 7\nend\n\
         set level 90\n\
         collect create ci90_lbl\n\
         collect: regress y x\n\
         collect layout (colname) (result[_r_b _r_ci])\n\
         set level 95\n",
    )
    .unwrap();
    {
        let coll = it.collections.collections.get("ci90_lbl").unwrap();
        assert_eq!(coll.get_level_label("result", "_r_ci"), "90% CI");
    }
    // Check fallback `r(table)` uses Student-t p-value rather than normal z when `e(df_r)` is present.
    it.exec_snippet(
        "clear\ninput y x\n1 1\n3 2\n2 3\n5 4\n4 5\nend\n\
         regress y x\n\
         scalar __t = _b[x] / _se[x]\n\
         scalar __df = e(df_r)\n\
         scalar __pt = 2 * ttail(__df, abs(__t))\n\
         scalar __pz = 2 * normal(-abs(__t))\n\
         assert abs(__pt - __pz) > 1e-2\n",
    )
    .unwrap();
    it.r_matrices.remove("table");
    it.exec_snippet("collect create fallback_t\n").unwrap();
    it.ingest_command_results("fallback_t", "", &[], "regress y x", true, true);
    let expected_pt = {
        let env = it.scalar_env();
        evaluate("__pt", &env).unwrap().as_number().unwrap()
    };
    let fb_coll = it.collections.collections.get("fallback_t").unwrap();
    let got_p = fb_coll
        .items
        .iter()
        .find(|item| {
            item.tags.get("result").map(String::as_str) == Some("_r_p")
                && item.tags.get("colname").map(String::as_str) == Some("x")
        })
        .map(|item| item.value);
    assert!(
        got_p.is_some_and(|p| (p - expected_pt).abs() < 1e-6),
        "expected fallback _r_p={expected_pt}, got {got_p:?}"
    );

    // 4. `input ..., automatic` preserves existing value-label codes and allocates max+1.
    it.exec_snippet(
        "clear\n\
         label define sexlbl 1 \"Male\" 2 \"Female\"\n\
         input sex:sexlbl, automatic\n\
         Male\n\
         Other\n\
         end\n\
         assert sex[1] == 1\n\
         assert sex[2] == 3\n",
    )
    .unwrap();
    let ds = it.dataset.as_ref().unwrap();
    let vl = ds
        .value_labels
        .iter()
        .find(|v| v.name() == "sexlbl")
        .unwrap();
    assert!(vl.entries().iter().any(|e| e.value() == 1 && e.label() == "Male"));
    assert!(vl.entries().iter().any(|e| e.value() == 2 && e.label() == "Female"));
    assert!(vl.entries().iter().any(|e| e.value() == 3 && e.label() == "Other"));

    // 5. Glued and space-delimited leap-second inputs in `clock()` vs `Clock()`.
    it.exec_snippet(
        "assert missing(clock(\"20161231235960\", \"YMDhms\"))\n\
         assert missing(clock(\"31dec2016 23 59 60\", \"DMYhms\"))\n\
         assert Clock(\"20161231235960\", \"YMDhms\") == tC(31dec2016 23:59:60)\n\
         assert Clock(\"31dec2016 23 59 60\", \"DMYhms\") == tC(31dec2016 23:59:60)\n",
    )
    .unwrap();

    // 6. `%tb` formatting in `display` resolves `<cal>.stbcal` from `self.cwd`.
    fs::write(
        dir.join("simplecal.stbcal"),
        "version 19\nrange 01jan2020 31jan2020\ncenterdate 01jan2020\n",
    )
    .unwrap();
    it.exec_snippet("local d : display %tbsimplecal 0\nassert \"`d'\" == \"01jan2020\"\n")
        .unwrap();

    // 7. `pctile` rejects `nq - 1 > _N` with r(2001) and validates `genp()` before mutating dataset.
    let err_nq = it
        .exec_snippet("clear\ninput x\n1\n2\nend\npctile p = x, nquantiles(5)\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_nq).1, Some(2001));
    let err_gp = it
        .exec_snippet("clear\ninput x\n1\n2\n3\n4\nend\npctile p = x, nq(3) genp(x)\n")
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_gp).1, Some(110));
    assert!(it.dataset.as_ref().unwrap().variable_index("p").is_none());

    // 8. Completions & help subcommands include newly added entries.
    assert!(crate::help::subcommands_for("collect").unwrap().contains(&"addtags"));
    for cmd in ["dir", "ls", "infix", "pctile", "qqplot", "sample", "shell", "snapshot", "varmanage"] {
        assert!(crate::repl::STATA_COMMANDS.contains(&cmd), "missing {cmd}");
    }
    let bash_comp = crate::completions::generate(crate::completions::Shell::Bash);
    assert!(bash_comp.contains("--no-color"));

    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn expr_file_io_sandbox_and_modes() {
    let base = std::env::temp_dir().join(format!(
        "dodo_expr_io_sandbox_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let work = base.join("work");
    let outside = base.join("outside.txt");
    fs::create_dir_all(&work).unwrap();
    fs::write(&outside, "secret").unwrap();
    #[cfg(unix)]
    std::os::unix::fs::symlink(&outside, work.join("link.txt")).unwrap();

    let mut it = Interpreter::new(RunOptions {
        workdir: work.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 50,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    // Relative write, read, append, overwrite protection
    it.exec_snippet(
        r#"
        assert filewrite("ok.txt", "hello") == 5
        assert fileexists("ok.txt") == 1
        scalar s = fileread("ok.txt")
        assert s == "hello"
        assert filereaderror(s) == 0
        assert filewrite("ok.txt", "!", 2) == 1
        assert fileread("ok.txt") == "hello!"
        assert filewrite("ok.txt", "new", 1) == 3
        assert fileread("ok.txt") == "new"
        scalar m = fileread("no_such_file.txt")
        assert filereaderror(m) == 601
        "#,
    )
    .unwrap();

    // mode 0 refuses overwrite
    let err_exists = it
        .exec_snippet(r#"scalar n = filewrite("ok.txt", "x")"#)
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_exists).1, Some(602));

    // Sandbox blocks traversal, absolute paths, and symlink escapes
    it.exec_snippet(
        r#"
        assert fileexists("../outside.txt") == 0
        assert filereaderror(fileread("../outside.txt")) == 603
        "#,
    )
    .unwrap();
    let abs_outside = outside.to_string_lossy().replace('\\', "/");
    it.exec_snippet(&format!(
        "assert fileexists(\"{abs_outside}\") == 0\nassert filereaderror(fileread(\"{abs_outside}\")) == 603\n"
    ))
    .unwrap();
    let err_w_trav = it
        .exec_snippet(r#"scalar n = filewrite("../escape.txt", "bad", 1)"#)
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_w_trav).1, Some(603));

    #[cfg(unix)]
    {
        it.exec_snippet(
            r#"
            assert fileexists("link.txt") == 0
            assert filereaderror(fileread("link.txt")) == 603
            "#,
        )
        .unwrap();
        let err_w_link = it
            .exec_snippet(r#"scalar n = filewrite("link.txt", "bad", 1)"#)
            .unwrap_err();
        assert_eq!(crate::errors::split_rc(&err_w_link).1, Some(603));
        assert_eq!(fs::read_to_string(&outside).unwrap(), "secret");
    }

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn batch3_string_unicode_regex_functions() {
    let dir = std::env::temp_dir().join(format!("dodo_batch3_{}", std::process::id()));
    let _ = fs::create_dir_all(&dir);
    let mut it = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: false,
        max_obs: 50,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    it.exec_snippet(
        r#"
        assert regexmatch("abc123", "(?<num>[0-9]+)") == 1
        assert regexcapture(1) == "123"
        assert regexcapturenamed("num") == "123"
        assert regexreplace("abc123abc456", "[0-9]+", "X") == "abcXabc456"
        assert regexreplaceall("abc123abc456", "[0-9]+", "X") == "abcXabcX"
        assert indexnot("abc", "ab") == 3
        assert soundex("Ashcraft") == "A226"
        assert soundex_nara("Ashcraft") == "A261"
        assert tobytes("abc") == "\d097\d098\d099"
        assert tobytes("abc", 1) == "\x61\x62\x63"
        assert uisdigit("5") == 1
        assert uisletter("a") == 1
        assert ustrfix(char(200)) == uchar(65533)
        assert strlen(char(200)) == 1
        assert ustrfrom("caf" + char(233), "latin1", 1) == "café"
        assert ustrto("café!", "ascii", 2) == "caf!"
        assert ustrto("café!", "ascii", 3) == "caf"
        assert ustrleft("médiane", 3) == "méd"
        assert ustrright("médiane", 3) == "ane"
        assert ustrpos("médiane", "édi") == 2
        assert ustrtohex("abc") == "\u0061\u0062\u0063"
        assert ustrunescape(char(92) + "u0061" + char(92) + "u0062") == "ab"
        assert ustrword("Parlez-vous français", 1, "fr") == "Parlez"
        assert ustrwordcount("Parlez-vous français", "fr") == 4
        assert usubinstr("de très près", "ès", "es", 1) == "de tres près"
        assert collatorlocale("en us texas", 0) == "en_US_TEXAS"
        assert wordbreaklocale("en us texas", 1) == "en_US"
        assert wordbreaklocale("en us texas", 2) == "root"
        assert wordbreaklocale("ja JP", 2) == "ja"
        "#,
    )
    .unwrap();
    let e1 = it.exec_snippet(r#"display strcat("a", "b")"#).unwrap_err();
    assert_eq!(crate::errors::split_rc(&e1).1, Some(133));
    let e2 = it.exec_snippet(r#"display strdup("a", 3)"#).unwrap_err();
    assert_eq!(crate::errors::split_rc(&e2).1, Some(133));
    let _ = fs::remove_dir_all(&dir);
}

#[test]
fn fn_pr_review_regressions() {
    let base = std::env::temp_dir().join(format!(
        "dodo_fn_review_{}_{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let work = base.join("work");
    let outside = base.join("outside.txt");
    fs::create_dir_all(&work).unwrap();
    fs::write(&outside, "secret").unwrap();

    let mut it = Interpreter::new(RunOptions {
        workdir: work.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 50,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    it.exec_snippet(
        r#"
        * 1. ustrcompareex alt index (8), ustrsortkeyex fr index (8), locale-aware ustrcompare
        assert ustrcompareex("a-b", "ab", "en", 1, -1, -1, -1, -1, 1, -1) == 0
        assert ustrcompareex("a-b", "ab", "en", 1, -1, -1, -1, -1, 0, -1) != 0
        assert ustrsortkeyex("cote", "fr", 2, -1, -1, -1, -1, -1, 1) != ustrsortkeyex("cote", "fr", 2, -1, -1, -1, -1, -1, 0)
        assert ustrcompare("z", "ö", "sv") == -1
        assert ustrcompare("z", "ö", "de") == 1

        * 2. Byte-based substr() vs Unicode char-based usubstr()
        assert strlen(substr("médiane", 1, 2)) == 2
        assert usubstr("médiane", 1, 2) == "mé"

        * 3. Lossless raw byte round-trip for filewrite/fileread
        assert filewrite("raw.bin", char(200), 1) == 1
        assert fileread("raw.bin") == char(200)
        assert strlen(fileread("raw.bin")) == 1

        * 4. sweep() propagates missing values on off-pivot entries
        matrix A = (2, 1 \ ., 3)
        matrix B = sweep(A, 1)
        assert missing(B[2, 1]) == 1
        assert missing(B[2, 2]) == 1
        assert abs(B[1, 1] - 0.5) < 1e-12

        * 5. Row-level sandbox enforcement inside generate
        clear
        set obs 1
        gen double e = filereaderror(fileread("../outside.txt"))
        assert e[1] == 603
        "#,
    )
    .unwrap();

    // 6. filewrite rejects invalid replace modes (-1, 3, 99) with r(198)
    for bad in ["-1", "3", "99"] {
        let err = it
            .exec_snippet(&format!(r#"scalar n = filewrite("bad.txt", "x", {bad})"#))
            .unwrap_err();
        assert_eq!(crate::errors::split_rc(&err).1, Some(198), "mode={bad}: {err}");
    }

    // 7. Parse-time EvalEnv::scalar fails closed on file I/O (default allow_file_io=false, sandbox=true)
    let parse_env = crate::expression::EvalEnv::scalar("", &work);
    assert!(!parse_env.allow_file_io && parse_env.sandbox);
    let err_parse = crate::expression::evaluate(r#"filewrite("evil.txt", "x", 1)"#, &parse_env)
        .unwrap_err();
    assert_eq!(crate::errors::split_rc(&err_parse).1, Some(603), "{err_parse}");
    assert!(!work.join("evil.txt").exists());

    let _ = fs::remove_dir_all(&base);
}

#[test]
fn bayesmh_evaluator_runs_custom_stata_program_per_iteration() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 20\n\
         gen x = _n\n\
         gen y = 10 + 2 * x + mod(_n, 3) - 1\n\
         program define custom_shift_eval\n\
           version 19\n\
           args lnfj lnprior xb var\n\
           tempname sd\n\
           scalar `sd' = sqrt(`var')\n\
           quietly replace `lnfj' = lnnormalden($MH_y, `xb', `sd') if $MH_touse\n\
           scalar `lnprior' = -0.5 * ((`var' - 50)^2) / 0.25\n\
         end\n\
         set seed 14\n\
         bayesmh y x, evaluator(custom_shift_eval, parameters({var})) mcmcsize(500) burnin(200) rseed(14)\n",
    )
    .unwrap();

    let mean_mat = it.e_matrices.get("mean").expect("e(mean) should be stored");
    let var_mean = mean_mat.get(0, 2);
    assert!(
        var_mean > 35.0,
        "expected custom prior near 50 to pull {{var}} posterior mean above 35 (OLS s2 < 5), got {var_mean}"
    );
    assert!(!it.globals.contains_key("MH_y"));
    assert!(!it.globals.contains_key("MH_touse"));
    assert!(!it.globals.contains_key("MH_n"));
    let ds = it.dataset.as_ref().unwrap();
    assert!(
        ds.variables.iter().all(|v| !v.name.starts_with("__mh_")),
        "scratch __mh_* variables leaked into dataset"
    );
    assert!(
        it.scalars.keys().all(|k| !k.starts_with("__00")),
        "tempname scalars leaked into interpreter: {:?}",
        it.scalars.keys().filter(|k| k.starts_with("__00")).collect::<Vec<_>>()
    );
}

#[test]
fn bma_enumeration_coefsample_predict_stats_and_graphs_work() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 24\n\
         gen x1 = _n\n\
         gen x2 = mod(_n, 5) - 2\n\
         gen x3 = sin(_n)\n\
         gen y = 3 + 1.5 * x1 + 0.1 * mod(_n, 3)\n\
         bmaregress y x1 x2 x3\n\
         bmaregress, noheader inputorder\n\
         bmacoefsample, mcmcsize(400) rseed(18) nodots\n\
         bayesstats summary {x1} {sigma2}\n\
         bmapredict pmean, mean\n\
         bmapredict lo hi, cri rseed(18)\n\
         bmastats pip\n\
         bmastats models, top(4)\n\
         bmastats msize, constant\n\
         bmastats lps\n\
         bmastats jointness x1 x2\n\
         bmagraph coefdensity {x1}\n\
         bmagraph msize\n\
         bmagraph pmp, cumulative\n\
         bmagraph varmap, top(4) equalwidths\n",
    )
    .unwrap();

    assert_eq!(it.e_results.get("k_models").and_then(|c| c.as_number()), Some(8.0));
    assert!(it.e_matrices.contains_key("b_bma"));
    let pip = it.e_matrices.get("pip").expect("e(pip) stored");
    assert!(pip.get(0, 0) > 0.99, "expected strong predictor x1 PIP > 0.99, got {}", pip.get(0, 0));
    assert!(it.last_graph_svg.as_deref().is_some_and(|s| s.contains("<svg")));
    let ds = it.dataset.as_ref().unwrap();
    assert!(ds.variable_index("pmean").is_some());
    assert!(ds.variable_index("lo").is_some());
    assert!(ds.variable_index("hi").is_some());
}

#[test]
fn fin_review_stbcal_omit_and_full_months() {
    let cal_txt = "\
version 1
purpose \"Test calendar\"
dateformat dmy
range 01jan2021 31dec2023
omit dayofweek (Sa Su)
omit date 25dec* and (+1) if dow(Su)
omit date 25december2021
omit date 1sept*
";
    let cal = crate::expression::parse_stbcal("test", cal_txt, "test.stbcal").expect("parse_stbcal succeeds");
    let td = |s: &str| -> f64 {
        let env = crate::expression::EvalEnv::scalar("tester", Path::new("."));
        match crate::expression::evaluate(&format!("td({s})"), &env).unwrap() {
            Cell::Number(v) => v,
            other => panic!("expected numeric td({s}), got {other:?}"),
        }
    };
    // 25 Dec 2023 is a Monday -> must be omitted unconditionally even with `and (+1) if dow(Su)`
    assert!(!cal.included_days.contains(&td("25dec2023")), "Monday Dec 25 2023 must be omitted");
    // 25 Dec 2022 is a Sunday -> both Dec 25 and Dec 26 must be omitted
    assert!(!cal.included_days.contains(&td("25dec2022")));
    assert!(!cal.included_days.contains(&td("26dec2022")));
    // Full month name and `sept`
    assert!(!cal.included_days.contains(&td("25dec2021")));
    assert!(!cal.included_days.contains(&td("1sep2022")));

    // Multi-day if dow(Sa Su) without `omit dayofweek` so weekend dates are observable
    let multi_dow_txt = "\
version 1
purpose \"Multi-day dow\"
dateformat dmy
range 01jan2021 31dec2023
omit date 01jan* and (+1) if dow(Sa Su)
";
    let cal_md = crate::expression::parse_stbcal("multidow", multi_dow_txt, "multidow.stbcal")
        .expect("parse_stbcal multi-day dow succeeds");
    // 1 Jan 2022 is Saturday -> omits Jan 1 and Jan 2, keeps Jan 3
    assert!(!cal_md.included_days.contains(&td("1jan2022")));
    assert!(!cal_md.included_days.contains(&td("2jan2022")));
    assert!(cal_md.included_days.contains(&td("3jan2022")));
    // 1 Jan 2023 is Sunday -> omits Jan 1 and Jan 2, keeps Jan 3
    assert!(!cal_md.included_days.contains(&td("1jan2023")));
    assert!(!cal_md.included_days.contains(&td("2jan2023")));
    assert!(cal_md.included_days.contains(&td("3jan2023")));
    // 1 Jan 2021 is Friday -> omits Jan 1, keeps Jan 2
    assert!(!cal_md.included_days.contains(&td("1jan2021")));
    assert!(cal_md.included_days.contains(&td("2jan2021")));

    // Multiple `and` clauses
    let multi_and_txt = "\
version 1
purpose \"Multi-and\"
dateformat dmy
range 01jan2020 31dec2022
omit date 04jul* and (-1) if dow(Sa) and (+1) if dow(Su)
";
    let cal_ma = crate::expression::parse_stbcal("multiand", multi_and_txt, "multiand.stbcal")
        .expect("parse_stbcal multi-and succeeds");
    // 4 Jul 2020 is Saturday -> omits Jul 3 and Jul 4, keeps Jul 6
    assert!(!cal_ma.included_days.contains(&td("3jul2020")));
    assert!(!cal_ma.included_days.contains(&td("4jul2020")));
    assert!(cal_ma.included_days.contains(&td("6jul2020")));
    // 4 Jul 2021 is Sunday -> omits Jul 4 and Jul 5, keeps Jul 2
    assert!(!cal_ma.included_days.contains(&td("4jul2021")));
    assert!(!cal_ma.included_days.contains(&td("5jul2021")));
    assert!(cal_ma.included_days.contains(&td("2jul2021")));
    // 4 Jul 2022 is Monday -> omits Jul 4, keeps Jul 3 and Jul 5
    assert!(!cal_ma.included_days.contains(&td("4jul2022")));
    assert!(cal_ma.included_days.contains(&td("3jul2022")));
    assert!(cal_ma.included_days.contains(&td("5jul2022")));

    // Invalid empty/unknown dow() conditions return None
    let empty_dow_txt = "\
version 1
dateformat dmy
range 01jan2021 31dec2021
omit date 01jan* and (+1) if dow()
";
    assert!(crate::expression::parse_stbcal("bad1", empty_dow_txt, "bad1.stbcal").is_none());
    let bad_dow_txt = "\
version 1
dateformat dmy
range 01jan2021 31dec2021
omit date 01jan* and (+1) if dow(Sa Foo)
";
    assert!(crate::expression::parse_stbcal("bad2", bad_dow_txt, "bad2.stbcal").is_none());
}

#[test]
fn fin_review_finsummarize_weights_and_validation() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 6\n\
         gen t = _n\n\
         tsset t\n\
         gen y = cond(_n==1, 1, cond(_n==2, 2, cond(_n==3, 4, cond(_n==4, 3, cond(_n==5, 5, 6)))))\n\
         gen m = cond(_n==1, 1, cond(_n==2, 1.5, cond(_n==3, 2, cond(_n==4, 2.5, cond(_n==5, 3, 4)))))\n\
         gen double w1 = cond(_n<=3, 0.1, 0.7/3)\n\
         gen double w2 = w1 * 1000\n\
         finsummarize y [aw=w1], detail\n\
         matrix B1 = r(b)\n\
         matrix V1 = r(V)\n\
         finsummarize y [aw=w2], detail\n\
         matrix B2 = r(b)\n\
         matrix V2 = r(V)\n",
    )
    .unwrap();
    let b1 = it.matrices.get("B1").unwrap();
    let b2 = it.matrices.get("B2").unwrap();
    let v1 = it.matrices.get("V1").unwrap();
    let v2 = it.matrices.get("V2").unwrap();
    for j in 0..b1.cols {
        assert!(b1.data[j].is_finite(), "aweight sum=1 produced non-finite b[{j}]");
        assert!((b1.data[j] - b2.data[j]).abs() < 1e-12, "aweight not scale-invariant in b[{j}]");
    }
    for j in 0..v1.data.len() {
        assert!((v1.data[j] - v2.data[j]).abs() < 1e-12, "aweight not scale-invariant in V[{j}]");
    }

    // fweight must match replicated observations on N, b, and V (robust and cluster)
    it.exec_snippet(
        "clear\n\
         set obs 4\n\
         gen t = _n\n\
         tsset t\n\
         gen y = cond(_n==1, 1.0, cond(_n==2, 2.0, cond(_n==3, 4.0, 5.0)))\n\
         gen g = cond(_n<=2, 1, 2)\n\
         gen fw = cond(_n==1, 2, cond(_n==2, 1, cond(_n==3, 3, 2)))\n\
         finsummarize y [fw=fw], detail post\n\
         scalar N_FW = e(N)\n\
         matrix B_FW = e(b)\n\
         matrix V_FW = e(V)\n\
         finsummarize y [fw=fw], detail vce(cluster g)\n\
         matrix VC_FW = r(V)\n\
         expand fw\n\
         replace t = _n\n\
         tsset t\n\
         finsummarize y, detail post\n\
         scalar N_REP = e(N)\n\
         matrix B_REP = e(b)\n\
         matrix V_REP = e(V)\n\
         finsummarize y, detail vce(cluster g)\n\
         matrix VC_REP = r(V)\n",
    )
    .unwrap();
    assert_eq!(it.scalars.get("N_FW").and_then(Cell::as_number), Some(8.0));
    assert_eq!(it.scalars.get("N_REP").and_then(Cell::as_number), Some(8.0));
    let b_fw = it.matrices.get("B_FW").unwrap();
    let b_rep = it.matrices.get("B_REP").unwrap();
    let v_fw = it.matrices.get("V_FW").unwrap();
    let v_rep = it.matrices.get("V_REP").unwrap();
    let vc_fw = it.matrices.get("VC_FW").unwrap();
    let vc_rep = it.matrices.get("VC_REP").unwrap();
    for j in 0..b_fw.cols {
        assert!((b_fw.data[j] - b_rep.data[j]).abs() < 1e-10);
    }
    for j in 0..v_fw.data.len() {
        assert!((v_fw.data[j] - v_rep.data[j]).abs() < 1e-10);
        assert!((vc_fw.data[j] - vc_rep.data[j]).abs() < 1e-10);
    }

    // Error checks: pw/iw r(101), non-integer fw r(401), vce(unadjusted) r(198), benchmark(, adjust) without rfrate() r(198)
    it.exec_snippet("gen bad_fw = 1.5").unwrap();
    assert!(it.exec_snippet("finsummarize y [pw=fw]").unwrap_err().contains("101"));
    assert!(it.exec_snippet("finsummarize y [fw=bad_fw]").unwrap_err().contains("401"));
    assert!(it.exec_snippet("finsummarize y, detail vce(unadjusted)").unwrap_err().contains("198"));
    assert!(it.exec_snippet("finsummarize y, benchmark(y, adjust)").unwrap_err().contains("198"));
}

#[test]
fn fin_review_tdelta_panel_and_gaps() {
    let mut it = fuzz_interpreter();
    // delta(2) persists across intervening r-class command (summarize)
    it.exec_snippet(
        "clear\n\
         set obs 6\n\
         gen t = _n * 2\n\
         gen y = t * 10\n\
         tsset t, delta(2)\n\
         summarize y\n\
         finreturns y, simple(ry) nopreview\n\
         list t L.y in 1/3\n\
         tsreport\n",
    )
    .unwrap();
    let ds = it.dataset.as_ref().unwrap();
    let ry_col = ds.variable_index("ry").unwrap();
    assert!(ds.rows[0][ry_col].as_number().is_none());
    assert!((ds.rows[1][ry_col].as_number().unwrap() - 1.0).abs() < 1e-12); // (40-20)/20
    assert_eq!(it.r_results.get("N_gaps").and_then(|c| c.as_number()), Some(0.0));

    // Panel list L.y must not collide across panels, and [FIN] rejects panel data with r(451)
    let mut itp = fuzz_interpreter();
    itp.exec_snippet(
        "clear\n\
         set obs 6\n\
         gen id = cond(_n<=3, 1, 2)\n\
         gen t = mod(_n-1, 3) + 1\n\
         gen y = id * 100 + t\n\
         xtset id t\n",
    )
    .unwrap();
    let d_p = itp.dataset.as_ref().unwrap();
    let (_, _, ly) = super::fin_cmds::eval_var_or_ts_col(d_p, "t", Some("id"), 1.0, "L.y").unwrap();
    assert_eq!(ly[0], None);
    assert_eq!(ly[1], Some(101.0));
    assert_eq!(ly[3], None); // panel 2 t=1 must NOT pull from panel 1 t=1
    assert_eq!(ly[4], Some(201.0));
    assert!(itp.exec_snippet("finreturns y, simple(ry) nopreview").unwrap_err().contains("451"));

    // Gapped time series: arima handles gap via Kalman step; arch & finvalrisk ewma/arch reject gaps with r(498)
    let mut itg = fuzz_interpreter();
    itg.exec_snippet(
        "clear\n\
         set obs 30\n\
         gen t = _n\n\
         gen y = sin(_n * 0.6) + 0.3 * cos(_n * 1.1)\n\
         drop if t == 10\n\
         tsset t\n\
         arima y, ar(1) nolog\n",
    )
    .unwrap();
    assert_eq!(itg.e_results.get("N").and_then(|c| c.as_number()), Some(29.0));
    let ll_gapped = itg.e_results.get("ll").and_then(|c| c.as_number()).unwrap();
    itg.exec_snippet("capture arch y, arch(1) nolog\n").unwrap();
    assert!(itg.exec_snippet("arch y, arch(1) nolog").unwrap_err().contains("498"));
    assert!(itg.exec_snippet("finvalrisk y, model(ewma)").unwrap_err().contains("498"));
    assert!(itg.exec_snippet("finvalrisk y, model(arch, arch(1))").unwrap_err().contains("498"));
    // Verify gap-collapsed series gives a different log-likelihood than the gapped Kalman fit
    itg.exec_snippet(
        "replace t = _n\n\
         tsset t\n\
         arima y, ar(1) nolog\n",
    )
    .unwrap();
    let ll_dense = itg.e_results.get("ll").and_then(|c| c.as_number()).unwrap();
    assert!((ll_gapped - ll_dense).abs() > 1e-6);
}

#[test]
fn fin_review_arima_diff_predict_sigma_ci_and_var_esample() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 60\n\
         gen t = _n\n\
         tsset t\n\
         gen double x = sin(_n * 0.25) + 0.1 * _n\n\
         gen double y = 2.0 * x + 0.05 * _n + cos(_n * 0.4)\n\
         arima y x, arima(1,1,1) nolog\n\
         matrix RT = r(table)\n\
         predict double yhat\n\
         predict double rhat, residuals\n\
         estat summarize\n\
         matrix ES = r(stats)\n",
    )
    .unwrap();
    assert_eq!(it.e_results.get("depvar").and_then(|c| match c { Cell::String(s) => Some(s.as_str()), _ => None }), Some("y"));
    let rt = it.matrices.get("RT").unwrap();
    let sig_j = rt.col_names.iter().position(|c| c == "sigma").unwrap();
    let ll_sig = rt.get(4, sig_j);
    let p_sig = rt.get(3, sig_j);
    let z_sig = rt.get(2, sig_j);
    assert!(ll_sig >= 0.0, "/sigma CI lower bound must be truncated at 0, got {ll_sig}");
    let one_sided_p = 1.0 - crate::regression::normal_cdf(z_sig.abs());
    assert!((p_sig - one_sided_p).abs() < 1e-12, "/sigma p-value should be one-sided");

    // On level scale, y[t] - yhat[t] == rhat[t]
    let ds = it.dataset.as_ref().unwrap();
    let yc = ds.variable_index("y").unwrap();
    let yhc = ds.variable_index("yhat").unwrap();
    let rc = ds.variable_index("rhat").unwrap();
    for r in 2..ds.row_count() {
        let diff = (ds.rows[r][yc].as_number().unwrap() - ds.rows[r][yhc].as_number().unwrap())
            - ds.rows[r][rc].as_number().unwrap();
        assert!(diff.abs() < 1e-10, "level prediction mismatch at row {r}: {diff}");
    }
    // estat summarize after arima populates r(stats) and excludes /sigma
    let es = it.matrices.get("ES").unwrap();
    assert!(es.row_names.iter().any(|n| n == "y"));
    assert!(!es.row_names.iter().any(|n| n == "sigma"));

    // var populates e(sample) and estat summarize works after var
    it.exec_snippet(
        "var y x, lags(1/2)\n\
         estat summarize\n\
         matrix VS = r(stats)\n",
    )
    .unwrap();
    let e_samp = it.e_sample.as_ref().expect("var sets e(sample)");
    assert_eq!(e_samp.iter().filter(|&&b| b).count(), 58);
    assert_eq!(it.matrices.get("VS").unwrap().cols, 4);
}

#[test]
fn fin_review_estimates_roundtrip_capm_and_arch() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 40\n\
         gen t = _n\n\
         tsset t\n\
         gen m = sin(_n * 0.5) + 0.2 * cos(_n * 1.1)\n\
         gen y1 = 0.01 + 1.2 * m + 0.3 * sin(_n * 1.7)\n\
         gen y2 = -0.02 + 0.8 * m + 0.25 * cos(_n * 1.3)\n\
         finregress capm y1 y2 = m\n\
         estimates store m_capm\n\
         arch y1, arch(1) garch(1) nolog\n\
         estimates store m_arch\n\
         estimates restore m_capm\n\
         estat grstest, finite\n\
         predict p_capm\n\
         estimates restore m_arch\n\
         predict h_arch, variance\n",
    )
    .unwrap();
    assert!(it.last_capm.is_none(), "restoring arch should clear stale last_capm");
    assert!(it.last_arch.is_some());
    let ds = it.dataset.as_ref().unwrap();
    assert!(ds.variable_index("p_capm").is_some());
    assert!(ds.variable_index("h_arch").is_some());
}

#[test]
fn fin_review_capm_mixed_ts_fv_adjust_and_intercept_only() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 40\n\
         gen t = _n\n\
         tsset t\n\
         gen rf = 0.1\n\
         gen f1 = sin(_n * 0.5)\n\
         gen f2 = cos(_n * 0.7)\n\
         gen grp = mod(_n, 2)\n\
         gen y1 = 0.2 + 1.1 * f1 + 0.3 * f2 + 0.05 * sin(_n * 1.9)\n\
         gen y2 = 0.1 + 0.7 * f1 - 0.2 * f2 + 0.05 * cos(_n * 1.5)\n\
         finregress capm y1 = f1 L.f1\n\
         finregress capm y1 = i.grp c.f1\n\
         predict pf\n\
         finregress capm y1 y2\n\
         estat grstest, finite\n\
         finregress capm y1 = f1 f2, rfrate(rf) adjust(f1-f2)\n",
    )
    .unwrap();
    let ds = it.dataset.as_ref().unwrap();
    let pfc = ds.variable_index("pf").unwrap();
    assert!(ds.rows[5][pfc].as_number().is_some());
    assert!(it.exec_snippet("finregress capm y1 = f1, rfrate(rf) adjust(typo)").unwrap_err().contains("111"));
}

#[test]
fn fin_review_forecast_armax_and_simulate_stats() {
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 40\n\
         gen t = _n\n\
         tsset t\n\
         gen x = sin(_n * 0.4) + 0.05 * _n\n\
         gen y = 1.0 + 2.0 * x + 0.3 * cos(_n * 0.9)\n\
         arima y x, ar(1) nolog\n\
         estimates store m_armax\n\
         forecast create fc_m, replace\n\
         forecast estimates m_armax\n\
         set seed 12345\n\
         forecast solve, begin(35) end(40) prefix(fa_) simulate(betas errors, reps(40) statistic(mean, prefix(m_)) statistic(variance, prefix(v_)) statistic(stddev, prefix(sd_)))\n",
    )
    .unwrap();
    let ds = it.dataset.as_ref().unwrap();
    let vc = ds.variable_index("v_y").unwrap();
    let sdc = ds.variable_index("sd_y").unwrap();
    let fac = ds.variable_index("fa_y").unwrap();
    let f39 = ds.rows[39][fac].as_number().unwrap();
    // Exogenous x at t=40 is ~4.0, so 1 + 2*4 ~ 9 (far from ~2 if exog were dropped)
    assert!(f39 > 4.0, "ARMAX forecast should include exogenous x, got {f39}");
    let v39 = ds.rows[39][vc].as_number().unwrap();
    let sd39 = ds.rows[39][sdc].as_number().unwrap();
    assert!(v39 > 0.0);
    assert!((sd39 * sd39 - v39).abs() < 1e-10);

    // Linear equation simulation produces nonzero stddev and unknown statistic errors r(198)
    it.exec_snippet(
        "regress y x\n\
         estimates store m_lin\n\
         forecast create fc_l, replace\n\
         forecast estimates m_lin\n\
         set seed 12345\n\
         forecast solve, begin(35) end(40) prefix(fl_) simulate(betas errors, reps(30) statistic(stddev, prefix(sdl_)))\n",
    )
    .unwrap();
    let sdl = it.dataset.as_ref().unwrap().variable_index("sdl_y").unwrap();
    assert!(it.dataset.as_ref().unwrap().rows[39][sdl].as_number().unwrap() > 0.0);
    assert!(
        it.exec_snippet("forecast solve, begin(35) end(40) prefix(fx_) simulate(errors, reps(10) statistic(bogus, prefix(b_)))")
            .unwrap_err()
            .contains("198")
    );
}

#[test]
fn fin_review_bcal_sandbox_and_lower_severity_polish() {
    // bcal webcopy blocked in sandbox mode with r(603)
    let mut its = Interpreter::new(RunOptions {
        workdir: temp_dir("sandbox_bcal"),
        ignore_cd: true,
        username: "tester".to_string(),
        quiet: true,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 100_000,
        max_loop_iters: 10_000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });
    assert!(its.exec_snippet("bcal webcopy _nyse").unwrap_err().contains("603"));

    // ReturnKind::Annual allows curr == 0.0 -> -1.0
    assert_eq!(
        crate::fin::compute_return_value(crate::fin::ReturnKind::Annual, 10.0, 0.0, 12.0, None, None),
        Some(-1.0)
    );
    // std_ged_quantile returns finite for normal input and does not crash
    let q = crate::fin::std_ged_quantile(0.05, 1.5);
    assert!(q.is_finite() && q < 0.0);

    // finreturns duplicate newvars, preview(noobs), preview(if ...)
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 5\n\
         gen t = _n\n\
         tsset t\n\
         gen p = 10 + _n\n\
         gen q = 20 + _n\n\
         gen r = 30 + _n\n",
    )
    .unwrap();
    assert!(it.exec_snippet("finreturns p, simple(dup) log(dup)").unwrap_err().contains("110"));
    assert!(it.dataset.as_ref().unwrap().variable_index("dup").is_none());
    it.exec_snippet("finreturns p, simple(rp) preview(noobs)").unwrap();
    it.exec_snippet("finreturns p, simple(rp2) preview(if !missing(rp2))").unwrap();

    // finportfolio at() validation, column-vector row_names, sort(), iterate(2)
    it.exec_snippet("matrix WCOL = (0.2 \\ 0.3 \\ 0.5)\nmatrix rownames WCOL = p q r\n").unwrap();
    assert!(it.exec_snippet("finportfolio fixed p q r, at(0.1 0.2 0.3 0.4)").unwrap_err().contains("198"));
    it.exec_snippet("matrix WBAD = (0.5, 0.5)").unwrap();
    assert!(it.exec_snippet("finportfolio fixed p q r, at(WBAD)").unwrap_err().contains("503"));
    it.exec_snippet("finportfolio fixed p q r, at(WCOL) sort(asc)").unwrap();
    assert!(it.exec_snippet("finportfolio equal p q r, sort(bogus)").unwrap_err().contains("198"));

    // finvalrisk bare options rejected and arima(1,1,0) noconstant forwarded
    assert!(it.exec_snippet("finvalrisk p, model").unwrap_err().contains("198"));
    assert!(it.exec_snippet("finvalrisk p, percentiles").unwrap_err().contains("198"));
    assert!(it.exec_snippet("finvalrisk p, levels").unwrap_err().contains("198"));
    it.exec_snippet(
        "clear\n\
         set obs 40\n\
         gen t = _n\n\
         tsset t\n\
         gen y = _n + sin(_n * 0.5)\n\
         finvalrisk y, model(arima, arima(1,1,0) noconstant)\n",
    )
    .unwrap();
    assert!(it.r_matrices.get("table").unwrap().get(0, 3).is_finite());
}

#[test]
fn fin_review2_edge_cases() {
    // 1. finvalrisk with model(arima, ar(1)) on a gapped series averages only observed slots.
    let mut itv = fuzz_interpreter();
    itv.exec_snippet(
        "clear\n\
         set obs 40\n\
         gen t = _n\n\
         gen double y = 10.0 * (t == 20) + 0.3 * sin(t * 0.7)\n\
         drop if t >= 15 & t <= 19\n\
         tsset t\n\
         finvalrisk y, model(arima, ar(1))\n",
    )
    .unwrap();
    let tv_dense = itv.r_matrices.get("table").unwrap().get(0, 2);
    // Also verify directly via fit_arima + observed-only mean vs all-grid mean.
    let (obs_mean, all_mean) = {
        let ds = itv.dataset.as_ref().unwrap();
        let tc = ds.variable_index("t").unwrap();
        let yc = ds.variable_index("y").unwrap();
        let mut grid = vec![f64::NAN; 40];
        for r in 0..ds.row_count() {
            let ti = ds.rows[r][tc].as_number().unwrap() as usize;
            grid[ti - 1] = ds.rows[r][yc].as_number().unwrap();
        }
        let exog = vec![Vec::new(); 40];
        let fit = crate::ts_models::fit_arima("y", &grid, &[], &exog, 0, &[1], &[], true, 300).unwrap();
        let z = crate::ts_models::var_normal_z(5.0);
        let obs_vals: Vec<f64> = fit
            .fitted_in_sample
            .iter()
            .zip(grid.iter())
            .filter_map(|(&p, &o)| (o.is_finite() && p.is_finite()).then_some(p + z * fit.sigma))
            .collect();
        let all_vals: Vec<f64> = fit
            .fitted_in_sample
            .iter()
            .filter(|p| p.is_finite())
            .map(|&p| p + z * fit.sigma)
            .collect();
        (
            obs_vals.iter().sum::<f64>() / obs_vals.len() as f64,
            all_vals.iter().sum::<f64>() / all_vals.len() as f64,
        )
    };
    assert!((tv_dense - obs_mean).abs() < 1e-10, "expected obs-only VaR {obs_mean}, got {tv_dense}");
    assert!((tv_dense - all_mean).abs() > 1e-3, "expected obs-only VaR to differ from gap-included mean {all_mean}");

    // 2. predict after arch with `if t >= 20` primes at e(tmin) == 20, matching subset estimation.
    let mut ita = fuzz_interpreter();
    ita.exec_snippet(
        "clear\n\
         set obs 60\n\
         gen t = _n\n\
         tsset t\n\
         gen double y = 0.2 + sin(t * 1.3) * cond(t < 20, 5.0, 1.0) + 0.4 * cos(t * 0.7)\n\
         arch y if t >= 20, arch(1) garch(1) nolog\n\
         predict double h_sub, variance\n\
         keep if t >= 20\n\
         arch y, arch(1) garch(1) nolog\n\
         predict double h_kept, variance\n",
    )
    .unwrap();
    let dsa = ita.dataset.as_ref().unwrap();
    let hs = dsa.variable_index("h_sub").unwrap();
    let hk = dsa.variable_index("h_kept").unwrap();
    for r in 0..dsa.row_count() {
        let a = dsa.rows[r][hs].as_number().unwrap();
        let b = dsa.rows[r][hk].as_number().unwrap();
        assert!((a - b).abs() < 1e-10, "subset-primed arch variance mismatch at row {r}: {a} vs {b}");
    }

    // 3. finsummarize rejects fweight + vce(hac) with r(101).
    let mut itf = fuzz_interpreter();
    itf.exec_snippet(
        "clear\n\
         set obs 8\n\
         gen t = _n\n\
         tsset t\n\
         gen double y = _n * 0.5 + sin(_n)\n\
         gen fw = cond(_n <= 4, 2, 1)\n",
    )
    .unwrap();
    assert!(itf.exec_snippet("finsummarize y [fw=fw], detail vce(hac nwest 2)").unwrap_err().contains("101"));

    // 4. finregress capm weights: fweight matches replicated obs (unadjusted, robust, cluster),
    //    aweight drops zero weights & is scale-invariant, all-zero fails, pw/nonint/fw+hac rejected.
    let mut itc = fuzz_interpreter();
    itc.exec_snippet(
        "clear\n\
         set obs 8\n\
         gen t = _n\n\
         tsset t\n\
         gen double m = sin(_n * 0.8) + 0.1 * _n\n\
         gen double y = 0.2 + 1.1 * m + 0.3 * cos(_n * 1.3)\n\
         gen g = cond(_n <= 4, 1, 2)\n\
         gen fw = cond(_n <= 3, 2, cond(_n == 8, 0, 1))\n\
         gen double aw1 = cond(_n == 8, 0, cond(_n <= 4, 0.1, 0.2))\n\
         gen double aw2 = aw1 * 100\n\
         gen double az = 0\n\
         gen double bad_fw = 1.5\n\
         finregress capm y = m [aw=aw1]\n\
         matrix BA1 = e(b)\n\
         scalar NA1 = e(N)\n\
         finregress capm y = m [aw=aw2]\n\
         matrix BA2 = e(b)\n\
         finregress capm y = m [fw=fw], vce(unadjusted)\n\
         scalar N_U = e(N)\n\
         matrix B_U = e(b)\n\
         matrix V_U = e(V)\n\
         finregress capm y = m [fw=fw], vce(robust)\n\
         matrix V_R = e(V)\n\
         finregress capm y = m [fw=fw], vce(cluster g)\n\
         matrix V_C = e(V)\n\
         drop if fw == 0\n\
         expand fw\n\
         replace t = _n\n\
         tsset t\n\
         finregress capm y = m, vce(unadjusted)\n\
         scalar NR_U = e(N)\n\
         matrix BR_U = e(b)\n\
         matrix VR_U = e(V)\n\
         finregress capm y = m, vce(robust)\n\
         matrix VR_R = e(V)\n\
         finregress capm y = m, vce(cluster g)\n\
         matrix VR_C = e(V)\n",
    )
    .unwrap();
    assert_eq!(itc.scalars.get("NA1").and_then(Cell::as_number), Some(7.0));
    let ba1 = itc.matrices.get("BA1").unwrap();
    let ba2 = itc.matrices.get("BA2").unwrap();
    for j in 0..ba1.cols {
        assert!((ba1.data[j] - ba2.data[j]).abs() < 1e-12);
    }
    assert_eq!(itc.scalars.get("N_U").and_then(Cell::as_number), Some(10.0));
    assert_eq!(itc.scalars.get("NR_U").and_then(Cell::as_number), Some(10.0));
    for (a, b) in [("B_U", "BR_U"), ("V_U", "VR_U"), ("V_R", "VR_R"), ("V_C", "VR_C")] {
        let ma = itc.matrices.get(a).unwrap();
        let mb = itc.matrices.get(b).unwrap();
        for j in 0..ma.data.len() {
            assert!((ma.data[j] - mb.data[j]).abs() < 1e-10, "capm fweight mismatch in {a}[{j}]: {} vs {}", ma.data[j], mb.data[j]);
        }
    }
    itc.exec_snippet("gen fw2 = 1").unwrap();
    assert!(itc.exec_snippet("finregress capm y = m [aw=az]").unwrap_err().contains("2000")
        || itc.exec_snippet("finregress capm y = m [aw=az]").unwrap_err().contains("498"));
    assert!(itc.exec_snippet("finregress capm y = m [pw=fw2]").unwrap_err().contains("101"));
    assert!(itc.exec_snippet("finregress capm y = m [fw=bad_fw]").unwrap_err().contains("401"));
    assert!(itc.exec_snippet("finregress capm y = m [fw=fw2], vce(hac nwest 2)").unwrap_err().contains("101"));

    // 5. estat archlm aligns residuals on a regular time grid across gaps.
    let mut itl = fuzz_interpreter();
    itl.exec_snippet(
        "clear\n\
         set obs 30\n\
         gen t = _n\n\
         gen double x = cos(_n * 0.4)\n\
         gen double y = 1.0 + 2.0 * x + sin(_n * 1.1) * cond(mod(_n, 5) == 0, 4.0, 0.5)\n\
         drop if t == 10 | t == 15\n\
         tsset t\n\
         regress y x\n\
         estat archlm, lags(1)\n\
         matrix AG = r(arch)\n\
         replace t = _n\n\
         tsset t\n\
         regress y x\n\
         estat archlm, lags(1)\n\
         matrix AD = r(arch)\n",
    )
    .unwrap();
    let ag = itl.matrices.get("AG").unwrap().data[0];
    let ad = itl.matrices.get("AD").unwrap().data[0];
    assert!((ag - ad).abs() > 1e-4, "expected gapped archlm {ag} to differ from dense {ad}");

    // 6. finportfolio at(matname) rejects unmatched nonzero custom names, ignores zero-weight extras.
    let mut itp = fuzz_interpreter();
    itp.exec_snippet(
        "clear\n\
         set obs 10\n\
         gen t = _n\n\
         tsset t\n\
         gen double a = 0.1 + 0.02 * sin(_n)\n\
         gen double b = 0.2 + 0.03 * cos(_n)\n\
         matrix WBAD = (0.4, 0.6, 0.2)\n\
         matrix colnames WBAD = a b typo\n\
         matrix WZERO = (0.4, 0.6, 0.0)\n\
         matrix colnames WZERO = a b extra\n",
    )
    .unwrap();
    assert!(itp.exec_snippet("finportfolio fixed a b, at(WBAD)").unwrap_err().contains("111"));
    itp.exec_snippet("finportfolio fixed a b, at(WZERO)").unwrap();

    // 7. arimasoc forwards arimaopts(noconstant iterate(100)).
    itp.exec_snippet("arimasoc a, maxar(1) maxma(1) arimaopts(noconstant iterate(100))").unwrap();
    assert!(itp.r_matrices.contains_key("table"));

    // 8. finregress capm, vce(unadjusted) leaves e(vcetype) unset and replays cleanly.
    itp.exec_snippet("finregress capm b = a, vce(unadjusted)").unwrap();
    assert_eq!(itp.e_results.get("vce"), Some(&Cell::String("unadjusted".into())));
    assert_eq!(itp.e_results.get("vcetype"), None);
    itp.exec_snippet("finregress").unwrap();
    assert_eq!(itp.e_results.get("vcetype"), None);
}

#[test]
fn fin_review_3_safety_and_edge_cases() {
    // 1. T = 2 with vce(hac nwest opt) must not panic on Ord::clamp(1, 0).
    let mut it = fuzz_interpreter();
    it.exec_snippet(
        "clear\n\
         set obs 4\n\
         gen t = _n\n\
         tsset t\n\
         gen double y = _n * 1.5 + sin(_n)\n\
         finsummarize y in 1/2, detail vce(hac nwest opt)\n\
         scalar H_LAG = r(hac_lag)\n\
         finregress capm y = in 1/2, vce(hac nwest opt)\n",
    )
    .unwrap();
    assert_eq!(it.scalars.get("H_LAG").and_then(Cell::as_number), Some(0.0));
    assert_eq!(it.e_results.get("cmd"), Some(&Cell::String("finregress".into())));

    // 2. estat archlm rejects panel-tsset data with r(451).
    let mut ip = fuzz_interpreter();
    ip.exec_snippet(
        "clear\n\
         set obs 12\n\
         gen id = cond(_n <= 6, 1, 2)\n\
         gen t = mod(_n - 1, 6) + 1\n\
         tsset id t\n\
         gen double x = cos(_n * 0.7)\n\
         gen double y = 1 + 2 * x + sin(_n * 1.3)\n\
         regress y x\n",
    )
    .unwrap();
    assert!(ip.exec_snippet("estat archlm, lags(1)").unwrap_err().contains("451"));

    // 3. finregress fmb generate() validates all target names and duplicates atomically.
    let mut ifmb = fuzz_interpreter();
    ifmb.exec_snippet(
        "clear\n\
         set obs 20\n\
         gen t = _n\n\
         tsset t\n\
         gen double f1 = sin(_n * 0.5) + 0.05 * _n\n\
         gen double y1 = 0.2 + 0.8 * f1 + 0.1 * cos(_n * 1.1)\n\
         gen double y2 = 0.1 + 1.5 * f1 + 0.15 * sin(_n * 1.7)\n\
         gen double y3 = -0.1 + 0.4 * f1 + 0.2 * cos(_n * 2.3)\n",
    )
    .unwrap();
    assert!(ifmb.exec_snippet("finregress fmb y1 y2 y3 = f1, generate(fresh_col f1)").unwrap_err().contains("110"));
    assert!(ifmb.dataset.as_ref().unwrap().variable_index("fresh_col").is_none());
    assert!(ifmb.exec_snippet("finregress fmb y1 y2 y3 = f1, generate(dup dup)").unwrap_err().contains("110"));
    assert!(ifmb.dataset.as_ref().unwrap().variable_index("dup").is_none());
    assert!(ifmb.exec_snippet("finregress fmb y1 y2 y3 = f1, generate(*)").unwrap_err().contains("198"));
}

#[test]
fn h2o_commands_report_unimplemented_without_shadowing_user_programs() {
    let target = temp_dir("h2o-commands");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "h2o init",
        "h2oframe put, into(x)",
        "_h2oframe dir",
        "h2oml gbm y x",
        "h2omlest",
        "h2omlestat metrics",
        "h2omlexplore",
        "h2omlgof",
        "h2omlgraph roc",
        "h2omlpostestframe",
        "h2omlpredict yhat",
        "h2omlselect",
        "h2omltree",
    ] {
        let err = it.exec_command(cmd, true).unwrap_err();
        assert_eq!(
            crate::errors::error_to_rc(&err),
            199,
            "unexpected return code for `{cmd}`: {err}"
        );
        let shown = crate::errors::strip_rc(&err);
        assert!(
            shown.contains("Machine Learning using H2O is currently not implemented in Dodo"),
            "unexpected message for `{cmd}`: {shown}"
        );
        let token = cmd.split_whitespace().next().unwrap();
        assert!(
            shown.contains(&format!("(command: {token})")),
            "message should name `{token}`: {shown}"
        );
    }

    it.exec_snippet("capture h2o init\n").unwrap();
    assert_eq!(it.last_rc, 199);

    it.exec_snippet(
        "global mock_h2o_ran 0\n\
         program define h2o\n\
             global mock_h2o_ran 1\n\
         end\n\
         capture h2o init\n\
         assert $mock_h2o_ran == 1\n",
    )
    .unwrap();
    assert_eq!(it.last_rc, 0);

    fs::write(
        target.join("h2oframe.ado"),
        "program define h2oframe\n    global mock_ado_ran 1\nend\n",
    )
    .unwrap();
    it.options.adopath.push(target.clone());
    it.exec_snippet(
        "global mock_ado_ran 0\n\
         h2oframe put, into(x)\n\
         assert $mock_ado_ran == 1\n",
    )
    .unwrap();

    fs::remove_dir_all(&target).ok();
}

#[test]
fn logging_cmdlog_settings_and_profile_do() {
    let dir = temp_dir("logging_unit");
    fs::create_dir_all(&dir).unwrap();
    let mut it = Interpreter::new(RunOptions {
        workdir: dir.clone(),
        ignore_cd: false,
        username: "tester".to_string(),
        quiet: false,
        stata_version: StataVersion::V19,
        allow_gui_noop: false,
        sandbox: true,
        max_obs: 1000,
        max_loop_iters: 1000,
        timeout_secs: None,
        adopath: Vec::new(),
        no_profile: false,
    });

    it.exec_snippet(
        "assert c(linesize) == 80\n\
         assert c(logtype) == \"smcl\"\n\
         assert c(logmsg) == \"on\"\n\
         set linesize 100\n\
         assert c(linesize) == 100\n\
         capture set linesize 10\n\
         assert _rc == 198\n\
         set logtype text, permanently\n\
         assert c(logtype) == \"text\"\n\
         set logmsg off\n\
         assert c(logmsg) == \"off\"\n\
         set logmsg on\n\
         assert strlen(c(current_date)) >= 10\n\
         assert strlen(c(current_time)) == 8\n",
    )
    .unwrap();

    it.exec_snippet(
        "log using myrun, replace\n\
         assert r(type) == \"text\"\n\
         assert r(status) == \"on\"\n\
         set obs 3\n\
         gen x = _n * 10\n\
         summarize x\n\
         log off\n\
         assert r(status) == \"off\"\n\
         display \"HIDDEN_WHILE_PAUSED\"\n\
         log on\n\
         assert r(status) == \"on\"\n\
         display \"VISIBLE_AFTER_RESUME\"\n\
         log query\n\
         assert r(status) == \"on\"\n\
         log close\n\
         assert r(status) == \"off\"\n\
         capture log close\n\
         assert _rc == 606\n",
    )
    .unwrap();

    let log_text = fs::read_to_string(dir.join("myrun.log")).unwrap();
    assert!(log_text.contains("log type:  text"));
    assert!(log_text.contains(". summarize x"));
    assert!(log_text.contains("Variable        Obs        Mean"), "got:\n{log_text}");
    assert!(log_text.contains("paused on:"));
    assert!(log_text.contains("resumed on:"));
    assert!(!log_text.contains("HIDDEN_WHILE_PAUSED"));
    assert!(log_text.contains("VISIBLE_AFTER_RESUME"));
    assert!(log_text.contains("closed on:"));
    assert!(!log_text.contains("{smcl}"));

    fs::write(dir.join("profile.do"), "global FROM_PROFILE 123\n").unwrap();
    let found = it.run_profile().unwrap();
    assert_eq!(found, Some(dir.join("profile.do")));
    it.exec_snippet("assert \"$FROM_PROFILE\" == \"123\"\n").unwrap();

    fs::remove_dir_all(&dir).ok();
}

#[test]
fn bannerless_log_off_flushes_partial_line() {
    let dir = temp_dir("log_off_flush");
    fs::create_dir_all(&dir).unwrap();
    let mut it = classroom_interpreter(dir.clone());
    it.options.quiet = false;
    it.exec_snippet(
        "log using \"partial.log\", text replace\n\
         mata: printf(\"PARTIAL_BEFORE_OFF\")\n\
         quietly log off\n",
    )
    .unwrap();
    let before_close = fs::read_to_string(dir.join("partial.log")).unwrap();
    assert!(
        !before_close.contains("paused on:"),
        "expected bannerless log off, got:\n{before_close}"
    );
    assert!(
        before_close.contains("PARTIAL_BEFORE_OFF"),
        "expected partial line flushed on bannerless log off, got:\n{before_close}"
    );
    it.exec_snippet("log close\n").unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn shared_timeout_budget_persists_across_profile_and_script() {
    let dir = temp_dir("shared_timeout_budget");
    fs::create_dir_all(&dir).unwrap();
    let profile_path = dir.join("profile.do");
    let main_path = dir.join("main.do");
    fs::write(&profile_path, "global PROF_OK 1\n").unwrap();
    fs::write(&main_path, "assert \"$PROF_OK\" == \"1\"\n").unwrap();

    let mut it = classroom_interpreter(dir.clone());
    it.options.timeout_secs = Some(5);
    let armed = it.begin_timeout_budget();
    assert!(armed);
    let d0 = it.deadline;
    assert!(d0.is_some());
    it.run_profile_path(&profile_path).unwrap();
    assert_eq!(it.deadline, d0);
    it.run_file(&main_path).unwrap();
    assert_eq!(it.deadline, d0);
    it.end_timeout_budget(armed);
    assert!(it.deadline.is_none());

    fs::remove_dir_all(&dir).ok();
}

#[cfg(unix)]
#[test]
fn dangling_symlink_log_collision_returns_604() {
    let dir = temp_dir("dangling_symlink_log");
    fs::create_dir_all(&dir).unwrap();
    let real_path = dir.join("real.log");
    let link_path = dir.join("a.log");
    std::os::unix::fs::symlink(&real_path, &link_path).unwrap();

    let mut it = classroom_interpreter(dir.clone());
    it.exec_snippet(
        "log using \"a.log\", text replace\n\
         capture log using \"real.log\", text replace name(other)\n\
         assert _rc == 604\n\
         log close\n",
    )
    .unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn xi_term_followed_by_glued_comma_keeps_options() {
    let target = temp_dir("xi-comma");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 40",
        "gen g = mod(_n, 3)",
        "gen x = _n / 10",
        "gen y = x + g + sin(_n)",
        "xi: reg y i.g*x, robust",
        "xi: reg y i.g*x , robust",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    fs::remove_dir_all(&target).ok();
}

#[test]
fn if_qualifier_without_space_before_parenthesis() {
    let target = temp_dir("if-paren");
    let mut it = classroom_interpreter(target.clone());
    it.exec_command("clear", true).unwrap();
    it.exec_command("set obs 10", true).unwrap();
    it.exec_command("gen x = _n", true).unwrap();
    it.exec_command("count if(x > 6)", true).unwrap();
    it.exec_command("global nn = r(N)", true).unwrap();
    assert_eq!(it.globals.get("nn").map(String::as_str), Some("4"));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn egen_pctile_with_p_option() {
    let target = temp_dir("egen-pctile");
    let mut it = classroom_interpreter(target.clone());
    it.exec_command("clear", true).unwrap();
    it.exec_command("set obs 10", true).unwrap();
    it.exec_command("gen x = _n", true).unwrap();
    it.exec_command("egen p80 = pctile(x), p(80)", true).unwrap();
    it.exec_command("global v = p80[1]", true).unwrap();
    // Stata: n*p/100 = 8 is an integer, so the average of the 8th and 9th values.
    assert_eq!(it.globals.get("v").map(String::as_str), Some("8.5"));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn stset_failure_accepts_single_equals() {
    let target = temp_dir("stset-eq");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 12",
        "gen t = _n",
        "gen d = mod(_n, 2)",
        "stset t, failure(d=1)",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    fs::remove_dir_all(&target).ok();
}

#[test]
fn ivregress_drops_collinear_instruments_instead_of_failing() {
    let target = temp_dir("iv-collinear");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 60",
        "gen z1 = sin(_n)",
        "gen z2 = z1",
        "gen w = cos(_n * 1.7)",
        "gen e = z1 + w + sin(_n * 2.3)",
        "gen y = 2 * e + w + cos(_n * 3.1)",
        "gen w2 = w",
        "ivregress 2sls y (e = z1) w, robust",
        "global b1 = _b[e]",
        "global s1 = _se[e]",
        "ivregress 2sls y (e = z1 z2) w w2, robust",
        "global b2 = _b[e]",
        "global s2 = _se[e]",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    let g = |k: &str| it.globals.get(k).and_then(|v| v.parse::<f64>().ok()).unwrap();
    assert!((g("b1") - g("b2")).abs() < 1e-9, "b: {} vs {}", g("b1"), g("b2"));
    assert!((g("s1") - g("s2")).abs() < 1e-9, "se: {} vs {}", g("s1"), g("s2"));
    // Pruning must not hide under-identification: 2 endogenous, 1 distinct instrument.
    it.exec_command("gen e2 = z1 + cos(_n * 0.37)", true).unwrap();
    let err = it
        .exec_command("ivregress 2sls y (e e2 = z1 z2) w, robust", true)
        .unwrap_err();
    assert!(err.contains("not identified"), "unexpected error: {err}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn matrix_accum_keeps_repeated_variables() {
    let target = temp_dir("accum-dup");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 20",
        "gen x = _n",
        "gen z = x^2",
        "gen one = 1",
        "matrix accum A = x one z x one, nocons",
        "global r = rowsof(A)",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    assert_eq!(it.globals.get("r").map(String::as_str), Some("5"));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn matrix_accum_accepts_expression_weights() {
    let target = temp_dir("accum-expr-weight");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 5",
        "gen x = _n",
        "gen r = 2",
        "matrix accum A = x [iw = r^2], nocons",
        "global a = A[1,1]",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    // sum of 4 * x^2 for x = 1..5
    assert_eq!(it.globals.get("a").map(String::as_str), Some("220"));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn url_arguments_are_staged_and_rewritten() {
    // No network needed: only check URL detection and that sandbox mode refuses downloads.
    assert!(Interpreter::is_url("https://example.org/a.csv?x=1"));
    assert!(Interpreter::is_url("HTTP://example.org/a.csv"));
    assert!(!Interpreter::is_url("data/https_notes.csv"));
    let target = temp_dir("url-sandbox");
    let mut it = classroom_interpreter(target.clone());
    it.options.sandbox = true;
    let err = it
        .exec_command("copy \"https://example.org/a.csv\" \"a.csv\", replace", true)
        .unwrap_err();
    assert!(err.contains("sandbox"), "unexpected error: {err}");
    let err = it
        .exec_command("import delimited \"https://example.org/a.csv\", clear", true)
        .unwrap_err();
    assert!(err.contains("sandbox"), "unexpected error: {err}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn review_edge_cases_matrix_accum_egen_stset() {
    let target = temp_dir("review-edge");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 6",
        "gen x1 = _n",
        "gen x2 = _n^2",
        "gen x3 = 1",
        "gen d = mod(_n, 2)",
        "gen t = _n",
    ] {
        it.exec_command(cmd, true).unwrap();
    }
    // spaced range `x1 - x3` is one range of three variables
    it.exec_command("matrix accum A = x1 - x3, nocons", true).unwrap();
    it.exec_command("global r = rowsof(A)", true).unwrap();
    assert_eq!(it.globals.get("r").map(String::as_str), Some("3"));
    // typos in the weight expression are errors, not silently-empty sums
    assert!(it.exec_command("matrix accum B = x1 [aw = nonexist], nocons", true).is_err());
    assert!(it.exec_command("matrix accum B = x1 [iw = 1 +], nocons", true).is_err());
    // negative weights: iweights allowed, others r(402)
    it.exec_command("gen neg = -1", true).unwrap();
    it.exec_command("matrix accum C = x1 [iw = neg], nocons", true).unwrap();
    it.exec_command("global c = C[1,1]", true).unwrap();
    assert_eq!(it.globals.get("c").map(String::as_str), Some("-91"));
    let err = it.exec_command("matrix accum C2 = x1 [aw = neg], nocons", true).unwrap_err();
    assert!(err.contains("negative weights"), "{err}");
    // egen pctile p(): strictly between 0 and 100; only valid for pctile
    assert!(it.exec_command("egen q0 = pctile(x1), p(0)", true).is_err());
    assert!(it.exec_command("egen q1 = pctile(x1), p(100)", true).is_err());
    assert!(it.exec_command("egen m = mean(x1), p(80)", true).is_err());
    // stset failure(): only = / == numlist
    assert!(it.exec_command("stset t, failure(d != 1)", true).is_err());
    assert!(it.exec_command("stset t, failure(d >= 1)", true).is_err());
    it.exec_command("stset t, failure(d = 0/1)", true).unwrap();

    // if!(cond) and if~(cond) qualifiers, plus top-level if(cond) / if!(cond) blocks
    it.exec_command("count if!(x1 > 4)", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(4.0)));
    it.exec_command("count if~(x1 > 4)", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(4.0)));
    let lines = prepare_lines("if(1 == 1) {\ndisplay \"ok\"\n}\nif!(1 == 2) {\ndisplay \"ok2\"\n}\n");
    let mut idx = 0;
    let stmts = parse_statements(&lines, &mut idx, false, 0).unwrap();
    assert_eq!(stmts.len(), 2);
    assert!(matches!(stmts[0], Stmt::If { .. }));
    assert!(matches!(stmts[1], Stmt::If { .. }));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn xi_preserves_delimiters_weights_and_quoted_spaces() {
    let target = temp_dir("xi-delims");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 40",
        "gen g = mod(_n, 2)",
        "gen x = _n / 10",
        "gen z = sin(_n) + g",
        "gen wt = 1 + mod(_n, 3)",
        "gen str8 lbl = cond(mod(_n, 4) == 0, \"A  B\", \"C\")",
        "gen y = 2 * z + x + cos(_n)",
        "xi: reg y i.g*x[aw=wt], robust",
        "xi: reg y i.g if lbl != \"A  B\", robust",
        "global n_kept = e(N)",
        "xi: ivregress 2sls y (z = i.g*x) x, robust",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    assert_eq!(it.globals.get("n_kept").map(String::as_str), Some("30"));
    fs::remove_dir_all(&target).ok();
}

#[test]
fn ivregress_drops_collinear_endogenous_and_rejects_all_collinear() {
    let target = temp_dir("iv-endog-collinear");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 60",
        "gen z1 = sin(_n)",
        "gen z2 = cos(_n * 1.3)",
        "gen w = cos(_n * 1.7)",
        "gen e = z1 + w + sin(_n * 2.3)",
        "gen e_dup = w",
        "gen y = 2 * e + w + cos(_n * 3.1)",
        "ivregress 2sls y (e = z1 z2) w, robust",
        "global b1 = _b[e]",
        "ivregress 2sls y (e e_dup = z1 z2) w, robust",
        "global b2 = _b[e]",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    let g = |k: &str| it.globals.get(k).and_then(|v| v.parse::<f64>().ok()).unwrap();
    assert!((g("b1") - g("b2")).abs() < 1e-9, "b: {} vs {}", g("b1"), g("b2"));
    let err = it
        .exec_command("ivregress 2sls y (e_dup = z1) w, robust", true)
        .unwrap_err();
    assert!(err.contains("collinear"), "unexpected error: {err}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn ivregress_preserves_shifted_variables_and_quadratic_year_trends() {
    let target = temp_dir("iv-shifted");
    let mut it = classroom_interpreter(target.clone());
    // 1. Shifted variable (1e6 + i) has small spread/mean (~5.8e-6) and must not be dropped.
    for cmd in [
        "clear",
        "set obs 20",
        "gen double shifted = 1000000 + _n",
        "gen z = sin(_n)",
        "gen e = z + 0.01 * shifted + cos(_n * 1.3)",
        "gen y = 2 * e + 0.5 * (shifted - 1000000) + sin(_n * 2.1)",
        "gen c = 5",
        "ivregress 2sls y (e = z) shifted c, robust",
        "global b_shifted = _b[shifted]",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    let b_shifted: f64 = it.globals.get("b_shifted").unwrap().parse().unwrap();
    assert!((b_shifted - 0.5).abs() < 0.25, "shifted dropped or wrong: {b_shifted}");
    // Constant `c` must have been omitted from e(exogr) while `shifted` was kept.
    assert_eq!(it.e_results.get("exogr"), Some(&Cell::String("shifted".to_string())));

    // 2. Quadratic calendar-year trend: year in 1985..2000 and year2 = year^2 must both survive.
    for cmd in [
        "clear",
        "set obs 16",
        "gen double yr = 1984 + _n",
        "gen double yr2 = yr^2",
        "gen z = sin(_n)",
        "gen e = z + cos(_n * 1.7)",
        "gen y = 1.5 * e + 0.2 * (yr - 1992)^2 + sin(_n * 2.3)",
        "ivregress 2sls y (e = z) yr yr2, robust",
        "global b_yr2 = _b[yr2]",
    ] {
        it.exec_command(cmd, true).unwrap_or_else(|e| panic!("{cmd}: {e}"));
    }
    let b_yr2: f64 = it.globals.get("b_yr2").unwrap().parse().unwrap();
    assert!(b_yr2.is_finite() && b_yr2.abs() > 0.05, "yr2 falsely dropped: {b_yr2}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn url_import_abbreviations_unquoted_and_copy_safety() {
    let target = temp_dir("url-copy-safe");
    let mut it = classroom_interpreter(target.clone());
    it.options.sandbox = true;
    // Unquoted URL + `, clear` / `,clear` and `delim`/`exce` abbreviations must hit URL staging.
    for cmd in [
        "import delim https://example.org/a.csv, clear",
        "import delim https://example.org/a.csv,clear",
        "import exce https://example.org/a.xlsx, clear",
    ] {
        let err = it.exec_command(cmd, true).unwrap_err();
        assert!(err.contains("sandbox"), "{cmd}: {err}");
    }
    // Dangling symlink must trigger r(602) on copy without `replace`.
    #[cfg(unix)]
    {
        let link = target.join("dangling.csv");
        std::os::unix::fs::symlink(target.join("nonexistent.csv"), &link).unwrap();
        let err = it
            .exec_command("copy \"https://example.org/a.csv\" \"dangling.csv\"", true)
            .unwrap_err();
        assert!(err.contains("already exists"), "dangling symlink check failed: {err}");
    }
    // Failed download must not clobber an existing file even with `, replace`.
    it.options.sandbox = false;
    let existing = target.join("keep.csv");
    fs::write(&existing, "keep-me\n").unwrap();
    let _ = it.exec_command("copy \"http://127.0.0.1:1/missing.csv\" \"keep.csv\", replace", true);
    assert_eq!(fs::read_to_string(&existing).unwrap(), "keep-me\n");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn matrix_accum_string_zero_fweight_and_empty_subset_checks() {
    let target = temp_dir("accum-edge2");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 4",
        "gen x = _n",
        "gen str4 sw = \"a\"",
        "gen w0 = cond(_n == 1, 0, 1)",
        "gen wf = 1.5",
    ] {
        it.exec_command(cmd, true).unwrap();
    }
    // String weight variable must error with r(109), not silently return empty matrix.
    let err = it.exec_command("matrix accum A = x [aw = sw], nocons", true).unwrap_err();
    assert!(err.contains("type mismatch"), "{err}");
    // Invalid weight expression must error even when 0 rows match `if 0`.
    assert!(it.exec_command("matrix accum A = x [aw = no_such_var] if 0, nocons", true).is_err());
    assert!(it.exec_command("matrix accum A = x [iw = 1 +] if 0, nocons", true).is_err());
    // Zero aweight drops the row from r(N); fweight and iweight report sum of weights in r(N).
    it.exec_command("matrix accum A0 = x [aw = w0], nocons", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(3.0)));
    it.exec_command("matrix accum I0 = x [iw = w0], nocons", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(3.0)));
    it.exec_command("gen fw_int = _n", true).unwrap();
    it.exec_command("matrix accum F_ok = x [fw = fw_int], nocons", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(10.0)));
    it.exec_command("gen iw_neg = cond(_n == 4, -1, w0)", true).unwrap();
    it.exec_command("matrix accum I_neg = x [iw = iw_neg], nocons", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(1.0)));
    // Non-integer fweight raises r(401).
    let err = it.exec_command("matrix accum F0 = x [fw = wf], nocons", true).unwrap_err();
    assert!(err.contains("noninteger"), "{err}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn xi_prefixes_factor_terms_egen_rowpctile_stset_and_case_if() {
    let target = temp_dir("xi-rowpctile-if");
    let mut it = classroom_interpreter(target.clone());
    for cmd in [
        "clear",
        "set obs 10",
        "gen g = mod(_n, 2)",
        "gen x = _n",
        "gen x2 = _n * 2",
        "gen x3 = _n * 3",
        "gen d = mod(_n, 3)",
        "gen t = _n",
        "gen y = g + x + sin(_n)",
        "gen IF = _n",
    ] {
        it.exec_command(cmd, true).unwrap();
    }
    // xi: with outer prefix having comma + mixed Stata 11+ ## and i.(varlist) factor notation.
    it.exec_command("xi: by g, sort: reg y i.x", true).unwrap();
    it.exec_command("xi: reg y i.g##c.x", true).unwrap();
    it.exec_command("xi: reg y i.(g)", true).unwrap();
    // egen rowpctile() and rowmedian() (`by g, sort:` above sorted row 1 to g==0, x=2)
    it.exec_command("egen rm = rowmedian(x x2 x3)", true).unwrap();
    it.exec_command("egen rp = rowpctile(x x2 x3), p(50)", true).unwrap();
    it.exec_command("global rm1 = rm[1]", true).unwrap();
    it.exec_command("global rp1 = rp[1]", true).unwrap();
    assert_eq!(it.globals.get("rm1").map(String::as_str), Some("4"));
    assert_eq!(it.globals.get("rp1").map(String::as_str), Some("4"));
    assert!(it.exec_command("by g: egen bad_by_rp = rowpctile(x x2), p(50)", true).is_err());
    assert!(it.exec_command("egen bad_by_rm = rowmedian(x x2), by(g)", true).is_err());
    // stset failure() empty varname errors, fa() abbreviation and comma numlist work.
    assert!(it.exec_command("stset t, failure(=1)", true).is_err());
    assert!(it.exec_command("stset t, failure()", true).is_err());
    it.exec_command("stset t, fa(d==1,2)", true).unwrap();
    // Repeated failure(d2) clears earlier failure(d==1) numlist.
    it.exec_command("gen d2 = 2", true).unwrap();
    it.exec_command("stset t, failure(d==1) failure(d2)", true).unwrap();
    it.exec_command("count if _d == 1", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(10.0)));
    // Uppercase IF must resolve as a variable name, not an `if` qualifier.
    it.exec_command("summarize IF", true).unwrap();
    assert_eq!(it.r_results.get("N"), Some(&Cell::Number(10.0)));
    // Unmatched `]` in xi: must error cleanly instead of looping infinitely.
    assert!(it.exec_command("xi: reg y ]", true).is_err());
    // egen concat(), p(_) still parses as punct(_), while rowmedian/rowpctile reject strings & empty varlists.
    it.exec_command("gen str2 sa = \"a\"", true).unwrap();
    it.exec_command("gen str2 sb = \"b\"", true).unwrap();
    it.exec_command("egen sc = concat(sa sb), p(_)", true).unwrap();
    it.exec_command("global sc1 = sc[1]", true).unwrap();
    assert_eq!(it.globals.get("sc1").map(String::as_str), Some("a_b"));
    assert!(it.exec_command("egen bad_rm = rowmedian(x sa)", true).is_err());
    assert!(it.exec_command("egen bad_rp = rowpctile(x sa), p(50)", true).is_err());
    assert!(it.exec_command("egen bad_empty = rowpctile()", true).is_err());
    // matrix accum on a 0-observation dataset must validate weight expressions without panicking.
    it.exec_command("drop if 1", true).unwrap();
    assert!(it.exec_command("matrix accum A0 = x [aw = no_such_var], nocons", true).is_err());
    assert!(it.exec_command("matrix accum A0 = x [iw = 1 +], nocons", true).is_err());
    it.exec_command("matrix accum A0 = x [aw = x], nocons", true).unwrap();
    // ivtobit must reject all-collinear endogenous regressors with r(498) via prune_and_validate.
    it.exec_command("clear", true).unwrap();
    it.exec_command("set obs 40", true).unwrap();
    it.exec_command("gen w = sin(_n)", true).unwrap();
    it.exec_command("gen z = cos(_n * 1.3)", true).unwrap();
    it.exec_command("gen e = w", true).unwrap();
    it.exec_command("gen y = max(0, w + cos(_n * 2.1))", true).unwrap();
    let err = it
        .exec_command("ivtobit y (e = z) w, ll(0)", true)
        .unwrap_err();
    assert!(err.contains("collinear"), "unexpected error: {err}");
    fs::remove_dir_all(&target).ok();
}

#[test]
fn svy_mean_over_estimates_each_group() {
    let dir = std::env::temp_dir().join(format!("dodo_svy_mean_over_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 40
generate psu = ceil(_n/4)
generate w = 1 + mod(_n, 5)
generate y = _n
generate g = 1 + (_n > 20)
svyset psu [pweight = w]
svy: mean y, over(g)
assert colsof(e(b)) == 2
assert abs(e(b)[1,1] - 10.5) < 1e-10
assert abs(e(b)[1,2] - 30.5) < 1e-10
assert abs(sqrt(e(V)[1,1]) - 2.768400839812859) < 1e-9
assert abs(sqrt(e(V)[2,2]) - 2.768400839812859) < 1e-9
assert "`e(over)'" == "g"
assert e(N_over) == 2
assert e(N) == 40
assert e(df_r) == 9
assert abs(_b[c.y@1.g] - 10.5) < 1e-10
assert abs(_b[c.y@2.g] - 30.5) < 1e-10

svy: mean y
assert colsof(e(b)) == 1
assert abs(e(b)[1,1] - 20.5) < 1e-10
assert abs(sqrt(e(V)[1,1]) - 3.885544) < 1e-6
assert "`e(over)'" == ""

capture noisily svy: mean y, over()
assert _rc != 0
capture noisily svy: mean y, over(unknown_group)
assert _rc == 111
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn svy_mean_over_stratified_missing_and_multiple_variables() {
    let dir = std::env::temp_dir().join(format!("dodo_svy_mean_over_strata_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 40
generate psu = ceil(_n/4)
generate s = 1 + (psu > 6)
generate w = 1 + mod(_n*3, 5)
generate double y = mod(_n*7, 13) + _n/10
generate g = mod(_n, 3)
replace g = . in 4
replace y = . in 9
svyset psu [pweight=w], strata(s)

// Independent Python calculation of the stratified Taylor-linearized variance.
svy: mean y, over(g)
assert e(N) == 38
assert e(N_strata) == 2
assert e(N_psu) == 10
assert colsof(e(b)) == 3
assert abs(e(b)[1,1] - 8.497435897435897) < 1e-9
assert abs(e(b)[1,2] - 7.62972972972973) < 1e-9
assert abs(e(b)[1,3] - 7.5894736842105255) < 1e-9
assert abs(sqrt(e(V)[1,1]) - 1.0804303529711003) < 1e-9
assert abs(sqrt(e(V)[2,2]) - 1.2561135742167848) < 1e-9
assert abs(sqrt(e(V)[3,3]) - 1.1126768279133694) < 1e-9
assert abs(e(V)[1,2] - e(V)[2,1]) < 1e-12
assert abs(e(V)[1,2]) > 1e-8
matrix joint = e(b)
matrix jointV = e(V)

generate double y2 = 2*y
svy: mean y y2, over(g)
assert colsof(e(b)) == 6
assert abs(e(b)[1,4] - 2*joint[1,1]) < 1e-9
assert abs(e(V)[1,4] - 2*jointV[1,1]) < 1e-9

// Groups absent from a prefix subpopulation are left out.
svy, subpop(if g == 1): mean y, over(g)
assert colsof(e(b)) == 1
assert abs(e(b)[1,1] - joint[1,2]) < 1e-9

generate h = _n > 20
svy: mean y, over(h g)
assert colsof(e(b)) == 6
assert "`e(over)'" == "h g"
assert e(N_over) == 6
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn matrix_all_dots_slice_and_diag_empty_guard() {
    assert!(StataMatrix::new(1, 0, vec![]).diag().is_err());
    assert!(StataMatrix::new(0, 1, vec![]).diag().is_err());
    assert!(StataMatrix::new(0, 0, vec![]).diag().is_err());

    let dir = std::env::temp_dir().join(format!("dodo_mat_dots_diag_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
matrix M = (1, 2, 3 \ 4, 5, 6)
matrix a = M[2,....]
assert rowsof(a) == 1
assert colsof(a) == 3
assert a[1,1] == 4
assert a[1,2] == 5
assert a[1,3] == 6
matrix d = diag(M[2,....])
assert rowsof(d) == 3
assert colsof(d) == 3
assert d[1,1] == 4
assert d[2,2] == 5
assert d[3,3] == 6
assert d[1,2] == 0
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn parser_allows_comment_lines_before_else() {
    let dir = std::env::temp_dir().join(format!("dodo_comment_else_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
local out = 0
if 0 == 1 {
    local out = 1
}
* comment between closing brace and else
// another comment line
else {
    local out = 2
}
assert `out' == 2

local out2 = 0
if 1 == 1 {
    local out2 = 10
}
* comment after if block with no else
local out2 = `out2' + 5
assert `out2' == 15
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn regress_ts_depvar_beta_and_replay() {
    let dir = std::env::temp_dir().join(format!("dodo_reg_ts_beta_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 12
generate t = _n
generate double x = _n + mod(_n, 3)
generate double y = 2 * x + mod(_n, 5)
tsset t
regress F1.y L1.x
assert e(N) == 10
matrix B = e(beta)
assert rowsof(B) == 1
assert colsof(B) == 1
assert abs(B[1,1]) > 0
regress, beta
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn xtreg_fe_stores_adjusted_r2() {
    let dir = std::env::temp_dir().join(format!("dodo_xtreg_r2a_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 20
generate id = ceil(_n / 5)
generate t = mod(_n - 1, 5) + 1
generate double x = _n + mod(_n * 3, 7)
generate double y = 2 * x + id * 3 + mod(_n, 4)
xtset id t
xtreg y x, fe
assert e(r2_a) < e(r2)
scalar expected = 1 - (1 - e(r2)) * (e(N) - 1) / (e(N) - e(N_g) - e(df_m))
assert abs(e(r2_a) - expected) < 1e-12

xtreg y x, fe robust
scalar expected_rob = 1 - (1 - e(r2)) * (e(N) - 1) / (e(N) - e(df_m) - 1)
assert abs(e(r2_a) - expected_rob) < 1e-12
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn estcoef_single_letter_factor_and_ts_terms() {
    let dir = std::env::temp_dir().join(format!("dodo_estcoef_single_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 20
generate t = _n
generate g = mod(_n, 2)
generate double x = _n + mod(_n, 3)
generate double z = _n * 0.5 + mod(_n, 4)
generate double y = 2 * x + 3 * z + g + mod(_n, 5)
tsset t
regress y c.x c.z i.g L.x D.z
assert abs(_b[c.x] - _b[x]) < 1e-12
assert !missing(_b[c.x])
assert !missing(_b[1.g])
assert !missing(_b[L.x])
assert !missing(_b[D.z])
assert _se[c.x] > 0
regress y c.x#c.z
assert !missing(_b[c.x#c.z])
capture scalar bad = _b[.a]
assert _rc != 0
capture scalar bad = _b[.a@1.g]
assert _rc != 0
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn strip_windows_verbatim_utf8_no_panic() {
    let p = r"\\?\日本語\file.do";
    assert_eq!(strip_windows_verbatim_str(p), p);
    assert_eq!(strip_windows_verbatim_str(r"\\?\UNC\server\share\x.do"), r"\\server\share\x.do");
    assert_eq!(strip_windows_verbatim_str(r"\\?\C:\foo\bar.do"), r"C:\foo\bar.do");
}

#[test]
fn regress_error_after_fit_drops_temp_columns() {
    let dir = std::env::temp_dir().join(format!("dodo_reg_leak_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 10
generate t = _n
generate double x = _n
generate double y = 2 * x
tsset t
capture regress F1.y L1.x [aw=x], vce(cluster nonexistent)
assert _rc != 0
assert c(k) == 3
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn stata5_parse_after_syntax_and_modifiers() {
    let dir = std::env::temp_dir().join(format!("dodo_stata5_parse_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 5
generate x = _n
generate y = _n * 2

program define modern_uses_parse
    syntax varlist [aw] [, *]
    local s "alpha beta gamma"
    parse "`s'"
    assert "`1'" == "alpha"
    assert "`2'" == "beta"
    assert "`3'" == "gamma"
end
modern_uses_parse x [aw=y], foo bar

program define legacy_none_num
    local varlist "opt ex none num max(1)"
    parse "`*'"
    assert "`varlist'" == ""
end
legacy_none_num

program define legacy_num_ok
    local varlist "req ex num max(1)"
    parse "`*'"
    assert "`varlist'" == "x"
end
legacy_num_ok x
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn svy_over_total_prop_ratio_multi_zero_denom_and_singleunit() {
    let dir = std::env::temp_dir().join(format!("dodo_svy_review_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
set obs 20
generate psu = ceil(_n / 2)
generate s = 1 + (psu > 5)
generate w = 1 + mod(_n, 3)
generate g = mod(_n, 2)
generate cat = mod(_n, 3)
generate double y1 = _n * 1.5
generate double x1 = 1 + mod(_n, 4)
generate double y2 = _n * 0.5
generate double x2 = 2
generate double z0 = 0
generate double fpc_v = 100

svyset psu [pweight=w], strata(s) fpc(fpc_v)

svy: mean y1, over(g)
matrix rt = r(table)
assert rowsof(rt) == 9
assert colsof(rt) == 2

svy: total y1, over(g)
assert e(N_over) == 2
assert colsof(e(b)) == 2
assert abs(e(b)[1,1] + e(b)[1,2] - 0) > 10

svy: proportion cat, over(g)
assert e(N_over) == 2
assert colsof(e(b)) == 6

svy: ratio y1/x1 y2/x2
assert colsof(e(b)) == 2
assert e(b)[1,1] > 0
assert e(b)[1,2] > 0

svy: ratio y1/x1 (r2: y2/x2)
assert colsof(e(b)) == 2

svy: ratio y1/z0
assert missing(e(b)[1,1])
assert missing(sqrt(e(V)[1,1]))

// Unweighted svy clears e(wtype) and e(wexp)
svyset psu, strata(s)
svy: mean y1
assert "`e(wvar)'" == ""
assert "`e(wtype)'" == ""
assert "`e(wexp)'" == ""

// Singleton stratum under default singleunit(missing) produces missing SE;
// singleunit(certainty) produces 0 contribution; singleunit(centered/scaled) produce finite SE.
clear
set obs 6
generate psu = _n
generate s = cond(_n <= 4, 1, 2)
replace psu = 1 in 1/2
replace psu = 2 in 3/4
replace psu = 3 in 5/6
generate double y = _n * 2.0

svyset psu, strata(s)
svy: mean y
assert missing(sqrt(e(V)[1,1]))

svyset psu, strata(s) singleunit(certainty)
svy: mean y
assert !missing(sqrt(e(V)[1,1]))

svyset psu, strata(s) singleunit(centered)
svy: mean y
assert !missing(sqrt(e(V)[1,1]))

svyset psu, strata(s) singleunit(scaled)
svy: mean y
assert !missing(sqrt(e(V)[1,1]))

svyset psu, strata(s) singleunit(certainty) dof(42)
svy: mean y
assert e(df_r) == 42
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn low_severity_review_fixes() {
    let dir = std::env::temp_dir().join(format!("dodo_low_rev_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.options.allow_gui_noop = true;
    interp.exec_snippet(r#"
set tracedepth 5
assert c(tracedepth) == 5
quietly set_defaults trace
assert c(tracedepth) == 32000
capture set tracedepth 0
assert _rc == 198

local t1 : tsnorm s1.y, varname
assert "`t1'" == "D.y"
local t2 : tsnorm s.s.y, varname
assert "`t2'" == "D2.y"
local t3 : tsnorm s4.y, varname
assert "`t3'" == "S4.y"

local s = "é"
local bl : strlen local s
local ul : ustrlen local s
assert `bl' == 2
assert `ul' == 1
local w = "日本"
local dw : udstrlen local w
assert `dw' == 4

scalar myperm = 1
local p : permname myperm
assert "`p'" != "myperm"

mata:
class Foo {
    matrix bar()
}
matrix Foo::bar() {
    return((1, 2 \ 3, 4))
}
end
mata: f = Foo(); st_matrix("MBAR", f.bar())
assert MBAR[2,2] == 4
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn second_pass_review_fixes() {
    let dir = std::env::temp_dir().join(format!("dodo_second_pass_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.options.allow_gui_noop = true;
    interp.exec_snippet(r#"
// 1. svy, subpop(): mean/ratio, over() retains out-of-subpop rows with missing over()
clear
set obs 12
generate psu = ceil(_n / 2)
generate s = 1 + (psu > 3)
generate emp = _n <= 8
generate sector = cond(emp, mod(_n, 2), .)
generate double y = _n * 2.0
generate double x = 1 + mod(_n, 3)

svyset psu, strata(s)
svy, subpop(emp): mean y, over(sector)
assert e(N) == 12
assert e(N_psu) == 6
assert e(N_strata) == 2
assert e(df_r) == 4

svy, subpop(emp): ratio y/x, over(sector)
assert e(N) == 12
assert e(N_psu) == 6
assert e(df_r) == 4

// 2. svy: ratio slashless pair, 9-row r(table), option validation, level precedence, nohead
svy: ratio y x
assert colsof(e(b)) == 1
matrix rt = r(table)
assert rowsof(rt) == 9
assert colsof(rt) == 1
capture svy: ratio y/x, bogusopt
assert _rc == 198

svy, level(90): mean y, level(99) nohead
matrix rt2 = r(table)
assert abs(rt2[8,1] - invttail(4, 0.005)) < 1e-9

// 3. Stata 5 parse preserves non-grammar locals and handles compound quotes + literal "parse ("
program define s5_keep_using
    local using "input.dta"
    local varlist "opt ex"
    local options "NOTE(string)"
    parse `"`*'"'
    assert "`using'" == "input.dta"
    assert "`note'" == "parse (literal)"
end
s5_keep_using y, note(parse (literal))

// 4. singleunit(centered) excludes certainty FPC strata from grand mean
clear
set obs 6
generate psu = _n
generate s = cond(_n <= 4, 1, 2)
replace psu = 1 in 1/2
replace psu = 2 in 3/4
replace psu = 3 in 5/6
generate double fpc_v = cond(s == 1, 1.0, 0.0)
generate double y = cond(s == 1, 100.0, 10.0)
svyset psu, strata(s) fpc(fpc_v) singleunit(centered)
svy: mean y
assert !missing(sqrt(e(V)[1,1]))
assert sqrt(e(V)[1,1]) < 1e-12
"#).unwrap();

    // 5. browse under --allow-gui-noop must not clobber last_graph_svg
    interp.exec_snippet("clear\nset obs 5\ngenerate x = _n\ngenerate y = x^2\ntwoway scatter y x\n").unwrap();
    let before = interp.last_graph_svg.clone().unwrap();
    assert!(!before.is_empty());
    interp.exec_snippet("browse\n").unwrap();
    let after = interp.last_graph_svg.clone().unwrap();
    assert_eq!(before, after);

    // 6. noisily if inside quietly block restores quiet = false while running body
    interp.options.quiet = true;
    interp.exec_command("noisily if 1 == 1 display \"visible\"", false).unwrap();
    assert!(interp.options.quiet);

    fs::remove_dir_all(&dir).ok();
}

#[test]
fn export_delimited_accepts_filters_after_output_filename() {
    let dir = std::env::temp_dir().join(format!("dodo_export_post_filters_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet(r#"
clear
input id
1
2
3
end
export delimited id using "after if.txt" if id >= 2, replace
export delimited using "range.csv" in 2/3, replace
export delimited id if id == 1 using "before.csv", replace
"#).unwrap();
    assert_eq!(fs::read_to_string(dir.join("after if.txt")).unwrap(), "id\n2\n3\n");
    assert_eq!(fs::read_to_string(dir.join("range.csv")).unwrap(), "id\n2\n3\n");
    assert_eq!(fs::read_to_string(dir.join("before.csv")).unwrap(), "id\n1\n");
    assert!(interp.exec_snippet(r#"export delimited id if id == 1 using "dup.csv" if id == 2, replace"#).is_err());
    assert!(!dir.join("dup.csv").exists());
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn gui_noop_graph_combine_rejects_cleared_graphs() {
    let dir = std::env::temp_dir().join(format!("dodo_gui_noop_cleared_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.options.allow_gui_noop = true;
    interp.exec_snippet(r#"
clear
set obs 5
generate x = _n
scatter x x, name(g1, replace)
clear all
capture graph combine g1
assert _rc == 111
graph combine never_created
"#).unwrap();
    interp.exec_snippet(r#"
set obs 5
generate x = _n
scatter x x, name(g1, replace)
graph combine g1
"#).unwrap();
    fs::remove_dir_all(&dir).ok();
}

#[test]
fn xtset_reports_short_delta_after_nonmultiple_interval() {
    let dir = std::env::temp_dir().join(format!("dodo_xtset_delta_{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut interp = classroom_interpreter(dir.clone());
    interp.exec_snippet("clear\ninput id t\n1 0\n1 3\n1 4\nend").unwrap();
    let short = interp.exec_snippet("xtset id t, delta(2)").unwrap_err();
    assert!(short.contains("time values with period less than delta() found"), "{short}");
    interp.exec_snippet("drop in 3").unwrap();
    let other = interp.exec_snippet("xtset id t, delta(2)").unwrap_err();
    assert!(other.contains("or not multiples of delta()"), "{other}");
    fs::remove_dir_all(&dir).ok();
}
