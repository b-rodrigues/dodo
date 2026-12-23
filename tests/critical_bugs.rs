use std::fs;
use std::path::PathBuf;
use std::process::Command;

#[test]
fn summarize_respects_if_and_in_qualifiers() {
    let manifest = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    let data = manifest.join("corpus/projects/intro-to-stata/files/classroom/wage_survey.dta");
    let workdir = std::env::temp_dir().join(format!(
        "dodo-cli-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    fs::create_dir_all(&workdir).unwrap();
    let script = workdir.join("probe.do");
    fs::write(
        &script,
        format!(
            "use \"{}\", clear\ngen z = 0\nreplace z = 1 in 1/3\nsummarize hwage if z == 1\n",
            data.display()
        ),
    )
    .unwrap();

    let output = Command::new(env!("CARGO_BIN_EXE_dodo"))
        .args(["run", script.to_str().unwrap(), "--workdir", workdir.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(output.status.success(), "stderr: {}", String::from_utf8_lossy(&output.stderr));
    let stdout = String::from_utf8_lossy(&output.stdout);
    let row = stdout
        .lines()
        .find(|line| line.trim_start().starts_with("hwage |"))
        .expect("summarize did not print hwage");
    assert!(
        row.contains("hwage |          3"),
        "conditional summarize did not restrict observations:\n{stdout}"
    );
    fs::remove_dir_all(&workdir).ok();
}
