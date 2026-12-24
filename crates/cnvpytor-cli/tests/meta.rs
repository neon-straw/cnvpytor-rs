use std::process::Command;

#[test]
fn offline_metadata_stdout_matches_contract() {
    for (arg, expected) in [
        ("-version", "CNVpytor 1.3.2\n"),
        ("--version", "CNVpytor 1.3.2\n"),
        ("-h", include_str!("../src/supported-usage.txt")),
        ("--help", include_str!("../src/supported-usage.txt")),
    ] {
        let result = Command::new(env!("CARGO_BIN_EXE_cnvpytor"))
            .arg(arg)
            .env_clear()
            .output()
            .expect("run CLI");
        assert!(result.status.success(), "{arg}: {result:?}");
        assert!(result.stderr.is_empty(), "{arg}: {result:?}");
        assert_eq!(result.stdout, expected.as_bytes(), "{arg}");
    }
}
