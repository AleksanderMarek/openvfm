//! Datasets in `data/`, which are not in git. A check which needs one is skipped without
//! it, unless [`REQUIRE`] is set.

use std::io::Write;
use std::path::Path;

/// Set this environment variable to 1 to make missing data an error.
pub const REQUIRE: &str = "VFM_REQUIRE_DATA";

fn required() -> bool {
    std::env::var(REQUIRE).is_ok_and(|v| !v.is_empty() && v != "0")
}

fn missing(names: &[&'static str]) -> Vec<&'static str> {
    let data = Path::new(env!("CARGO_MANIFEST_DIR")).join("data");
    let missing = names.iter().filter(|name| !data.join(name).is_dir());
    missing.copied().collect()
}

/// Past the capture of the test harness, which hides what a passing test prints.
fn say(text: &str) {
    // In one piece, since other tests print at the same time.
    let _ = std::io::stderr().write_all(format!("{text}\n").as_bytes());
}

/// Whether `check` can run. Panics without the data if they are required.
pub fn available(check: &str, names: &[&'static str]) -> bool {
    let missing = missing(names);
    if missing.is_empty() {
        return true;
    }
    let what = format!("{check}: no data/{}", missing.join(", no data/"));
    assert!(!required(), "{what}, and {REQUIRE} is set");
    say(&format!("SKIPPED {what}"));
    false
}

/// Print how many of `checks`, each with the datasets it needs, are skipped, and why.
pub fn report_skipped(checks: &[(&str, &[&'static str])]) {
    let mut names: Vec<&str> = Vec::new();
    let mut skipped = 0;
    for (_, needed) in checks {
        let missing = missing(needed);
        skipped += usize::from(!missing.is_empty());
        names.extend(missing);
    }
    names.sort_unstable();
    names.dedup();
    if skipped == 0 {
        say(&format!(
            "All {} checks of published numbers run.",
            checks.len()
        ));
    } else {
        say(&format!(
            "SKIPPED {skipped} of {} checks of published numbers. Not in data/: {}. \
             {REQUIRE}=1 makes this an error.",
            checks.len(),
            names.join(", ")
        ));
    }
}
