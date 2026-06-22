use std::collections::HashMap;
use std::fs;
use std::path::Path;
use std::time::{Duration, SystemTime};

const VERSION_FILE: &str = ".varnova_db_versions.tsv";
const CHECK_INTERVAL_DAYS: u64 = 7; // check at most once per week

/// Known database release schedules and latest known versions.
/// Updated with each VarNova release.
static KNOWN_LATEST: &[(&str, &str, &str)] = &[
    // (pattern_in_filename,  latest_version,  update_url)
    // ── Germline ─────────────────────────────────────────────────────────────
    ("clinvar",    "20260606", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/"),
    ("gnomad41",   "4.1.1",    "https://gnomad.broadinstitute.org/downloads"),
    ("dbnsfp47",   "4.7a",     "https://sites.google.com/site/jpopgen/dbNSFP"),
    ("avsnp151",   "151",      "https://ftp.ncbi.nlm.nih.gov/snp/latest_release/"),
    ("refGene",    "2026",     "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/"),
    // ── Somatic ──────────────────────────────────────────────────────────────
    ("cosmic",     "v100",     "https://cancer.sanger.ac.uk/cosmic/download"),
    ("clinvar_somatic", "20260606", "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/"),
    ("civic",      "nightly",  "https://civicdb.org/releases"),
];

/// Check if DB files in `db_dir` are outdated and print warnings.
/// Silently skips if the check was done within CHECK_INTERVAL_DAYS.
pub fn check_db_versions(db_dir: &Path) {
    let version_file = db_dir.join(VERSION_FILE);
    let last_check_file = db_dir.join(".varnova_last_check");

    // throttle: skip if checked recently
    if let Ok(meta) = fs::metadata(&last_check_file) {
        if let Ok(modified) = meta.modified() {
            let age = SystemTime::now()
                .duration_since(modified)
                .unwrap_or(Duration::from_secs(0));
            if age < Duration::from_secs(CHECK_INTERVAL_DAYS * 86400) {
                return;
            }
        }
    }

    // scan DB directory for known database files
    let entries = match fs::read_dir(db_dir) {
        Ok(e) => e,
        Err(_) => return,
    };

    let mut installed: HashMap<String, String> = HashMap::new();
    for entry in entries.flatten() {
        let name = entry.file_name().to_string_lossy().to_string();
        if name.ends_with(".txt") && !name.ends_with(".idx") {
            installed.insert(name.to_lowercase(), name.clone());
        }
    }

    let mut warnings: Vec<String> = Vec::new();

    for (pattern, latest, update_url) in KNOWN_LATEST {
        // check if any installed file matches this DB
        let found = installed.keys().any(|k| k.contains(pattern));
        if !found {
            continue;
        }

        // check if installed version is older than latest
        let outdated = installed.keys()
            .filter(|k| k.contains(pattern))
            .any(|k| !k.contains(latest));

        if outdated {
            warnings.push(format!(
                "  {} → newer version {} available: {}",
                pattern, latest, update_url
            ));
        }
    }

    if !warnings.is_empty() {
        eprintln!("\n\x1b[33m[VarNova] Database update available:\x1b[0m");
        for w in &warnings {
            eprintln!("{}", w);
        }
        eprintln!("  Run: varnova-update --db-dir {}\n", db_dir.display());
    }

    // touch the last-check file
    let _ = fs::write(&last_check_file, "");
    let _ = fs::write(&version_file, format!("last_check\t{}\n",
        chrono_or_date()));
}

fn chrono_or_date() -> String {
    // simple date without chrono dependency
    use std::time::SystemTime;
    let secs = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    // rough YYYY-MM-DD from unix timestamp
    let days = secs / 86400;
    let y = 1970 + days / 365;
    format!("{y}-??-??")
}
