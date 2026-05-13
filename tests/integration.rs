/// Integration tests ported from tests/test_1.py and tests/test_3.py.
///
/// Requires a pre-built CARD database. Set RRGI_DB_DIR to its path, or place
/// it at card-db/ in the project root. Tests are silently skipped when no DB
/// is found so that `cargo test` passes in environments without the database.
use std::path::{Path, PathBuf};
use std::process::Command;

// ── helpers ──────────────────────────────────────────────────────────────────

fn db_dir() -> Option<PathBuf> {
    // 1. explicit env override
    if let Ok(d) = std::env::var("RRGI_DB_DIR") {
        let p = PathBuf::from(d);
        if p.join("card.db").exists() {
            return Some(p);
        }
    }
    // 2. project-local card-db/
    let local = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("card-db");
    if local.join("card.db").exists() {
        return Some(local);
    }
    // 3. /tmp fall-back used by CI / manual runs
    let tmp = PathBuf::from("/tmp/test-card-db");
    if tmp.join("card.db").exists() {
        return Some(tmp);
    }
    None
}

fn inputs_dir() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/inputs")
}

fn binary() -> PathBuf {
    // use the debug binary built by cargo
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("target/debug/rrgi")
}

/// Run rrgi and return parsed TSV rows (skipping header). Returns None if the
/// database is not available so the caller can bail out of the test.
fn run_rrgi(
    input_type: &str,
    input: &Path,
    db: &Path,
    loose: bool,
) -> Vec<Vec<String>> {
    let outdir = tempfile::tempdir().expect("tempdir");
    let prefix = outdir.path().join("out");

    let mut cmd = Command::new(binary());
    cmd.args([
        "run",
        "--db-dir",
        db.to_str().unwrap(),
        "--input-type",
        input_type,
        "--input",
        input.to_str().unwrap(),
        "--output",
        prefix.to_str().unwrap(),
        "--threads",
        "4",
    ]);
    if loose {
        cmd.arg("--loose");
    }

    let status = cmd.status().expect("failed to run rrgi");
    assert!(status.success(), "rrgi exited non-zero");

    let tsv = std::fs::read_to_string(prefix.with_extension("tsv")).unwrap_or_default();
    tsv.lines()
        .skip(1) // header
        .filter(|l| !l.trim().is_empty())
        .map(|l| l.split('\t').map(String::from).collect())
        .collect()
}

// TSV column indices
const COL_MODEL_NAME: usize = 2;
const COL_MATCH_TYPE: usize = 6;
const COL_PCT_ID: usize = 7;
const COL_SNPS: usize = 10;

/// Check that at least one row matches name + match_type + pct_identity (±0.1%).
fn has_hit(rows: &[Vec<String>], model_name: &str, match_type: &str, pct_id: f64) -> bool {
    rows.iter().any(|r| {
        r.get(COL_MODEL_NAME).map(|s| s.as_str()) == Some(model_name)
            && r.get(COL_MATCH_TYPE).map(|s| s.as_str()) == Some(match_type)
            && r.get(COL_PCT_ID)
                .and_then(|s| s.parse::<f64>().ok())
                .map(|v| (v - pct_id).abs() < 0.11)
                .unwrap_or(false)
    })
}

/// Check that no row matches name + match_type.
fn no_hit(rows: &[Vec<String>], model_name: &str, match_type: &str) -> bool {
    !rows.iter().any(|r| {
        r.get(COL_MODEL_NAME).map(|s| s.as_str()) == Some(model_name)
            && r.get(COL_MATCH_TYPE).map(|s| s.as_str()) == Some(match_type)
    })
}

/// Check that a row for model_name contains the given SNP string.
fn has_snp(rows: &[Vec<String>], model_name: &str, snp: &str) -> bool {
    rows.iter().any(|r| {
        r.get(COL_MODEL_NAME).map(|s| s.as_str()) == Some(model_name)
            && r.get(COL_SNPS).map(|s| s.contains(snp)).unwrap_or(false)
    })
}

// ── unit tests ────────────────────────────────────────────────────────────────

#[cfg(test)]
mod unit {
    use rrgi::models::{find_snps_in_alignment, parse_blast_tabular};

    #[test]
    fn parse_blast_tabular_basic() {
        // 16 tab-separated columns
        let line = "qry\tsubj\t99.5\t200\t1\t0\t1\t200\t1\t200\t1e-50\t350.0\t200\t200\tACGT\tACGT";
        let hits = parse_blast_tabular(line);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].query_id, "qry");
        assert!((hits[0].pct_identity - 99.5).abs() < 1e-9);
        assert!((hits[0].bit_score - 350.0).abs() < 1e-9);
    }

    #[test]
    fn parse_blast_tabular_skips_header_and_empty() {
        let input = "# comment\n\nqry\tsubj\t100.0\t10\t0\t0\t1\t10\t1\t10\t1e-5\t50.0\t10\t10\tAA\tAA\n";
        let hits = parse_blast_tabular(input);
        assert_eq!(hits.len(), 1);
    }

    #[test]
    fn snp_detection_exact_match() {
        // subject: ACDEFGHIK, query has T at position 3 (D→T)
        let subject = "ACDEFGHIK";
        let query   = "ACTEFGHIK";
        let snps = find_snps_in_alignment(&["D3T".to_string()], query, subject, 1);
        assert_eq!(snps, vec!["D3T"]);
    }

    #[test]
    fn snp_detection_no_match_wt() {
        // wt is at position 3, query also has D — no mutation
        let subject = "ACDEFGHIK";
        let query   = "ACDEFGHIK";
        let snps = find_snps_in_alignment(&["D3T".to_string()], query, subject, 1);
        assert!(snps.is_empty());
    }

    #[test]
    fn snp_detection_var_any_substitution() {
        let subject = "ACDEFGHIK";
        let query   = "ACXEFGHIK"; // X ≠ D
        let snps = find_snps_in_alignment(&["D3Var".to_string()], query, subject, 1);
        assert_eq!(snps.len(), 1);
        assert!(snps[0].starts_with('D'));
    }

    #[test]
    fn snp_detection_lowercase_nucleotide() {
        // rRNA-style: a1499g
        let subject = "GCAATG";
        let query   = "GCGATG";
        let snps = find_snps_in_alignment(&["a3g".to_string()], query, subject, 1);
        assert_eq!(snps, vec!["a3g"]);
    }

    #[test]
    fn snp_detection_offset_start() {
        // alignment starts at ref position 5
        let subject = "DEF";
        let query   = "DTF";
        let snps = find_snps_in_alignment(&["E6T".to_string()], query, subject, 5);
        assert_eq!(snps, vec!["E6T"]);
    }
}

// ── integration tests ─────────────────────────────────────────────────────────

/// Macro to skip a test when no CARD database is available.
macro_rules! require_db {
    ($db:ident) => {
        let Some($db) = db_dir() else {
            eprintln!("SKIP: no CARD database found; set RRGI_DB_DIR or run `rrgi update`");
            return;
        };
    };
}

/// test_rgi_protein_sequence: protein ORF input → NDM-1 Perfect
#[test]
fn test_protein_sequence() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("protein.fasta"), &db, true);
    assert!(has_hit(&rows, "NDM-1", "Perfect", 100.0), "expected NDM-1 Perfect 100%\n{rows:?}");
}

/// test_rgi_homolog_model: contig containing homolog → NDM-1 Perfect
#[test]
fn test_homolog_model() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("homolog.fasta"), &db, true);
    assert!(has_hit(&rows, "NDM-1", "Perfect", 100.0), "expected NDM-1 Perfect 100%\n{rows:?}");
}

/// test_rgi_nucleotide_sequence: larger contig → multiple hits
#[test]
fn test_nucleotide_sequence() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("NC_020818.1.fasta"), &db, true);
    assert!(has_hit(&rows, "NDM-1", "Perfect", 100.0), "expected NDM-1 Perfect\n{rows:?}");
    assert!(has_hit(&rows, "mphE", "Perfect", 100.0), "expected mphE Perfect\n{rows:?}");
    assert!(has_hit(&rows, "msrE", "Perfect", 100.0), "expected msrE Perfect\n{rows:?}");
    assert!(has_hit(&rows, "APH(3')-VIa", "Strict", 98.46), "expected APH(3')-VIa Strict ~98.46%\n{rows:?}");
}

/// test_rgi_variant_without_mutation_model: Pseudomonas1 has no T83I → no Strict hit
#[test]
fn test_variant_without_mutation() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("Pseudomonas1.fasta"), &db, true);
    assert!(
        no_hit(&rows, "Pseudomonas aeruginosa gyrA conferring resistance to fluoroquinolones", "Strict"),
        "expected no Strict gyrA hit for Pseudomonas1\n{rows:?}"
    );
}

/// test_rgi_variant_with_mutation_T83I_model: Pseudomonas2 has T83I → Strict hit with SNP
#[test]
fn test_variant_with_mutation_t83i() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("Pseudomonas2.fasta"), &db, true);
    let name = "Pseudomonas aeruginosa gyrA conferring resistance to fluoroquinolones";
    assert!(has_hit(&rows, name, "Strict", 99.89), "expected gyrA Strict ~99.89%\n{rows:?}");
    assert!(has_snp(&rows, name, "T83I"), "expected T83I SNP\n{rows:?}");
}

/// test_rgi_mtb_without_mutation_model: wild-type katG → no Strict hit
#[test]
fn test_mtb_without_mutation() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("reference_pep.txt"), &db, true);
    assert!(
        no_hit(&rows, "Mycobacterium tuberculosis katG mutations conferring resistance to isoniazid", "Strict"),
        "expected no Strict katG hit for wild-type\n{rows:?}"
    );
}

/// test_rgi_mtb_with_mutation_S17T_model
#[test]
fn test_mtb_mutation_s17t() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("reference_S17T_pep.txt"), &db, true);
    let name = "Mycobacterium tuberculosis katG mutations conferring resistance to isoniazid";
    assert!(has_hit(&rows, name, "Strict", 99.86), "expected katG Strict ~99.86%\n{rows:?}");
    assert!(has_snp(&rows, name, "S17T"), "expected S17T SNP\n{rows:?}");
}

/// test_rgi_mtb_with_mutation_W90R_model
#[test]
fn test_mtb_mutation_w90r() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("reference_W90R_pep.txt"), &db, true);
    let name = "Mycobacterium tuberculosis katG mutations conferring resistance to isoniazid";
    assert!(has_hit(&rows, name, "Strict", 99.86), "expected katG Strict ~99.86%\n{rows:?}");
    assert!(has_snp(&rows, name, "W90R"), "expected W90R SNP\n{rows:?}");
}

/// test_rgi_mtb_with_mutation_S315Var_model: S315P is one realisation of S315Var
#[test]
fn test_mtb_mutation_s315var() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("reference_S315Var_P_pep.txt"), &db, true);
    let name = "Mycobacterium tuberculosis katG mutations conferring resistance to isoniazid";
    assert!(has_hit(&rows, name, "Strict", 99.86), "expected katG Strict ~99.86%\n{rows:?}");
    assert!(has_snp(&rows, name, "S315P"), "expected S315P SNP\n{rows:?}");
}

/// test_rgi_variant_model: gyrB with R136L
#[test]
fn test_variant_model_r136l() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("variant.fasta"), &db, true);
    let name = "Escherichia coli gyrB conferring resistance to aminocoumarin";
    assert!(has_hit(&rows, name, "Strict", 99.88), "expected gyrB Strict ~99.88%\n{rows:?}");
    assert!(has_snp(&rows, name, "R136L"), "expected R136L SNP\n{rows:?}");
}

/// test_rgi_overexpression_model: nalC wild-type (Strict for overexpression)
#[test]
fn test_overexpression_model() {
    require_db!(db);
    let rows = run_rrgi("orf", &inputs_dir().join("overexpression.fasta"), &db, true);
    assert!(has_hit(&rows, "nalC", "Strict", 100.0) || has_hit(&rows, "nalC", "Perfect", 100.0),
        "expected nalC hit at 100%\n{rows:?}");
}

/// test_rgi_rrna_model: 16S rRNA a1499g SNP in E. coli (sequence derived from current CARD 4.0.1)
#[test]
fn test_rrna_model() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("rrna_ecoli.fasta"), &db, true);
    let name = "Escherichia coli 16S rRNA mutation conferring resistance to edeine";
    assert!(has_hit(&rows, name, "Strict", 99.93), "expected 16S rRNA Strict ~99.93%\n{rows:?}");
}

/// test_rgi_nudge_loose_to_strict: EF-Tu with R234F mutation
#[test]
fn test_loose_to_strict() {
    require_db!(db);
    let rows = run_rrgi("contig", &inputs_dir().join("loose_to_strict.fasta"), &db, true);
    let name = "Escherichia coli EF-Tu mutants conferring resistance to Pulvomycin";
    assert!(has_hit(&rows, name, "Strict", 98.06), "expected EF-Tu Strict ~98.06%\n{rows:?}");
    assert!(has_snp(&rows, name, "R234F"), "expected R234F SNP\n{rows:?}");
}
