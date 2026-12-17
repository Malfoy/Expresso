use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    fs,
    path::Path,
    process::{Command, Output},
};

const TOY_EAI: &[u8] = include_bytes!("../examples/viewer/toy.eai");

fn invoke(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_expresso"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn run(dir: &Path, args: &[&str]) {
    let output = invoke(dir, args);
    assert!(
        output.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&output.stderr)
    );
}

fn rejects(dir: &Path, args: &[&str], message: &str) {
    let output = invoke(dir, args);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{args:?} unexpectedly succeeded");
    assert!(stderr.contains(message), "{args:?}: {stderr}");
}

const EXPORT: &[&str] = &[
    "export",
    "--input",
    "input.eai",
    "--output",
    "exported",
    "--threads",
    "1",
    "--compression",
    "none",
];

fn toy_catalogue() -> (usize, Value) {
    let offset = u64::from_le_bytes(TOY_EAI[8..16].try_into().unwrap()) as usize;
    let catalogue = serde_json::from_slice(&TOY_EAI[offset..TOY_EAI.len() - 32]).unwrap();
    (offset, catalogue)
}

fn rewrite_catalogue(offset: usize, catalogue: &Value) -> Vec<u8> {
    let mut bytes = TOY_EAI[..offset].to_vec();
    let raw = serde_json::to_vec(catalogue).unwrap();
    bytes[16..24].copy_from_slice(&(raw.len() as u64).to_le_bytes());
    bytes.extend(&raw);
    bytes.extend(Sha256::digest(&raw));
    bytes
}

#[test]
fn eai_rejects_bad_header_lengths_and_checksum() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (offset, _) = toy_catalogue();
    let mut wrong_magic = TOY_EAI.to_vec();
    wrong_magic[0] = 0;
    let mut impossible_offset = TOY_EAI.to_vec();
    impossible_offset[8..16].copy_from_slice(&u64::MAX.to_le_bytes());
    let mut impossible_length = TOY_EAI.to_vec();
    impossible_length[16..24].copy_from_slice(&u64::MAX.to_le_bytes());
    let mut bad_digest = TOY_EAI.to_vec();
    bad_digest[offset] ^= 1;
    let mut trailing = TOY_EAI.to_vec();
    trailing.push(0);
    for (bytes, message) in [
        (TOY_EAI[..23].to_vec(), "failed to fill whole buffer"),
        (wrong_magic, "Invalid EAI magic/version"),
        (
            TOY_EAI[..TOY_EAI.len() - 1].to_vec(),
            "Invalid EAI catalogue size",
        ),
        (impossible_offset, "Invalid EAI catalogue size"),
        (impossible_length, "Invalid EAI catalogue size"),
        (trailing, "Invalid EAI catalogue size"),
        (bad_digest, "EAI catalogue checksum mismatch"),
    ] {
        fs::write(dir.join("input.eai"), bytes).unwrap();
        rejects(dir, EXPORT, message);
        assert!(!dir.join("exported").exists());
    }
}

#[test]
fn eai_rejects_semantic_corruption_even_with_a_valid_checksum() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (offset, base) = toy_catalogue();
    for (pointer, value, message) in [
        ("/version", json!(42), "Unsupported EAI version"),
        ("/targets", json!([]), "EAI contains no targets"),
        (
            "/targets/0/name",
            json!("changed"),
            "EAI reference hash mismatch",
        ),
        ("/datasets", json!(null), "Missing EAI datasets"),
        (
            "/datasets/0/offset",
            json!(25),
            "Invalid EAI dataset bounds",
        ),
        ("/datasets/0/length", json!(0), "Invalid EAI dataset bounds"),
        (
            "/datasets/1/length",
            json!(u64::MAX),
            "Invalid EAI dataset bounds",
        ),
        (
            "/datasets/0/kind",
            json!("unrecognized"),
            "Invalid EAI entry kind",
        ),
        (
            "/datasets/0/kind",
            json!("global"),
            "Repeated EAI global sum",
        ),
        (
            "/datasets/4/kind",
            json!("statistic"),
            "EAI global sum missing",
        ),
        (
            "/datasets/1/name",
            json!("sample_A1"),
            "Invalid/repeated dataset name",
        ),
    ] {
        let mut catalogue = base.clone();
        *catalogue.pointer_mut(pointer).unwrap() = value;
        fs::write(dir.join("input.eai"), rewrite_catalogue(offset, &catalogue)).unwrap();
        rejects(dir, EXPORT, message);
        assert!(!dir.join("exported").exists(), "{pointer}");
    }
    let mut catalogue = base;
    catalogue["datasets"].as_array_mut().unwrap().pop().unwrap();
    fs::write(dir.join("input.eai"), rewrite_catalogue(offset, &catalogue)).unwrap();
    rejects(dir, EXPORT, "Inconsistent EAI data size");
    assert!(!dir.join("exported").exists());
}

#[test]
fn export_validates_only_selected_blocks_and_recovers_after_a_failed_export() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    let (_, catalogue) = toy_catalogue();
    let offset = catalogue["datasets"][0]["offset"].as_u64().unwrap() as usize;
    let length = catalogue["datasets"][0]["length"].as_u64().unwrap() as usize;
    // Corrupt a single zstd frame while preserving every catalogue offset.
    let mut bytes = TOY_EAI.to_vec();
    bytes[offset..offset + length].fill(0);
    fs::write(dir.join("input.eai"), bytes).unwrap();
    rejects(dir, EXPORT, "Unknown frame descriptor");
    assert!(!dir.join("exported").exists());
    rejects(
        dir,
        &[EXPORT, &["--dataset", "sample_A1"]].concat(),
        "Unknown frame descriptor",
    );
    assert!(!dir.join("exported").exists());
    run(
        dir,
        &[
            EXPORT,
            &["--dataset", "sample_A2", "--target", "GENE_EMPTY"],
        ]
        .concat(),
    );
    assert_eq!(
        fs::read_to_string(dir.join("exported/datasets/sample_A2.csv")).unwrap(),
        "gene_id,gene_name,abundance\n6,GENE_EMPTY,0\n"
    );
    assert!(!dir.join("exported/datasets/sample_A1.csv").exists());
    assert!(!dir.join("exported/global.csv").exists());
}

#[test]
fn export_checks_target_and_dataset_selection_before_publishing() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("input.eai"), TOY_EAI).unwrap();
    fs::write(dir.join("empty.txt"), "# comment\n\n").unwrap();
    for (args, expected) in [
        (vec!["--dataset", "unknown"], "requested dataset is not"),
        (
            vec!["--target", "unknown"],
            "requested target name not found",
        ),
        (vec!["--target-id", "0"], "target ID out of range"),
        (vec!["--target-id", "7"], "target ID out of range"),
        (vec!["--max-value", "0", "--min-value", "1"], "min-value"),
        (vec!["--target-list", "empty.txt"], "target list is empty"),
        (vec!["--dataset-list", "empty.txt"], "dataset list is empty"),
        (
            vec!["--global-only", "--dataset", "sample_A1"],
            "cannot be used with",
        ),
    ] {
        rejects(dir, &[EXPORT, &args].concat(), expected);
        assert!(!dir.join("exported").exists());
    }
}

#[test]
fn owner_tables_reject_corruption_in_both_strand_modes() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("ref.fa"), ">E\nACCTGATCGCA\n").unwrap();
    fs::write(dir.join("samples.tsv"), "sample\tref.fa\n").unwrap();
    let build = &[
        "build",
        "--index",
        "index",
        "--exons",
        "ref.fa",
        "--k",
        "5",
        "--threads",
        "2",
    ];
    let quantify = &[
        "quantify",
        "--index",
        "index",
        "--fof",
        "samples.tsv",
        "--output",
        "out",
        "--threads",
        "1",
    ];
    for opt in [&[][..], &["--strand-specific"][..]] {
        run(dir, &[build, opt].concat());
        let index = dir.join("index");
        let path = index.join("owners.bin");
        let original = fs::read(&path).unwrap();
        let mut longer = original.clone();
        longer.push(0);
        let mut invalid_id = original.clone();
        invalid_id[9..11].copy_from_slice(&2u16.to_le_bytes());
        let mut invalid_width = original.clone();
        invalid_width[8] = 32;
        let mut invalid_magic = original.clone();
        invalid_magic[4] ^= 1;
        for (contents, expected) in [
            (
                original[..original.len() - 1].to_vec(),
                "inconsistent owner table",
            ),
            (longer, "inconsistent owner table"),
            (invalid_id, "invalid target ID in owner table"),
            (invalid_width, "invalid owner table header"),
            (invalid_magic, "invalid owner table header"),
        ] {
            fs::write(&path, contents).unwrap();
            rejects(dir, quantify, expected);
            assert!(!dir.join("out").exists());
        }
        fs::write(&path, original).unwrap();
        run(dir, quantify);
        fs::remove_dir_all(dir.join("out")).unwrap();
        fs::remove_dir_all(index).unwrap();
    }
}

#[test]
fn metadata_conflicts_are_detected_before_quantification() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("ref.fa"), ">E\nACCTGATCGCA\n").unwrap();
    fs::write(dir.join("samples.tsv"), "sample\tref.fa\n").unwrap();
    run(
        dir,
        &[
            "build",
            "--index",
            "index",
            "--exons",
            "ref.fa",
            "--k",
            "5",
            "--threads",
            "2",
        ],
    );
    let path = dir.join("index/metadata.json");
    let original: Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    for (key, value, expected) in [
        ("format_version", json!(3), "unsupported index version"),
        (
            "sshash_version",
            json!("0.0.0"),
            "unsupported index version",
        ),
        ("k", json!(6), "invalid index k"),
        ("k", json!(7), "SSHash and metadata disagree"),
        ("minimizer", json!(1), "SSHash and metadata disagree"),
        ("indexed_kmers", json!(0), "SSHash and metadata disagree"),
        ("owner_bits", json!(8), "invalid owner width"),
        ("exons", json!([]), "index contains no targets"),
    ] {
        let mut meta = original.clone();
        meta[key] = value;
        fs::write(&path, serde_json::to_vec(&meta).unwrap()).unwrap();
        rejects(
            dir,
            &[
                "quantify",
                "--index",
                "index",
                "--fof",
                "samples.tsv",
                "--output",
                "out",
                "--threads",
                "1",
            ],
            expected,
        );
        assert!(!dir.join("out").exists());
    }
}

#[test]
fn target_ids_survive_the_16_bit_owner_boundary() {
    use std::fmt::Write as _;

    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    // Two k-mers have a unique owner and one is shared. Fill the intervening
    // target IDs with short sequences to cross the real owner-width threshold.
    fs::write(
        dir.join("reads.fa"),
        ">unique-start\nACT\n>unique-end\nCCC\n>shared\nAAA\n",
    )
    .unwrap();
    fs::write(dir.join("samples.tsv"), "reads\treads.fa\n").unwrap();
    for (targets, width) in [(65_534, 16), (65_535, 32)] {
        let mut fasta = String::from(">first\nAAANACT\n");
        for i in 2..targets {
            writeln!(fasta, ">target-{i}\nAC").unwrap();
        }
        fasta.push_str(">last\nAAANCCC\n");
        fs::write(dir.join("ref.fa"), fasta).unwrap();
        run(
            dir,
            &[
                "run",
                "--exons",
                "ref.fa",
                "--k",
                "3",
                "--threads",
                "2",
                "--index",
                "index",
                "--fof",
                "samples.tsv",
                "--output",
                "counts",
            ],
        );
        let meta: Value =
            serde_json::from_slice(&fs::read(dir.join("index/metadata.json")).unwrap()).unwrap();
        assert_eq!(meta["owner_bits"], width);
        assert_eq!(meta["duplicate_kmers"], 1);
        assert_eq!(meta["indexed_kmers"], 3);
        assert_eq!(meta["exons"].as_array().unwrap().len(), targets);
        run(
            dir,
            &[
                "export",
                "--input",
                "counts",
                "--dataset",
                "reads",
                "--target-id",
                "1",
                "--target-id",
                &targets.to_string(),
                "--output",
                "selected",
                "--threads",
                "1",
                "--compression",
                "none",
            ],
        );
        assert_eq!(
            fs::read_to_string(dir.join("selected/datasets/reads.csv")).unwrap(),
            format!("exon_id,exon_name,abundance\n1,first,1\n{targets},last,1\n"),
        );
        for name in ["index", "counts", "selected"] {
            fs::remove_dir_all(dir.join(name)).unwrap();
        }
    }
}

#[test]
fn per_target_overflow_aborts_both_serial_and_parallel_queries() {
    let temp = tempfile::tempdir().unwrap();
    let dir = temp.path();
    fs::write(dir.join("ref.fa"), ">E\nACCTG\n").unwrap();
    fs::write(
        dir.join("reads.fa"),
        ">first km:f:18446744073709.551615\nACCTG\n>second km:f:0.000001\nACCTG\n",
    )
    .unwrap();
    fs::write(dir.join("samples.tsv"), "sample\treads.fa\tunitigs\n").unwrap();
    run(
        dir,
        &[
            "build",
            "--index",
            "index",
            "--exons",
            "ref.fa",
            "--k",
            "5",
            "--threads",
            "2",
        ],
    );
    for threads in ["1", "3"] {
        rejects(
            dir,
            &[
                "quantify",
                "--index",
                "index",
                "--fof",
                "samples.tsv",
                "--output",
                "overflow",
                "--threads",
                threads,
                "--batch-bases",
                "1",
            ],
            "count overflow (u64)",
        );
        assert!(!dir.join("overflow").exists());
    }
    rejects(
        dir,
        &[
            "quantify",
            "--index",
            "index",
            "--fof",
            "samples.tsv",
            "--output",
            "overflow",
            "--threads",
            "2",
            "--keep-going",
        ],
        "all input datasets failed",
    );
    assert!(!dir.join("overflow").exists());
}
