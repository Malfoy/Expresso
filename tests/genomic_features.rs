use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::Path,
    process::{Command, Output},
};

fn invoke(dir: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_expresso"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap()
}

fn run(dir: &Path, args: &[&str]) -> Vec<u8> {
    let result = invoke(dir, args);
    assert!(
        result.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    result.stdout
}

fn reject(dir: &Path, args: &[&str], expected: &str) {
    let result = invoke(dir, args);
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(!result.status.success(), "{args:?} unexpectedly succeeded");
    assert!(stderr.contains(expected), "{args:?}: {stderr}");
}

fn reverse_complement(sequence: &[u8]) -> Vec<u8> {
    sequence
        .iter()
        .rev()
        .map(|&base| match base {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => panic!("unexpected base"),
        })
        .collect()
}

fn matrix_table(dir: &Path, name: &str) -> (Vec<String>, BTreeMap<String, Vec<u64>>) {
    let mut csv = csv::Reader::from_path(dir.join(format!("matrices/{name}.csv"))).unwrap();
    let headers = csv.headers().unwrap();
    assert_eq!(
        headers.iter().take(4).collect::<Vec<_>>(),
        ["target_id", "target_name", "gene_id", "gene_type"]
    );
    let datasets = headers.iter().skip(4).map(str::to_owned).collect();
    let mut rows = BTreeMap::new();
    for row in csv.records().map(Result::unwrap) {
        assert!(
            rows.insert(
                row[1].to_owned(),
                row.iter().skip(4).map(|v| v.parse().unwrap()).collect()
            )
            .is_none()
        );
    }
    (datasets, rows)
}

#[test]
fn all_five_mers_obey_feature_ownership_in_both_strand_modes() {
    const K: usize = 5;
    const PER_SAMPLE: usize = 16;
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let chr = b"ACGACCTGTACCGTTAAGTCCCAGTCGATTCCAGAACAGTCTGCAACGTTCAAGTGCC";
    let unannotated = b"ACGACCTGTAAAACG";
    fs::write(
        dir.join("genome.fa"),
        [&b">chr\n"[..], chr, b"\n>extra\n", unannotated, b"\n"].concat(),
    )
    .unwrap();
    fs::write(
        dir.join("genes.gtf"),
        concat!(
            "chr\tt\tgene\t8\t28\t.\t+\t.\tgene_id \"A\";\n",
            "chr\tt\texon\t8\t15\t.\t+\t.\tgene_id \"A\"; exon_id \"one\"; transcript_id \"AT\";\n",
            "chr\tt\texon\t22\t28\t.\t+\t.\tgene_id \"A\"; exon_id \"two\"; transcript_id \"AT\";\n",
            "chr\tt\tgene\t24\t39\t.\t-\t.\tgene_id \"B\";\n",
            "chr\tt\texon\t24\t30\t.\t-\t.\tgene_id \"B\"; exon_id \"lo\"; transcript_id \"BT\";\n",
            "chr\tt\texon\t35\t39\t.\t-\t.\tgene_id \"B\"; exon_id \"hi\"; transcript_id \"BT\";\n",
        ),
    )
    .unwrap();
    let a_junction = [&chr[12..15], &chr[21..24]].concat();
    let b_junction = [
        reverse_complement(&chr[34..37]),
        reverse_complement(&chr[27..30]),
    ]
    .concat();
    // Enumerate the biological feature sequences independently of index IDs and
    // compare the entire family of matrices. Each bit in a column identifies a
    // different query, so a false positive cannot cancel out a false negative.
    let features = [
        ("exons", "A:one", Some("A"), chr[7..15].to_vec()),
        ("exons", "A:two", Some("A"), chr[21..28].to_vec()),
        ("introns", "A:intronic", Some("A"), chr[15..21].to_vec()),
        ("junctions", "A:chr:15:22:+", Some("A"), a_junction),
        ("exons", "B:lo", Some("B"), reverse_complement(&chr[23..30])),
        ("exons", "B:hi", Some("B"), reverse_complement(&chr[34..39])),
        (
            "introns",
            "B:intronic",
            Some("B"),
            reverse_complement(&chr[30..34]),
        ),
        ("junctions", "B:chr:35:30:-", Some("B"), b_junction),
        (
            "intergenic",
            "intergenic:chr:@START:A",
            None,
            chr[..7].to_vec(),
        ),
        (
            "intergenic",
            "intergenic:chr:B:@END",
            None,
            chr[39..].to_vec(),
        ),
        (
            "intergenic",
            "intergenic:extra:@START:@END",
            None,
            unannotated.to_vec(),
        ),
    ];
    let universe = (0..4usize.pow(K as u32))
        .map(|n| {
            (0..K)
                .rev()
                .map(|pos| b"ACGT"[(n >> (2 * pos)) & 3])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut fof = String::new();
    let mut names = Vec::new();
    for (sample, queries) in universe.chunks_exact(PER_SAMPLE).enumerate() {
        let name = format!("sample-{sample:02}");
        let mut fasta = String::new();
        for (i, query) in queries.iter().enumerate() {
            use std::fmt::Write as _;
            writeln!(
                fasta,
                ">q{i} km:i:{}\n{}",
                1 << i,
                std::str::from_utf8(query).unwrap()
            )
            .unwrap();
        }
        fs::write(dir.join(format!("{name}.fa")), fasta).unwrap();
        fof.push_str(&format!("{name}\t{name}.fa\tunitigs\n"));
        names.push(name);
    }
    fs::write(dir.join("samples.tsv"), fof).unwrap();

    for stranded in [false, true] {
        let mut args = vec![
            "build",
            "--genomic-features",
            "--gtf",
            "genes.gtf",
            "--genome",
            "genome.fa",
            "--k",
            "5",
            "--junctions",
            "annotated",
            "--junction-min-anchor",
            "2",
            "--exon-flank",
            "0",
            "--index",
            "index",
            "--threads",
            "2",
        ];
        if stranded {
            args.push("--strand-specific");
        }
        run(dir, &args);
        run(
            dir,
            &[
                "quantify",
                "--index",
                "index",
                "--fof",
                "samples.tsv",
                "--output",
                "result",
                "--threads",
                "4",
                "--jobs",
                "3",
                "--batch-bases",
                "7",
                "--compression",
                "none",
            ],
        );
        let key = |sequence: &[u8]| {
            if stranded {
                sequence.to_vec()
            } else {
                sequence.to_vec().min(reverse_complement(sequence))
            }
        };
        let mut memberships = BTreeMap::<_, BTreeSet<usize>>::new();
        let samples = names.len();
        let mut expected = BTreeMap::<&str, BTreeMap<String, Vec<u64>>>::new();
        for (i, (kind, name, _, seq)) in features.iter().enumerate() {
            expected
                .entry(kind)
                .or_default()
                .insert((*name).into(), vec![0; samples]);
            for window in seq.windows(K) {
                memberships.entry(key(window)).or_default().insert(i);
                if stranded && *kind == "intergenic" {
                    memberships
                        .entry(reverse_complement(window))
                        .or_default()
                        .insert(i);
                }
            }
        }
        for kind in ["genes", "genes-with-introns"] {
            expected.insert(
                kind,
                ["A", "B"]
                    .map(|gene| (gene.into(), vec![0; samples]))
                    .into(),
            );
        }
        for (i, sequence) in universe.iter().enumerate() {
            let Some(hits) = memberships.get(&key(sequence)) else {
                continue;
            };
            let (kind, name, gene, _) = &features[*hits.first().unwrap()];
            let mut add = |table: &str, target: &str| {
                expected.get_mut(table).unwrap().get_mut(target).unwrap()[i / PER_SAMPLE] +=
                    1 << (i % PER_SAMPLE);
            };
            if hits.len() == 1 {
                add(kind, name);
            }
            if let Some(gene) = gene
                && hits.iter().all(|&id| features[id].2 == Some(gene))
            {
                add("genes-with-introns", gene);
                if hits.iter().all(|&id| features[id].0 != "introns") {
                    add("genes", gene);
                }
            }
        }
        let result = dir.join("result");
        for (kind, expected_rows) in expected {
            let (datasets, rows) = matrix_table(&result, kind);
            assert_eq!(datasets, names);
            assert_eq!(
                rows.keys().collect::<Vec<_>>(),
                expected_rows.keys().collect::<Vec<_>>()
            );
            for (name, counts) in expected_rows {
                assert_eq!(rows[&name], counts, "stranded={stranded} {kind}/{name}");
            }
        }
        fs::remove_dir_all(result).unwrap();
        fs::remove_dir_all(dir.join("index")).unwrap();
    }
}

fn matrix(dir: &Path, name: &str) -> BTreeMap<String, f64> {
    let mut csv = csv::Reader::from_path(dir.join(format!("matrices/{name}.csv"))).unwrap();
    assert_eq!(
        csv.headers().unwrap().iter().collect::<Vec<_>>(),
        ["target_id", "target_name", "gene_id", "gene_type", "sample"]
    );
    csv.records()
        .map(|record| {
            let row = record.unwrap();
            (row[1].to_owned(), row[4].parse().unwrap())
        })
        .collect()
}

#[test]
fn genome_features_enrich_exons_and_split_matrices_in_one_count() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut seed = 0x321f_d729u32;
    let mut genome = (0..140)
        .map(|_| {
            seed ^= seed << 13;
            seed ^= seed >> 17;
            seed ^= seed << 5;
            b"ACGT"[(seed & 3) as usize]
        })
        .collect::<Vec<_>>();
    let repeated = genome[10..21].to_vec();
    genome[34..45].copy_from_slice(&repeated);
    let shared_exonic = genome[20..31].to_vec();
    genome[60..71].copy_from_slice(&shared_exonic);
    genome[109] = b'N';
    genome[110..122].fill(b'A');
    let mut allele = genome.clone();
    allele[17] = if genome[17] == b'A' { b'C' } else { b'A' };
    for (name, seq) in [("genome.fa", &genome), ("allele.fa", &allele)] {
        fs::write(
            dir.join(name),
            format!(">chr1\n{}\n", std::str::from_utf8(seq).unwrap()),
        )
        .unwrap();
    }
    let gtf = concat!(
        "chr1\ttest\tgene\t11\t71\t.\t+\t.\tgene_id \"G1\"; gene_type \"protein_coding\";\n",
        "chr1\ttest\texon\t11\t31\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_id \"E1\";\n",
        "chr1\ttest\texon\t51\t71\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_id \"E2\";\n",
        "chr1\ttest\tgene\t101\t121\t.\t+\t.\tgene_id \"G2\"; gene_biotype \"lncRNA\";\n",
        "chr1\ttest\texon\t101\t121\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T2\"; exon_id \"E3\";\n",
    );
    fs::write(dir.join("annotation.gtf"), gtf).unwrap();
    fs::write(dir.join("allele.gtf"), gtf).unwrap();

    let accepted = [&genome[26..31], &genome[50..56]].concat(); // 5 + 6 bases
    let rejected = [&genome[27..31], &genome[50..57]].concat(); // 4 + 7 bases
    let queries = [
        (&genome[11..22], "0.5"),
        (&allele[11..22], "2.5"),
        (&genome[5..16], "3"),
        (&accepted, "4"),
        (&genome[31..42], "5"),
        (&genome[80..91], "6"),
        (&repeated, "7"),
        (&rejected, "8"),
        (&shared_exonic, "9"),
    ];
    let fasta = queries
        .iter()
        .enumerate()
        .map(|(i, (seq, weight))| {
            format!(
                ">u{i} km:f:{weight}\n{}\n",
                std::str::from_utf8(seq).unwrap()
            )
        })
        .collect::<String>();
    fs::write(dir.join("unitigs.fa"), fasta).unwrap();
    fs::write(dir.join("inputs.tsv"), "sample\tunitigs.fa\tunitigs\n").unwrap();

    run(
        dir,
        &[
            "build",
            "--genomic-features",
            "--gtf",
            "annotation.gtf",
            "--genome",
            "genome.fa",
            "--reference-pair",
            "allele.gtf",
            "allele.fa",
            "--junctions",
            "annotated",
            "--strand-specific",
            "--k",
            "11",
            "--threads",
            "2",
            "--index",
            "index",
        ],
    );
    run(
        dir,
        &[
            "quantify",
            "--index",
            "index",
            "--fof",
            "inputs.tsv",
            "--output",
            "raw",
            "--by-gene-type",
            "--threads",
            "2",
            "--batch-bases",
            "4",
            "--compression",
            "none",
            "--viewer-index",
        ],
    );
    let raw = dir.join("raw");
    assert_eq!(matrix(&raw, "genes")["G1"], 19.0);
    assert_eq!(matrix(&raw, "genes-with-introns")["G1"], 31.0);
    assert_eq!(matrix(&raw, "exons")["G1:E1"], 6.0);
    assert_eq!(matrix(&raw, "exons")["G1:E2"], 0.0);
    assert_eq!(matrix(&raw, "introns")["G1:intronic"], 5.0);
    assert_eq!(matrix(&raw, "junctions")["G1:chr1:31:51:+"], 4.0);
    assert_eq!(matrix(&raw, "intergenic")["intergenic:chr1:G1:G2"], 6.0);
    assert_eq!(
        matrix(&raw, "gene-types/protein_coding"),
        BTreeMap::from([("G1".into(), 19.0)])
    );
    assert_eq!(
        matrix(&raw, "gene-types/lncRNA"),
        BTreeMap::from([("G2".into(), 0.0)])
    );
    assert!(raw.join("abundance.eai").exists());

    run(
        dir,
        &[
            "quantify",
            "--index",
            "index",
            "--fof",
            "inputs.tsv",
            "--output",
            "normalized",
            "--matrix-normalization",
            "fraction",
            "--threads",
            "1",
            "--compression",
            "none",
        ],
    );
    let normalized = dir.join("normalized");
    assert!((matrix(&normalized, "genes")["G1"] - 19.0 / 45.0).abs() < 1e-12);
    assert!((matrix(&normalized, "exons")["G1:E1"] - 6.0 / 45.0).abs() < 1e-12);

    let stat = run(
        dir,
        &["stat", "--index", "index", "--output", "exon-stat.csv"],
    );
    let report: serde_json::Value = serde_json::from_slice(&stat).unwrap();
    assert_eq!(report["exons"], 3);
    let mut reader = csv::Reader::from_path(dir.join("exon-stat.csv")).unwrap();
    let rows = reader
        .records()
        .map(Result::unwrap)
        .map(|row| (row[1].to_owned(), row))
        .collect::<BTreeMap<_, _>>();
    assert!(rows["G1:E1"][5].parse::<u64>().unwrap() > 0);
    assert!(rows["G2:E3"][4].parse::<u64>().unwrap() > 0);
    assert!(rows["G2:E3"][10].parse::<u64>().unwrap() > 0);
}

#[test]
fn three_reference_pairs_merge_named_exons_and_keep_anonymous_exons_separate() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    // The same exon is shifted on each assembly, while each anonymous exon
    // remains assembly-local. Each assembly contributes its own marker.
    for (i, (prefix, named, anonymous)) in [
        ("", "TCTACGG", "GATTGCC"),
        ("CG", "ATTACGG", "TCGACTG"),
        ("G", "CTAACGG", "GACATGC"),
    ]
    .into_iter()
    .enumerate()
    {
        let start = prefix.len() + 1;
        fs::write(
            dir.join(format!("ref{i}.fa")),
            format!(">chr\n{prefix}{named}{anonymous}\n"),
        )
        .unwrap();
        fs::write(
            dir.join(format!("ref{i}.gtf")),
            format!(
                "chr\tt\texon\t{start}\t{}\t.\t+\t.\tgene_id \"G\"; exon_id \"named\";\n                 chr\tt\texon\t{}\t{}\t.\t+\t.\tgene_id \"G\";\n",
                start + 6, start + 7, start + 13,
            ),
        )
        .unwrap();
    }
    fs::write(
        dir.join("reads.fa"),
        ">a\nTCTACGG\n>b\nATTACGG\n>c\nCTAACGG\n>d\nGATTGCC\n>e\nTCGACTG\n>f\nGACATGC\n",
    )
    .unwrap();
    fs::write(dir.join("samples.tsv"), "sample\treads.fa\n").unwrap();
    run(
        dir,
        &[
            "run",
            "--genomic-features",
            "--gtf",
            "ref0.gtf",
            "--genome",
            "ref0.fa",
            "--reference-pair",
            "ref1.gtf",
            "ref1.fa",
            "--reference-pair",
            "ref2.gtf",
            "ref2.fa",
            "--index",
            "index",
            "--k",
            "7",
            "--exon-flank",
            "0",
            "--strand-specific",
            "--threads",
            "2",
            "--fof",
            "samples.tsv",
            "--output",
            "result",
            "--compression",
            "none",
        ],
    );
    let result = dir.join("result");
    assert_eq!(
        matrix(&result, "exons"),
        BTreeMap::from([
            ("G:named".into(), 3.0),
            ("G:ref1:chr:8-14:+".into(), 1.0),
            ("G:ref2:chr:10-16:+".into(), 1.0),
            ("G:ref3:chr:9-15:+".into(), 1.0),
        ])
    );
    assert_eq!(matrix(&result, "genes")["G"], 6.0);
    let meta: serde_json::Value =
        serde_json::from_slice(&run(dir, &["inspect", "--index", "index"])).unwrap();
    assert_eq!(meta["features"]["references"], 3);
    assert_eq!(meta["features"]["exon_flank"], 0);
    assert!(!result.join("matrices/junctions.csv").exists());
    assert!(!result.join("matrices/gene-types").exists());
}

#[test]
fn ordered_junction_matrices_follow_merged_exon_limit_and_keep_empty_edges() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(
        dir.join("genome.fa"),
        ">chr\nAAAACTGGACCACTCGCCTGATCGTACGAACCCGT\n",
    )
    .unwrap();
    fs::write(
        dir.join("genes.gtf"),
        concat!(
            "chr\tt\texon\t1\t6\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; exon_id \"A\";\n",
            "chr\tt\texon\t11\t16\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; exon_id \"B\";\n",
            "chr\tt\texon\t21\t26\t.\t+\t.\tgene_id \"G\"; transcript_id \"T\"; exon_id \"C\";\n",
            "chr\tt\texon\t2\t6\t.\t+\t.\tgene_id \"G\"; transcript_id \"ALT\"; exon_id \"D\";\n",
        ),
    )
    .unwrap();
    fs::write(dir.join("reads.fa"), ">r\nCTGATC\n").unwrap();
    fs::write(dir.join("samples.tsv"), "sample\treads.fa\n").unwrap();
    for (limit, anchor, expected) in [
        ("2", "2", vec!["G:chr:6:11:+", "G:chr:16:21:+"]),
        (
            "3",
            "2",
            vec![
                "G:chr:6:11:+",
                "G:chr:6:21:+",
                "G:chr:16:1:+",
                "G:chr:16:21:+",
                "G:chr:26:1:+",
                "G:chr:26:11:+",
            ],
        ),
        ("2", "3", vec!["G:chr:6:11:+", "G:chr:16:21:+"]),
    ] {
        run(
            dir,
            &[
                "run",
                "--genomic-features",
                "--gtf",
                "genes.gtf",
                "--genome",
                "genome.fa",
                "--index",
                "index",
                "--k",
                "5",
                "--junctions",
                "all",
                "--junction-max-exons",
                limit,
                "--junction-min-anchor",
                anchor,
                "--exon-flank",
                "0",
                "--threads",
                "2",
                "--fof",
                "samples.tsv",
                "--output",
                "result",
                "--compression",
                "none",
            ],
        );
        let rows = matrix(&dir.join("result"), "junctions");
        assert_eq!(
            rows.keys().map(String::as_str).collect::<BTreeSet<_>>(),
            expected.into_iter().collect()
        );
        let meta: serde_json::Value =
            serde_json::from_slice(&run(dir, &["inspect", "--index", "index"])).unwrap();
        let stats = &meta["junctions"]["stats"];
        assert_eq!(stats["annotated_junctions"], 2);
        assert_eq!(stats["expanded_genes"], u64::from(limit == "3"));
        assert_eq!(stats["genes_above_limit"], u64::from(limit == "2"));
        assert_eq!(stats["additional_pairs"], if limit == "3" { 4 } else { 0 });
        if anchor == "3" {
            assert_eq!(stats["sequence_records"], 0);
            assert!(rows.values().all(|&count| count == 0.0));
        } else {
            assert!(stats["sequence_records"].as_u64().unwrap() >= 2);
        }
        fs::remove_dir_all(dir.join("result")).unwrap();
        fs::remove_dir_all(dir.join("index")).unwrap();
    }
}

#[test]
fn coverage_counts_and_exact_histogram_edges_include_short_exons() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    fs::write(
        dir.join("exons.fa"),
        ">repeat\nAAAAANCCC\n>shared\nCCC\n>short\nAC\n>ten-percent\nACGACCTGTACN\n",
    )
    .unwrap();
    run(
        dir,
        &[
            "build",
            "--exons",
            "exons.fa",
            "--k",
            "3",
            "--strand-specific",
            "--threads",
            "2",
            "--index",
            "index",
        ],
    );
    let report: serde_json::Value = serde_json::from_slice(&run(
        dir,
        &["stat", "--index", "index", "--output", "report.csv"],
    ))
    .unwrap();
    assert_eq!(report["exons"], 4);
    assert_eq!(report["exons_without_windows"], 1);
    for (kind, expected_bins) in [
        ("excluded", [1, 5, 10]),
        ("undefined", [0, 1, 4]),
        ("shared", [0, 1, 10]),
        ("repeated_within_sequence", [0, 0, 4]),
    ] {
        let histogram = report[format!("{kind}_percent_distribution")]
            .as_array()
            .unwrap();
        assert_eq!(histogram.len(), 11);
        assert_eq!(histogram[0]["percent"], "[0, 10)");
        assert_eq!(histogram[10]["percent"], "100");
        let bins = histogram
            .iter()
            .enumerate()
            .flat_map(|(i, bin)| std::iter::repeat_n(i, bin["exons"].as_u64().unwrap() as usize))
            .collect::<Vec<_>>();
        assert_eq!(bins, expected_bins, "{kind}");
    }
    let report_path = dir.join("report.csv");
    let file = fs::read(&report_path).unwrap();
    let mut csv = csv::Reader::from_reader(file.as_slice());
    let rows = csv
        .records()
        .map(Result::unwrap)
        .map(|row| (row[1].to_owned(), row))
        .collect::<BTreeMap<_, _>>();
    for (name, counts, repeated) in [
        ("repeat", [7, 4, 3, 1, 3], 3),
        ("shared", [1, 1, 0, 1, 0], 0),
        ("short", [0, 0, 0, 0, 0], 0),
        ("ten-percent", [10, 9, 1, 0, 9], 0),
    ] {
        let row = &rows[name];
        assert_eq!(
            row.iter()
                .skip(2)
                .take(5)
                .map(|v| v.parse::<u64>().unwrap())
                .collect::<Vec<_>>(),
            counts,
            "{name}"
        );
        assert_eq!(row[10].parse::<u64>().unwrap(), repeated);
        for (column, n) in [
            (7, counts[2]),
            (8, counts[3]),
            (9, counts[2] + counts[3]),
            (11, repeated),
        ] {
            if counts[0] == 0 {
                assert_eq!(&row[column], "");
            } else {
                assert!(
                    (row[column].parse::<f64>().unwrap() - n as f64 * 100.0 / counts[0] as f64)
                        .abs()
                        < 1e-10
                );
            }
        }
    }
    reject(
        dir,
        &["stat", "--index", "index", "--output", "report.csv"],
        "File exists",
    );
    assert_eq!(fs::read(report_path).unwrap(), file);

    let invalid =
        String::from_utf8(file)
            .unwrap()
            .replacen("repeat,7,4,3,1,3", "repeat,7,4,3,1,8", 1);
    fs::write(dir.join("index/exon-coverage.csv"), invalid).unwrap();
    reject(
        dir,
        &["stat", "--index", "index", "--output", "invalid.csv"],
        "invalid exon coverage counts",
    );
    assert!(!dir.join("invalid.csv").exists());
}

#[test]
fn invalid_genomic_references_leave_no_partial_index() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let reference = ">chr\nACGTACGATCATTGTCA\n";
    let exon = "chr\tt\texon\t1\t9\t.\t+\t.\tgene_id \"G\"; exon_id \"E\";\n";
    fs::write(dir.join("genome.fa"), reference).unwrap();
    fs::write(dir.join("extra.fa"), reference).unwrap();
    fs::write(dir.join("genes.gtf"), exon).unwrap();
    let basic = [
        "build",
        "--genomic-features",
        "--gtf",
        "genes.gtf",
        "--genome",
        "genome.fa",
        "--k",
        "7",
        "--index",
        "index",
        "--threads",
        "2",
    ];
    for (gtf, args, expected) in [
        (
            exon.to_owned(),
            vec!["--exon-flank", "7"],
            "exon-flank must be smaller than k",
        ),
        (
            exon.to_owned(),
            vec!["--genome", "extra.fa"],
            "duplicate genome contig",
        ),
        (
            exon.to_owned(),
            vec!["--junctions", "annotated"],
            "expected one transcript_id",
        ),
        (
            exon.to_owned(),
            vec!["--reference-pair", "extra.gtf"],
            "2 values required",
        ),
        (
            exon.replacen("chr", "missing", 1),
            vec![],
            "annotated contigs missing",
        ),
        (
            exon.replace("\t9\t", "\t99\t"),
            vec![],
            "exceeds chr length",
        ),
        (
            exon.replace("\t1\t", "\t0\t"),
            vec![],
            "invalid GTF coordinates",
        ),
        (
            exon.replace("\t+\t", "\t.\t"),
            vec![],
            "expected a + or - strand",
        ),
        (
            exon.replace("gene_id \"G\";", ""),
            vec![],
            "expected one gene_id",
        ),
        (
            format!("{exon}{}", exon.replace("\t+\t", "\t-\t")),
            vec![],
            "conflicting strands",
        ),
        (
            "# no records\n".into(),
            vec![],
            "contains no genes or exons",
        ),
        ("chr\tt\texon\n".into(), vec![], "expected nine GTF columns"),
    ] {
        fs::write(dir.join("genes.gtf"), gtf).unwrap();
        reject(dir, &[basic.as_slice(), &args].concat(), expected);
        assert!(!dir.join("index").exists());
    }
    fs::write(
        dir.join("genes.gtf"),
        exon.replace("exon_id", "gene_type \"protein_coding\"; exon_id"),
    )
    .unwrap();
    fs::write(
        dir.join("extra.gtf"),
        exon.replace("exon_id", "gene_biotype \"lncRNA\"; exon_id"),
    )
    .unwrap();
    reject(
        dir,
        &[
            basic.as_slice(),
            &["--reference-pair", "extra.gtf", "extra.fa"],
        ]
        .concat(),
        "conflicting biotypes",
    );
    assert!(!dir.join("index").exists());
}

#[test]
fn compressed_cpm_matrices_keep_sample_order_exclude_failures_and_preserve_raw_vectors() {
    use std::{
        io::{Read, Write},
        path::PathBuf,
    };

    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut gtf = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gtf.write_all(b"chr\tt\texon\t1\t8\t.\t+\t.\tgene_id \"G\"; exon_id \"E\";\n")
        .unwrap();
    fs::write(dir.join("genes.gtf.gz"), gtf.finish().unwrap()).unwrap();
    let mut genome = xz2::write::XzEncoder::new(Vec::new(), 1);
    genome.write_all(b">chr\nACGTACGA\n").unwrap();
    fs::write(dir.join("genome.fa.xz"), genome.finish().unwrap()).unwrap();
    fs::write(
        dir.join("reads.fa"),
        ">match km:i:200\nACGTA\n>miss\nTTTTT\n",
    )
    .unwrap();
    fs::write(
        dir.join("weighted.fa"),
        ">match km:f:2.5\nACGTA\n>miss KC:i:15\nTTTTTT\n",
    )
    .unwrap();
    fs::write(dir.join("zero.fa"), ">short\nAA\n>unknown\nNNNNN\n").unwrap();
    fs::write(dir.join("failed.fa"), ">broken\nACGTA\n").unwrap();
    fs::write(
        dir.join("samples.tsv"),
        "z-reads\treads.fa\treads\nbad\tfailed.fa\tunitigs\na-weighted\tweighted.fa\tunitigs\nzero\tzero.fa\n",
    )
    .unwrap();
    run(
        dir,
        &[
            "build",
            "--genomic-features",
            "--gtf",
            "genes.gtf.gz",
            "--genome",
            "genome.fa.xz",
            "--index",
            "index",
            "--k",
            "5",
            "--strand-specific",
            "--threads",
            "2",
        ],
    );
    let quant = [
        "quantify",
        "--index",
        "index",
        "--fof",
        "samples.tsv",
        "--threads",
        "3",
        "--jobs",
        "8",
        "--matrix-normalization",
        "cpm",
        "--by-gene-type",
        "--unitig-k",
        "5",
    ];
    reject(
        dir,
        &[quant.as_slice(), &["--output", "strict"]].concat(),
        "unitig has no",
    );
    assert!(!dir.join("strict").exists());

    for (codec, suffix) in [("gz", "gz"), ("xz", "xz"), ("zstd", "zst")] {
        run(
            dir,
            &[
                quant.as_slice(),
                &["--keep-going", "--compression", codec, "--output", codec],
            ]
            .concat(),
        );
        let root = dir.join(codec);
        let table = |path: PathBuf| {
            let file = fs::File::open(path).unwrap();
            let decoder: Box<dyn Read> = match codec {
                "gz" => Box::new(flate2::read::GzDecoder::new(file)),
                "xz" => Box::new(xz2::read::XzDecoder::new(file)),
                "zstd" => Box::new(zstd::stream::read::Decoder::new(file).unwrap()),
                _ => unreachable!(),
            };
            let mut reader = csv::Reader::from_reader(decoder);
            assert_eq!(
                reader.headers().unwrap().iter().collect::<Vec<_>>(),
                [
                    "target_id",
                    "target_name",
                    "gene_id",
                    "gene_type",
                    "z-reads",
                    "a-weighted",
                    "zero"
                ]
            );
            reader.records().map(Result::unwrap).collect::<Vec<_>>()
        };
        let row = table(root.join(format!("matrices/genes.csv.{suffix}")));
        assert_eq!(row.len(), 1);
        assert_eq!(&row[0][1], "G");
        assert_eq!(&row[0][3], "");
        for (i, expected) in [(4, 500_000.0), (5, 2.5 / 17.5 * 1_000_000.0), (6, 0.0)] {
            assert!((row[0][i].parse::<f64>().unwrap() - expected).abs() < 1e-8);
        }
        assert_eq!(
            row,
            table(root.join(format!("matrices/gene-types/@unknown.csv.{suffix}")))
        );
        assert!(table(root.join(format!("matrices/intergenic.csv.{suffix}"))).is_empty());
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(root.join("manifest.json")).unwrap()).unwrap();
        assert_eq!(manifest["failed_datasets"].as_array().unwrap().len(), 1);
        assert_eq!(manifest["failed_datasets"][0]["name"], "bad");
        let target = format!("export-{codec}");
        run(
            dir,
            &[
                "export",
                "--input",
                codec,
                "--global-only",
                "--with-names",
                "--output",
                &target,
                "--threads",
                "1",
                "--compression",
                "none",
            ],
        );
        let global = fs::read_to_string(dir.join(&target).join("global.csv")).unwrap();
        assert_eq!(global, "gene_id,gene_name,abundance\n1,G,4\n");
    }
}
