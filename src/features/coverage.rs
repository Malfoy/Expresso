use super::{Catalog, Kind};
use crate::{
    index::{Exon, Owners},
    input, output,
};
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use sshash_lib::{Dictionary, Kmer, KmerBits};
use std::{
    fs::{self, File},
    io,
    path::Path,
};

const REPORT: &str = "exon-coverage.csv";

#[derive(Default)]
struct Counts {
    windows: u64,
    valid: u64,
    assigned: u64,
    repeated_within_sequence: u64,
}

#[derive(Serialize, Deserialize)]
struct Row {
    target_id: usize,
    exon: String,
    windows: u64,
    valid: u64,
    undefined: u64,
    shared: u64,
    assigned: u64,
    undefined_percent: Option<f64>,
    shared_percent: Option<f64>,
    excluded_percent: Option<f64>,
    repeated_within_sequence: u64,
    repeated_within_sequence_percent: Option<f64>,
}

pub fn write_coverage<const K: usize>(
    root: &Path,
    reference: &Path,
    dict: &Dictionary,
    owners: &Owners,
    targets: &[Exon],
    catalog: Option<&Catalog>,
) -> Result<()>
where
    Kmer<K>: KmerBits,
{
    let mut counts = (0..targets.len())
        .map(|_| Counts::default())
        .collect::<Vec<_>>();
    let mut serial = 0;
    let mut query = dict.create_streaming_query::<K>();
    let mut uppercase = Vec::new();
    let mut keys = Vec::new();
    input::records(reference, |header, seq| {
        let id = if let Some(catalog) = catalog {
            let id = std::str::from_utf8(header)?.parse::<usize>()? - 1;
            if catalog.items[id].kind != Kind::Exon {
                return Ok(());
            }
            id
        } else {
            serial += 1;
            serial - 1
        };
        let row = &mut counts[id];
        if seq.len() < K {
            return Ok(());
        }
        row.windows += (seq.len() - K + 1) as u64;
        keys.clear();
        for run in seq.split(|b| !input::is_dna(*b)).filter(|s| s.len() >= K) {
            uppercase.clear();
            uppercase.extend_from_slice(run);
            uppercase.make_ascii_uppercase();
            row.valid += (run.len() - K + 1) as u64;
            query.reset();
            for window in uppercase.windows(K) {
                let hit = query.lookup(window);
                ensure!(hit.is_found(), "exon k-mer missing from dictionary");
                row.assigned += u64::from(owners.target(hit) == Some(id));
                keys.push(owners.slot(hit));
            }
        }
        keys.sort_unstable();
        row.repeated_within_sequence += keys
            .chunk_by(|a, b| a == b)
            .filter(|positions| positions.len() > 1)
            .map(|positions| positions.len() as u64)
            .sum::<u64>();
        Ok(())
    })?;
    output::csv(&root.join(REPORT), output::Compression::None, |csv| {
        for (i, c) in counts.iter().enumerate() {
            if catalog.is_some_and(|cat| cat.items[i].kind != Kind::Exon) {
                continue;
            }
            let pct = |n| (c.windows > 0).then(|| n as f64 * 100.0 / c.windows as f64);
            csv.serialize(Row {
                target_id: i + 1,
                exon: targets[i].name.clone(),
                windows: c.windows,
                valid: c.valid,
                undefined: c.windows - c.valid,
                shared: c.valid - c.assigned,
                assigned: c.assigned,
                undefined_percent: pct(c.windows - c.valid),
                shared_percent: pct(c.valid - c.assigned),
                excluded_percent: pct(c.windows - c.assigned),
                repeated_within_sequence: c.repeated_within_sequence,
                repeated_within_sequence_percent: pct(c.repeated_within_sequence),
            })?;
        }
        Ok(())
    })
}

pub fn stat(index: &Path, destination: Option<&Path>) -> Result<()> {
    let path = index.join(REPORT);
    let mut reader = csv::Reader::from_path(&path).with_context(|| format!(
        "opening {}; rebuild an exon index or use build --genomic-features to record exon coverage", path.display()
    ))?;
    let mut total = 0;
    let mut no_windows = 0;
    let mut bins = [0u64; 11];
    let mut undefined_bins = [0u64; 11];
    let mut shared_bins = [0u64; 11];
    let mut repeated_bins = [0u64; 11];
    for record in reader.deserialize::<Row>() {
        let row = record?;
        ensure!(
            row.assigned <= row.valid
                && row.valid <= row.windows
                && row.undefined == row.windows - row.valid
                && row.shared == row.valid - row.assigned
                && row.repeated_within_sequence <= row.valid,
            "invalid exon coverage counts"
        );
        total += 1;
        if row.windows == 0 {
            no_windows += 1;
        } else {
            let bin = |n| (u128::from(n) * 10 / u128::from(row.windows)) as usize;
            bins[bin(row.windows - row.assigned)] += 1;
            undefined_bins[bin(row.undefined)] += 1;
            shared_bins[bin(row.shared)] += 1;
            repeated_bins[bin(row.repeated_within_sequence)] += 1;
        }
    }
    if let Some(destination) = destination {
        let parent = destination
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        fs::create_dir_all(parent)?;
        let mut file = tempfile::NamedTempFile::new_in(parent)?;
        io::copy(&mut File::open(path)?, &mut file)?;
        file.persist_noclobber(destination)?;
    }
    let histogram = |bins: [u64; 11]| {
        bins.into_iter()
            .enumerate()
            .map(|(i, n)| {
                let range = if i == 10 {
                    "100".to_owned()
                } else {
                    format!("[{}, {})", i * 10, (i + 1) * 10)
                };
                serde_json::json!({"percent":range,"exons":n})
            })
            .collect::<Vec<_>>()
    };
    println!(
        "{}",
        serde_json::to_string_pretty(&serde_json::json!({
            "exons":total, "exons_without_windows":no_windows,
            "undefined_percent_distribution":histogram(undefined_bins),
            "shared_percent_distribution":histogram(shared_bins),
        "repeated_within_sequence_percent_distribution":histogram(repeated_bins),
            "excluded_percent_distribution":histogram(bins),
        }))?
    );
    Ok(())
}
