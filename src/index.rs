use crate::{BuildArgs, features, input};
use anyhow::{Context, Result, ensure};
use ggcat_api::{ExtraElaboration, GGCATConfig, GGCATInstance, GeneralSequenceBlockData};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use sshash_lib::streaming_query::LookupResult;
use sshash_lib::{BuildConfiguration, Dictionary, DictionaryBuilder, Kmer, KmerBits};
use std::{
    collections::BTreeSet,
    fs::{self, File},
    io::{BufReader, BufWriter, Read, Write},
    path::Path,
    sync::atomic::{AtomicU16, AtomicU32, Ordering},
};

const FORMAT_VERSION: u32 = 1;
const FEATURE_FORMAT_VERSION: u32 = 2;
pub(crate) const OWNER_MAGIC: &[u8; 8] = b"EXPRown1";
const STRANDED_OWNER_MAGIC: &[u8; 8] = b"EXPRstr1";

#[derive(Serialize, Deserialize)]
pub struct Exon {
    pub name: String,
    pub length: usize,
    pub unique_kmers: u64,
    /// Valid ACGT k-mer positions in exonic sequence, excluding junction contexts.
    /// Absent in indexes built before normalization support.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kmer_length: Option<u64>,
}

#[derive(Serialize, Deserialize)]
pub struct Metadata {
    pub format_version: u32,
    pub expresso_version: String,
    pub sshash_version: String,
    pub k: usize,
    pub minimizer: usize,
    pub owner_bits: u8,
    pub indexed_kmers: usize,
    pub duplicate_kmers: usize,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub strand_specific: bool,
    /// Number of observed orientations across the canonical SSHash keys.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub oriented_kmers: Option<usize>,
    #[serde(default)]
    pub level: crate::Level,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub junctions: Option<crate::junctions::Metadata>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub isoforms: Option<crate::isoforms::ModelRef>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub features: Option<features::Catalog>,
    pub exons: Vec<Exon>,
}

impl Metadata {
    pub fn load(dir: &Path) -> Result<Self> {
        let meta: Self =
            serde_json::from_reader(BufReader::new(File::open(dir.join("metadata.json"))?))?;
        let version = if meta.features.is_some() {
            FEATURE_FORMAT_VERSION
        } else {
            FORMAT_VERSION
        };
        ensure!(
            meta.format_version == version && meta.sshash_version == "0.7.1",
            "unsupported index version; rebuild the index"
        );
        ensure!(
            (3..=63).contains(&meta.k) && meta.k % 2 == 1,
            "invalid index k"
        );
        ensure!(!meta.exons.is_empty(), "index contains no targets");
        if let Some(catalog) = &meta.features {
            catalog.validate(meta.exons.len())?;
        }
        Ok(meta)
    }
}

// One reserved value for unassigned, one for shared. No auxiliary hash map.
enum OwnerTable {
    U16(Vec<u16>),
    U32(Vec<u32>),
}

pub struct Owners {
    table: OwnerTable,
    strand_specific: bool,
}

#[inline]
fn owner_slot(hit: LookupResult, strand_specific: bool) -> usize {
    let id = hit.kmer_id as usize;
    if strand_specific {
        // SSHash reports orientation relative to the stored simplitig, which
        // is consistent between index construction and subsequent queries.
        2 * id + usize::from(hit.kmer_orientation < 0)
    } else {
        id
    }
}

impl Owners {
    #[inline]
    fn id(&self, slot: usize) -> u32 {
        match &self.table {
            OwnerTable::U16(v) => match v[slot] {
                u16::MAX => u32::MAX,
                id => u32::from(id),
            },
            OwnerTable::U32(v) => v[slot],
        }
    }

    #[inline]
    pub fn slot(&self, hit: LookupResult) -> usize {
        owner_slot(hit, self.strand_specific)
    }

    #[inline]
    pub fn target(&self, hit: LookupResult) -> Option<usize> {
        let id = self.id(self.slot(hit));
        (id != 0 && id != u32::MAX).then(|| id as usize - 1)
    }

    fn write(&self, path: &Path) -> Result<()> {
        let mut out = BufWriter::new(File::create(path)?);
        out.write_all(if self.strand_specific {
            STRANDED_OWNER_MAGIC
        } else {
            OWNER_MAGIC
        })?;
        match &self.table {
            OwnerTable::U16(v) => {
                out.write_all(&[16])?;
                for x in v {
                    out.write_all(&x.to_le_bytes())?;
                }
            }
            OwnerTable::U32(v) => {
                out.write_all(&[32])?;
                for x in v {
                    out.write_all(&x.to_le_bytes())?;
                }
            }
        }
        out.flush()?;
        Ok(())
    }
    pub fn load(dir: &Path, meta: &Metadata) -> Result<Self> {
        let file = File::open(dir.join("owners.bin"))?;
        ensure!(matches!(meta.owner_bits, 16 | 32), "invalid owner width");
        let slots = meta
            .indexed_kmers
            .checked_mul(if meta.strand_specific { 2 } else { 1 })
            .context("invalid owner table size")?;
        let expected = (slots as u64)
            .checked_mul(meta.owner_bits as u64 / 8)
            .and_then(|n| n.checked_add(9))
            .context("invalid owner table size")?;
        ensure!(
            file.metadata()?.len() == expected,
            "truncated or inconsistent owner table"
        );
        let mut reader = BufReader::new(file);
        let mut header = [0; 9];
        reader.read_exact(&mut header)?;
        let magic = if meta.strand_specific {
            STRANDED_OWNER_MAGIC
        } else {
            OWNER_MAGIC
        };
        ensure!(
            &header[..8] == magic && header[8] == meta.owner_bits,
            "invalid owner table header"
        );
        let table = if meta.owner_bits == 16 {
            let mut v = Vec::with_capacity(slots);
            for _ in 0..slots {
                let mut b = [0; 2];
                reader.read_exact(&mut b)?;
                v.push(u16::from_le_bytes(b));
            }
            OwnerTable::U16(v)
        } else {
            let mut v = Vec::with_capacity(slots);
            for _ in 0..slots {
                let mut b = [0; 4];
                reader.read_exact(&mut b)?;
                v.push(u32::from_le_bytes(b));
            }
            OwnerTable::U32(v)
        };
        let owners = Self {
            table,
            strand_specific: meta.strand_specific,
        };
        for i in 0..slots {
            let id = owners.id(i);
            ensure!(
                id == u32::MAX || id as usize <= meta.exons.len(),
                "invalid target ID in owner table"
            );
        }
        Ok(owners)
    }
}

enum AtomicOwners {
    U16(Vec<AtomicU16>),
    U32(Vec<AtomicU32>),
}
impl AtomicOwners {
    fn new(kmers: usize, exons: usize) -> Result<Self> {
        ensure!(exons < u32::MAX as usize, "too many targets for 32-bit IDs");
        Ok(if exons < u16::MAX as usize {
            Self::U16((0..kmers).map(|_| AtomicU16::new(0)).collect())
        } else {
            Self::U32((0..kmers).map(|_| AtomicU32::new(0)).collect())
        })
    }
    fn assign(&self, kmer: usize, exon: u64, parents: Option<&[(u32, u32)]>) {
        macro_rules! assign {
            ($v:expr, $ty:ty) => {{
                let slot = &$v[kmer];
                let id = exon as $ty;
                let mut old = slot.load(Ordering::Relaxed);
                loop {
                    if old == id || old == <$ty>::MAX {
                        break;
                    }
                    let new = if old == 0 {
                        id
                    } else if let Some(parents) = parents {
                        let (old_root, old_exonic) = parents[old as usize - 1];
                        let (root, exonic) = parents[id as usize - 1];
                        if old_exonic != 0 && old_exonic == exonic {
                            exonic as $ty
                        } else if old_root == root {
                            root as $ty
                        } else {
                            <$ty>::MAX
                        }
                    } else {
                        <$ty>::MAX
                    };
                    match slot.compare_exchange_weak(old, new, Ordering::Relaxed, Ordering::Relaxed)
                    {
                        Ok(_) => break,
                        Err(current) => old = current,
                    }
                }
            }};
        }
        match self {
            Self::U16(v) => assign!(v, u16),
            Self::U32(v) => assign!(v, u32),
        }
    }
    fn finish(self) -> OwnerTable {
        match self {
            Self::U16(v) => OwnerTable::U16(v.into_iter().map(AtomicU16::into_inner).collect()),
            Self::U32(v) => OwnerTable::U32(v.into_iter().map(AtomicU32::into_inner).collect()),
        }
    }
}

pub fn num_kmers(dict: &Dictionary) -> Result<usize> {
    usize::try_from(dict.spss().total_bases() - dict.num_strings() * (dict.k() as u64 - 1))
        .context("index too large for this platform")
}

/// Staging in the destination parent permits a final atomic directory rename.
pub fn staging(destination: &Path) -> Result<tempfile::TempDir> {
    ensure!(
        !destination.exists(),
        "destination already exists: {}",
        destination.display()
    );
    let parent = destination
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    fs::create_dir_all(parent)?;
    Ok(tempfile::Builder::new()
        .prefix(".expresso-")
        .tempdir_in(parent)?)
}

pub fn publish(stage: tempfile::TempDir, destination: &Path) -> Result<()> {
    ensure!(
        !destination.exists(),
        "destination appeared while working: {}",
        destination.display()
    );
    fs::rename(stage.path(), destination)?;
    Ok(())
}

// GGCAT's minimizer calculation underflows at k=3. There are at most
// 32 canonical 3-mers, so use one single-k-mer simplitig per key.
fn write_single_kmer_simplitigs(reference: &Path, path: &Path) -> Result<()> {
    let mut keys = BTreeSet::new();
    input::records(reference, |_, sequence| {
        for window in sequence
            .windows(3)
            .filter(|w| w.iter().all(|&b| input::is_dna(b)))
        {
            let forward = [window[0], window[1], window[2]].map(|b| b.to_ascii_uppercase());
            let reverse = [
                crate::exons::complement(forward[2])?,
                crate::exons::complement(forward[1])?,
                crate::exons::complement(forward[0])?,
            ];
            keys.insert(forward.min(reverse));
        }
        Ok(())
    })?;
    let mut output = BufWriter::new(File::create(path)?);
    for (i, key) in keys.into_iter().enumerate() {
        writeln!(output, ">{}", i + 1)?;
        output.write_all(&key)?;
        output.write_all(b"\n")?;
    }
    output.flush()?;
    Ok(())
}

pub fn build(args: &BuildArgs) -> Result<()> {
    if args.isoforms {
        return crate::isoforms::build(args);
    }
    ensure!(
        args.threads > 0 && args.memory_gb > 0,
        "threads and memory-gb must be positive"
    );
    let m = args.minimizer.unwrap_or(19.min(args.k.saturating_sub(2)));
    let level = if args.genomic_features {
        crate::Level::Gene
    } else {
        args.level
    };
    args.junctions.validate(level, args.gtf.is_some())?;
    let mut config = BuildConfiguration::new(args.k, m).map_err(anyhow::Error::msg)?;
    let stage = staging(&args.index)?;
    let scratch = if let Some(dir) = &args.temp_dir {
        fs::create_dir_all(dir)?;
        tempfile::Builder::new()
            .prefix("expresso-build-")
            .tempdir_in(dir)?
    } else {
        tempfile::Builder::new()
            .prefix("scratch-")
            .tempdir_in(stage.path())?
    };
    let generated = stage.path().join(if args.genomic_features {
        "reference-features.fa"
    } else if level == crate::Level::Gene {
        "reference-genes.fa"
    } else {
        "reference-exons.fa"
    });
    let mut junction_metadata = None;
    let mut feature_catalog = None;
    let reference = if let Some(gtf) = &args.gtf {
        let stats = if args.genomic_features {
            let (catalog, stats) = features::prepare(args, &generated)?;
            feature_catalog = Some(catalog);
            stats
        } else {
            crate::exons::extract_reference(
                gtf,
                &args.genome,
                &generated,
                crate::output::Compression::None,
                level,
                args.k,
                &args.junctions,
            )?
        };
        if args.junctions.junctions != crate::junctions::Mode::None {
            junction_metadata = Some(crate::junctions::Metadata {
                mode: args.junctions.junctions,
                max_exons: args.junctions.junction_max_exons,
                min_anchor: args.junctions.junction_min_anchor,
                exon_counting: crate::junctions::ExonCounting::MergedOverlaps,
                stats,
            });
        }
        &generated
    } else {
        args.exons
            .as_ref()
            .context("provide --exons or --gtf with --genome")?
    };
    let normalized = scratch.path().join("exons.fa");
    let mut out = BufWriter::new(File::create(&normalized)?);
    let mut exons: Vec<Exon> = feature_catalog.as_ref().map_or_else(Vec::new, |catalog| {
        catalog
            .items
            .iter()
            .map(|item| Exon {
                name: item.name.clone(),
                length: 0,
                unique_kmers: 0,
                kmer_length: Some(0),
            })
            .collect()
    });
    let mut gene_ids = std::collections::HashMap::new();
    let mut runs = 0usize;
    input::records(reference, |header, seq| {
        let name = std::str::from_utf8(header)?
            .split_ascii_whitespace()
            .next()
            .context("empty reference header")?
            .to_string();
        let id = if feature_catalog.is_some() {
            name.parse().context("invalid genomic feature ID")?
        } else if level == crate::Level::Gene {
            *gene_ids.entry(name.clone()).or_insert(exons.len() + 1)
        } else {
            exons.len() + 1
        };
        if id > exons.len() {
            exons.push(Exon {
                name,
                length: 0,
                unique_kmers: 0,
                kmer_length: Some(0),
            });
        }
        // Junction contexts are additional evidence, not extra exonic reference length.
        let is_junction = feature_catalog
            .as_ref()
            .is_some_and(|c| c.items[id - 1].kind == features::Kind::Junction)
            || args.gtf.is_some()
                && header
                    .split(|b| b.is_ascii_whitespace())
                    .any(|field| field == b"kind=junction");
        if !is_junction {
            exons[id - 1].length = exons[id - 1]
                .length
                .checked_add(seq.len())
                .context("target length overflow")?;
        }
        // Explicit splitting ensures GGCAT cannot bridge an ambiguous base.
        for run in seq
            .split(|b| !input::is_dna(*b))
            .filter(|s| s.len() >= args.k)
        {
            if !is_junction {
                let length = exons[id - 1].kmer_length.as_mut().unwrap();
                *length = length
                    .checked_add((run.len() - args.k + 1) as u64)
                    .context("target k-mer length overflow")?;
            }
            writeln!(out, ">{id}")?;
            out.write_all(&run.to_ascii_uppercase())?;
            out.write_all(b"\n")?;
            runs += 1;
        }
        Ok(())
    })?;
    out.flush()?;
    drop(out);
    ensure!(!exons.is_empty(), "reference contains no target records");
    ensure!(runs > 0, "reference contains no valid {}-mers", args.k);
    ensure!(
        exons.len() < u32::MAX as usize,
        "too many targets for 32-bit IDs"
    );
    eprintln!(
        "Building simplitigs for {} targets (k={})",
        exons.len(),
        args.k
    );
    let simplitigs = stage.path().join("simplitigs.fa");
    if args.k == 3 {
        write_single_kmer_simplitigs(&normalized, &simplitigs)?;
    } else {
        // Link GGCAT into EXPRESSO so building an index needs no external executable.
        // Input has already been decompressed, parsed, and normalized by Helicase.
        let ggcat = GGCATInstance::create(GGCATConfig {
            temp_dir: Some(scratch.path().join("ggcat")),
            memory: args.memory_gb as f64,
            prefer_memory: false,
            total_threads_count: args.threads,
            intermediate_compression_level: None,
            stats_file: None,
            messages_callback: Some(|_, message| eprintln!("GGCAT: {message}")),
        })
        .context("initializing bundled GGCAT")?;
        ggcat
            .build_graph(
                vec![GeneralSequenceBlockData::FASTA((normalized.clone(), None))],
                simplitigs.clone(),
                None,
                args.k,
                args.threads,
                false,
                None,
                false,
                1,
                ExtraElaboration::FastSimplitigs,
                None,
            )
            .context("building GGCAT simplitigs")?;
    }
    let mut sequences = Vec::new();
    input::records(&simplitigs, |_, seq| {
        ensure!(
            seq.len() >= args.k && seq.iter().all(|b| input::is_dna(*b)),
            "invalid simplitig"
        );
        sequences.push(String::from_utf8(seq.to_ascii_uppercase())?);
        Ok(())
    })?;
    ensure!(!sequences.is_empty(), "no simplitigs were produced");
    config.num_threads = args.threads;
    config.ram_limit_gib = args.memory_gb;
    config.tmp_dirname = scratch.path().join("sshash");
    fs::create_dir_all(&config.tmp_dirname)?;
    eprintln!(
        "Constructing Rust SSHash from {} simplitigs",
        sequences.len()
    );
    let dict = DictionaryBuilder::new(config)
        .map_err(anyhow::Error::msg)?
        .build_from_sequences(sequences)
        .map_err(anyhow::Error::msg)?;
    let count = num_kmers(&dict)?;
    let slots_per_key = if args.strand_specific { 2 } else { 1 };
    let slots = count
        .checked_mul(slots_per_key)
        .context("owner table too large")?;
    let owners = AtomicOwners::new(slots, exons.len())?;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .build()?;
    eprintln!("Assigning {count} dictionary keys to targets");
    let parents = feature_catalog.as_ref().map(features::Catalog::parents);
    sshash_lib::dispatch_on_k!(args.k, K => assign::<K>(&normalized, &dict, &owners, &pool, args.strand_specific, parents.as_deref()))?;
    let owners = Owners {
        table: owners.finish(),
        strand_specific: args.strand_specific,
    };
    let bits = match &owners.table {
        OwnerTable::U16(_) => 16,
        OwnerTable::U32(_) => 32,
    };
    let mut observed = 0;
    let mut duplicate = 0;
    for start in (0..slots).step_by(slots_per_key) {
        let before = observed;
        for slot in start..start + slots_per_key {
            match owners.id(slot) {
                0 => (),
                u32::MAX => {
                    observed += 1;
                    duplicate += 1;
                }
                id => {
                    observed += 1;
                    exons[id as usize - 1].unique_kmers += 1;
                }
            }
        }
        ensure!(
            observed > before,
            "simplitig k-mer has no target; inconsistent GGCAT/SSHash index"
        );
    }
    if level == crate::Level::Exon || feature_catalog.is_some() {
        sshash_lib::dispatch_on_k!(args.k, K => features::write_coverage::<K>(
            stage.path(), reference, &dict, &owners, &exons, feature_catalog.as_ref()
        ))?;
    }
    dict.save(stage.path().join("dictionary"))
        .map_err(|e| anyhow::anyhow!("saving SSHash: {e}"))?;
    owners.write(&stage.path().join("owners.bin"))?;
    let meta = Metadata {
        level,
        junctions: junction_metadata,
        isoforms: None,
        features: feature_catalog,
        format_version: if args.genomic_features {
            FEATURE_FORMAT_VERSION
        } else {
            FORMAT_VERSION
        },
        expresso_version: env!("CARGO_PKG_VERSION").to_string(),
        sshash_version: "0.7.1".into(),
        k: args.k,
        minimizer: m,
        owner_bits: bits,
        indexed_kmers: count,
        duplicate_kmers: duplicate,
        strand_specific: args.strand_specific,
        oriented_kmers: args.strand_specific.then_some(observed),
        exons,
    };
    let mut out = BufWriter::new(File::create(stage.path().join("metadata.json"))?);
    serde_json::to_writer_pretty(&mut out, &meta)?;
    out.flush()?;
    drop(scratch);
    publish(stage, &args.index)?;
    eprintln!(
        "Index saved: {} ({bits}-bit target IDs, {duplicate} shared k-mers excluded)",
        args.index.display()
    );
    Ok(())
}

fn assign<const K: usize>(
    path: &Path,
    dict: &Dictionary,
    owners: &AtomicOwners,
    pool: &rayon::ThreadPool,
    strand_specific: bool,
    parents: Option<&[(u32, u32)]>,
) -> Result<()>
where
    Kmer<K>: KmerBits,
{
    input::batches_with(
        path,
        1 << 20,
        2 * pool.current_num_threads(),
        K - 1,
        |header, _| Ok(std::str::from_utf8(header)?.parse()?),
        |rx| {
            pool.install(|| {
                rx.into_iter().par_bridge().try_for_each_init(
                    || dict.create_streaming_query::<K>(),
                    |query, batch| -> Result<()> {
                        for (record, seq) in batch.records() {
                            query.reset();
                            for window in seq.windows(K) {
                                let hit = query.lookup(window);
                                ensure!(
                                    hit.is_found(),
                                    "reference k-mer absent from GGCAT/SSHash index"
                                );
                                owners.assign(
                                    owner_slot(hit, strand_specific),
                                    record.value,
                                    parents,
                                );
                            }
                        }
                        Ok(())
                    },
                )
            })
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hierarchical_owners_are_independent_of_assignment_order_and_width() {
        // 1-4: one gene, its exonic fallback, an intron, and an exon.
        // 5 is a junction of the same gene; 6-8 are a second gene and its exonic bins.
        // 9 and 10 are distinct intergenic regions.
        let parents = [
            (1, 0),
            (1, 2),
            (1, 0),
            (1, 2),
            (1, 2),
            (6, 0),
            (6, 7),
            (6, 7),
            (9, 0),
            (10, 0),
        ];
        let slots = parents.len().pow(3);
        for width_boundary in [65_534, 65_535] {
            let table = AtomicOwners::new(slots, width_boundary).unwrap();
            let cases = (1..=parents.len()).flat_map(|a| {
                (1..=parents.len()).flat_map(move |b| (1..=parents.len()).map(move |c| [a, b, c]))
            });
            let expected = cases
                .enumerate()
                .map(|(slot, ids)| {
                    for id in ids {
                        table.assign(slot, id as u64, Some(&parents));
                    }
                    let expected = match ids {
                        [a, b, c] if a == b && b == c => a as u32,
                        ids if ids.iter().all(|&id| [2, 4, 5].contains(&id)) => 2,
                        ids if ids.iter().all(|&id| id <= 5) => 1,
                        ids if ids.iter().all(|&id| [7, 8].contains(&id)) => 7,
                        ids if ids.iter().all(|&id| (6..=8).contains(&id)) => 6,
                        _ => u32::MAX,
                    };
                    (ids, expected)
                })
                .collect::<Vec<_>>();
            let owners = Owners {
                table: table.finish(),
                strand_specific: false,
            };
            for (slot, (ids, expected)) in expected.into_iter().enumerate() {
                assert_eq!(owners.id(slot), expected, "{width_boundary}: {ids:?}");
            }
        }
    }

    #[test]
    fn compact_ids_and_shared_ownership() {
        for n in [65_534, 65_535] {
            let table = AtomicOwners::new(3, n).unwrap();
            table.assign(0, 1, None);
            table.assign(0, 1, None);
            table.assign(1, 1, None);
            table.assign(1, 2, None);
            table.assign(1, 1, None);
            table.assign(2, n as u64, None);
            let owners = Owners {
                table: table.finish(),
                strand_specific: false,
            };
            assert_eq!(owners.id(0), 1);
            assert_eq!(owners.id(1), u32::MAX);
            assert_eq!(owners.id(2), n as u32);
            assert_eq!(matches!(owners.table, OwnerTable::U16(_)), n == 65_534);
        }
    }
}
