use super::{Catalog, Feature, Kind};
use crate::{
    BuildArgs,
    exons::{self, Locus},
    input, junctions, output,
};
use anyhow::{Context, Result, ensure};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    fs::File,
    io::{BufRead, BufReader, BufWriter, Write},
    path::Path,
};

#[derive(Default)]
struct Gene {
    strand: u8,
    start: usize,
    end: usize,
    biotype: Option<String>,
    exons: BTreeMap<Locus, BTreeSet<String>>,
}

type Contigs = BTreeMap<String, BTreeMap<String, Gene>>;

fn read_annotation(path: &Path, with_junctions: bool) -> Result<(Contigs, junctions::Annotation)> {
    let mut contigs: Contigs = BTreeMap::new();
    let mut junctions = junctions::Annotation::default();
    for (number, line) in BufReader::new(output::reader(path)?).lines().enumerate() {
        let line = line?;
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        (|| -> Result<()> {
            let columns: Vec<_> = line.splitn(9, '\t').collect();
            ensure!(columns.len() == 9, "expected nine GTF columns");
            if !matches!(columns[2], "gene" | "exon") {
                return Ok(());
            }
            let start: usize = columns[3].parse()?;
            let end: usize = columns[4].parse()?;
            ensure!(start > 0 && end >= start, "invalid GTF coordinates");
            ensure!(matches!(columns[6], "+" | "-"), "expected a + or - strand");
            let strand = columns[6].as_bytes()[0];
            let attributes = exons::attributes(columns[8])?;
            ensure!(attributes.genes.len() == 1, "expected one gene_id");
            ensure!(
                attributes.gene_types.len() <= 1,
                "conflicting gene biotypes"
            );
            let name = attributes.genes.into_iter().next().unwrap();
            let gene = contigs
                .entry(columns[0].to_owned())
                .or_default()
                .entry(name.clone())
                .or_default();
            if gene.strand == 0 {
                gene.strand = strand;
                gene.start = start;
            }
            ensure!(gene.strand == strand, "gene {name} has conflicting strands");
            gene.start = gene.start.min(start);
            gene.end = gene.end.max(end);
            if let Some(biotype) = attributes.gene_types.into_iter().next() {
                ensure!(
                    gene.biotype.as_ref().is_none_or(|old| old == &biotype),
                    "gene {name} has conflicting biotypes"
                );
                gene.biotype = Some(biotype);
            }
            if columns[2] == "exon" {
                let locus = Locus { start, end, strand };
                gene.exons
                    .entry(locus)
                    .or_default()
                    .extend(attributes.exons);
                if with_junctions {
                    ensure!(
                        attributes.transcripts.len() == 1,
                        "expected one transcript_id for junctions"
                    );
                    junctions.add(
                        columns[0],
                        &name,
                        attributes.transcripts.first().unwrap(),
                        locus,
                    )?;
                }
            }
            Ok(())
        })()
        .with_context(|| format!("{}: GTF line {}", path.display(), number + 1))?;
    }
    ensure!(
        !contigs.is_empty(),
        "{} contains no genes or exons",
        path.display()
    );
    Ok((contigs, junctions))
}

#[derive(Default)]
struct Registry {
    items: Vec<Feature>,
    genes: HashMap<String, (usize, usize, usize)>,
    features: HashMap<(KindKey, String), usize>,
}

#[derive(Clone, Copy, Hash, PartialEq, Eq)]
enum KindKey {
    Exon,
    Intergenic,
    Junction,
}

impl Registry {
    fn gene(&mut self, name: &str, biotype: Option<&str>) -> Result<(usize, usize, usize)> {
        if let Some(ids) = self.genes.get(name).copied() {
            if let Some(biotype) = biotype {
                let existing = &mut self.items[ids.0].biotype;
                ensure!(
                    existing.as_ref().is_none_or(|old| old == biotype),
                    "gene {name} has conflicting biotypes across references"
                );
                *existing = Some(biotype.to_owned());
            }
            return Ok(ids);
        }
        let root = self.items.len();
        let exonic = root + 1;
        let intron = root + 2;
        self.items.extend([
            Feature {
                name: name.into(),
                kind: Kind::GeneTotal,
                gene: None,
                exonic: None,
                biotype: biotype.map(str::to_owned),
            },
            Feature {
                name: format!("{name}:exonic"),
                kind: Kind::GeneExonic,
                gene: Some(root),
                exonic: Some(exonic),
                biotype: None,
            },
            Feature {
                name: format!("{name}:intronic"),
                kind: Kind::Intron,
                gene: Some(root),
                exonic: None,
                biotype: None,
            },
        ]);
        let ids = (root, exonic, intron);
        self.genes.insert(name.into(), ids);
        Ok(ids)
    }

    fn feature(
        &mut self,
        key: KindKey,
        name: String,
        gene: Option<usize>,
        exonic: Option<usize>,
    ) -> usize {
        let slot = self
            .features
            .entry((key, name.clone()))
            .or_insert(self.items.len());
        if *slot == self.items.len() {
            let kind = match key {
                KindKey::Exon => Kind::Exon,
                KindKey::Junction => Kind::Junction,
                KindKey::Intergenic => Kind::Intergenic,
            };
            self.items.push(Feature {
                name,
                kind,
                gene,
                exonic,
                biotype: None,
            });
        }
        *slot
    }
}

fn write_record(
    out: &mut impl Write,
    id: usize,
    seq: &[u8],
    strand: u8,
    buffer: &mut Vec<u8>,
) -> Result<()> {
    if seq.is_empty() {
        return Ok(());
    }
    writeln!(out, ">{}", id + 1)?;
    if strand == b'-' {
        buffer.clear();
        for &base in seq.iter().rev() {
            buffer.push(if input::is_dna(base) {
                exons::complement(base)?
            } else {
                b'N'
            });
        }
        out.write_all(buffer)?;
    } else {
        out.write_all(seq)?;
    }
    writeln!(out)?;
    Ok(())
}

pub fn prepare(args: &BuildArgs, path: &Path) -> Result<(Catalog, junctions::Stats)> {
    let flank = args.exon_flank.unwrap_or(5.min(args.k.saturating_sub(1)));
    ensure!(flank < args.k, "exon-flank must be smaller than k");
    ensure!(
        args.reference_pair.len().is_multiple_of(2),
        "expected GTF/genome pairs"
    );
    let primary = args
        .gtf
        .as_deref()
        .context("genomic features require a GTF")?;
    let references = std::iter::once((primary, args.genome.as_slice())).chain(
        args.reference_pair
            .chunks_exact(2)
            .map(|pair| (pair[0].as_path(), &pair[1..])),
    );
    let with_junctions = args.junctions.junctions != junctions::Mode::None;
    let mut registry = Registry::default();
    let mut out = BufWriter::with_capacity(1 << 20, File::create(path)?);
    let mut stats = junctions::Stats::default();
    let mut reverse = Vec::new();
    for (reference, (gtf, genomes)) in references.enumerate() {
        let (mut contigs, junctions) = read_annotation(gtf, with_junctions)?;
        let mut junctions = junctions.into_contigs();
        let mut seen = BTreeSet::new();
        for genome in genomes {
            exons::require_fasta(genome)?;
            input::records(genome, |header, bases| {
                let contig = std::str::from_utf8(header)?
                    .split_ascii_whitespace()
                    .next()
                    .context("empty genome header")?;
                ensure!(
                    seen.insert(contig.to_owned()),
                    "duplicate genome contig {contig}"
                );
                let genes = contigs.remove(contig).unwrap_or_default();
                let mut spans = Vec::with_capacity(genes.len());
                for (name, gene) in &genes {
                    ensure!(
                        gene.end <= bases.len(),
                        "gene {name} exceeds {contig} length"
                    );
                    let (root, exonic, intron) = registry.gene(name, gene.biotype.as_deref())?;
                    spans.push((gene.start, gene.end, name.as_str()));
                    let name = exons::header_value(name);
                    for (locus, exon_ids) in &gene.exons {
                        let start = (locus.start - 1).saturating_sub(flank);
                        let end = locus.end.saturating_add(flank).min(bases.len());
                        if exon_ids.is_empty() {
                            // Without a stable exon ID, retain distinct targets across assemblies.
                            let key = format!(
                                "{name}:ref{}:{}:{}-{}:{}",
                                reference + 1,
                                exons::header_value(contig),
                                locus.start,
                                locus.end,
                                locus.strand as char
                            );
                            let id = registry.feature(KindKey::Exon, key, Some(root), Some(exonic));
                            write_record(
                                &mut out,
                                id,
                                &bases[start..end],
                                locus.strand,
                                &mut reverse,
                            )?;
                        } else {
                            for exon in exon_ids {
                                let key = format!("{name}:{}", exons::header_value(exon));
                                let id =
                                    registry.feature(KindKey::Exon, key, Some(root), Some(exonic));
                                write_record(
                                    &mut out,
                                    id,
                                    &bases[start..end],
                                    locus.strand,
                                    &mut reverse,
                                )?;
                            }
                        }
                    }
                    // Introns are the gaps inside the gene span after unioning all isoform exons.
                    let mut position = gene.start - 1;
                    for locus in exons::merge_overlapping(gene.exons.keys().copied().collect()) {
                        write_record(
                            &mut out,
                            intron,
                            &bases[position..locus.start - 1],
                            gene.strand,
                            &mut reverse,
                        )?;
                        position = locus.end;
                    }
                    write_record(
                        &mut out,
                        intron,
                        &bases[position..gene.end],
                        gene.strand,
                        &mut reverse,
                    )?;
                }
                spans.sort_unstable();
                let mut end = 0;
                let mut left = None;
                for (start, stop, gene) in
                    spans
                        .into_iter()
                        .chain(std::iter::once((bases.len() + 1, bases.len(), "")))
                {
                    if start - 1 > end {
                        let name = format!(
                            "intergenic:{}:{}:{}",
                            exons::header_value(contig),
                            left.map_or_else(|| "@START".into(), exons::header_value),
                            if gene.is_empty() {
                                "@END".into()
                            } else {
                                exons::header_value(gene)
                            }
                        );
                        let id = registry.feature(KindKey::Intergenic, name, None, None);
                        let seq = &bases[end..start - 1];
                        write_record(&mut out, id, seq, b'+', &mut reverse)?;
                        if args.strand_specific {
                            write_record(&mut out, id, seq, b'-', &mut reverse)?;
                        }
                    }
                    if stop > end {
                        end = stop;
                        left = Some(gene);
                    }
                }
                if let Some(genes) = junctions.remove(contig) {
                    junctions::visit_contig(
                        &genes,
                        bases,
                        args.k,
                        &args.junctions,
                        &mut stats,
                        |gene, (donor, acceptor), strand, _, sequence| {
                            let (root, exonic, _) = registry.genes[gene];
                            let name = format!(
                                "{}:{}:{donor}:{acceptor}:{}",
                                exons::header_value(gene),
                                exons::header_value(contig),
                                strand as char
                            );
                            let id =
                                registry.feature(KindKey::Junction, name, Some(root), Some(exonic));
                            write_record(&mut out, id, sequence, b'+', &mut reverse)
                        },
                    )?;
                }
                Ok(())
            })?;
        }
        ensure!(
            contigs.is_empty(),
            "{}: {} annotated contigs missing from genome",
            gtf.display(),
            contigs.len()
        );
        eprintln!(
            "Loaded genome/annotation pair {}: {}",
            reference + 1,
            gtf.display()
        );
    }
    out.flush()?;
    Ok((
        Catalog {
            items: registry.items,
            exon_flank: flank,
            references: 1 + args.reference_pair.len() / 2,
        },
        stats,
    ))
}
