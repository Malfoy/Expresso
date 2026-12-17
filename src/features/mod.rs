mod coverage;
mod matrix;
mod reference;

use crate::index::Exon;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};

pub use coverage::{stat, write_coverage};
pub use matrix::MatrixNormalization;
pub(crate) use matrix::{MatrixSamples, write_column, write_matrices};
pub use reference::prepare;

#[derive(Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Kind {
    GeneTotal,
    GeneExonic,
    Exon,
    Intron,
    Intergenic,
    Junction,
}

#[derive(Serialize, Deserialize)]
pub struct Feature {
    pub name: String,
    pub kind: Kind,
    /// Zero-based index of the gene's total bin. Intergenic regions have no gene.
    pub gene: Option<usize>,
    /// Zero-based index of the gene's exonic fallback bin, where applicable.
    pub exonic: Option<usize>,
    pub biotype: Option<String>,
}

#[derive(Serialize, Deserialize)]
pub struct Catalog {
    pub items: Vec<Feature>,
    pub exon_flank: usize,
    pub references: usize,
}

impl Catalog {
    pub fn validate(&self, len: usize) -> Result<()> {
        ensure!(
            self.items.len() == len,
            "genomic feature catalog and index disagree"
        );
        for item in &self.items {
            let gene = item.gene.and_then(|id| self.items.get(id));
            let exonic = item.exonic.and_then(|id| self.items.get(id));
            match item.kind {
                Kind::GeneTotal | Kind::Intergenic => {
                    ensure!(
                        item.gene.is_none() && item.exonic.is_none(),
                        "invalid genomic feature root"
                    );
                }
                Kind::Intron => {
                    ensure!(
                        gene.is_some_and(|g| g.kind == Kind::GeneTotal) && item.exonic.is_none(),
                        "invalid intronic feature"
                    );
                }
                Kind::Exon | Kind::Junction | Kind::GeneExonic => {
                    ensure!(
                        gene.is_some_and(|g| g.kind == Kind::GeneTotal)
                            && exonic
                                .is_some_and(|g| g.kind == Kind::GeneExonic && g.gene == item.gene),
                        "invalid exonic feature"
                    );
                }
            }
        }
        Ok(())
    }

    pub fn parents(&self) -> Vec<(u32, u32)> {
        self.items
            .iter()
            .enumerate()
            .map(|(i, feature)| {
                let root = feature.gene.unwrap_or(i) + 1;
                let exonic = feature.exonic.map_or(0, |id| id + 1);
                (root as u32, exonic as u32)
            })
            .collect()
    }

    pub fn gene_targets(&self, targets: &[Exon]) -> Result<Vec<Exon>> {
        let mut genes = targets
            .iter()
            .zip(&self.items)
            .map(|(target, item)| {
                if item.kind == Kind::GeneExonic {
                    Exon {
                        name: self.items[item.gene.unwrap()].name.clone(),
                        length: 0,
                        unique_kmers: target.unique_kmers,
                        kmer_length: Some(0),
                    }
                } else {
                    Exon {
                        name: String::new(),
                        length: 0,
                        unique_kmers: 0,
                        kmer_length: None,
                    }
                }
            })
            .collect::<Vec<_>>();
        for (target, item) in targets.iter().zip(&self.items) {
            if matches!(item.kind, Kind::Exon | Kind::Junction) {
                let gene = &mut genes[item.exonic.unwrap()];
                gene.length = gene
                    .length
                    .checked_add(target.length)
                    .context("gene length overflow")?;
                gene.unique_kmers = gene
                    .unique_kmers
                    .checked_add(target.unique_kmers)
                    .context("gene marker count overflow")?;
                let length = gene.kmer_length.unwrap();
                gene.kmer_length = Some(
                    length
                        .checked_add(target.kmer_length.unwrap_or(0))
                        .context("gene k-mer length overflow")?,
                );
            }
        }
        Ok(genes
            .into_iter()
            .zip(&self.items)
            .filter_map(|(gene, item)| (item.kind == Kind::GeneExonic).then_some(gene))
            .collect())
    }

    /// Keep each raw count in its bin and fill the two gene rollups.
    pub fn aggregate(&self, values: &mut [u64]) -> Result<Vec<u64>> {
        for (id, item) in self.items.iter().enumerate() {
            if matches!(item.kind, Kind::Exon | Kind::Junction) {
                let exonic = item.exonic.unwrap();
                values[exonic] = values[exonic]
                    .checked_add(values[id])
                    .context("exonic gene count overflow")?;
            }
        }
        let mut exonic_counts = Vec::new();
        for (id, item) in self.items.iter().enumerate() {
            if matches!(item.kind, Kind::GeneExonic | Kind::Intron) {
                let gene = item.gene.unwrap();
                values[gene] = values[gene]
                    .checked_add(values[id])
                    .context("gene count overflow")?;
            }
            if item.kind == Kind::GeneExonic {
                exonic_counts.push(values[id]);
            }
        }
        Ok(exonic_counts)
    }
}
