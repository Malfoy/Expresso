use super::{Catalog, Kind};
use crate::{
    input::Dataset,
    output::{self, Compression},
};
use anyhow::{Context, Result, ensure};
use serde::{Serialize, Serializer};
use serde_json::Value;
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::Path,
};

#[derive(Clone, Copy, Default, PartialEq, Eq, clap::ValueEnum, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum MatrixNormalization {
    #[default]
    Raw,
    Fraction,
    Cpm,
}

const COLUMN_BLOCK_ROWS: usize = 8192;

struct MatrixValue<'a> {
    count: u64,
    sample: &'a Sample<'a>,
    normalization: MatrixNormalization,
}

impl Serialize for MatrixValue<'_> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self.normalization {
            MatrixNormalization::Raw => {
                if self.count.is_multiple_of(self.sample.scale) {
                    serializer.serialize_u64(self.count / self.sample.scale)
                } else {
                    let scaled = format!(
                        "{}.{:06}",
                        self.count / self.sample.scale,
                        self.count % self.sample.scale
                    );
                    serializer.serialize_str(scaled.trim_end_matches('0'))
                }
            }
            normalization => {
                let factor = if normalization == MatrixNormalization::Cpm {
                    1e6
                } else {
                    1.0
                };
                let rate = if self.sample.total == 0 {
                    0.0
                } else {
                    self.count as f64 / self.sample.total as f64 * factor
                };
                serializer.serialize_f64(rate)
            }
        }
    }
}

pub fn write_column(root: &Path, id: usize, values: &[u64]) -> Result<()> {
    let mut file = BufWriter::with_capacity(
        256 << 10,
        File::create(root.join(format!("matrix-{id}.bin")))?,
    );
    let blocks = values.len().div_ceil(COLUMN_BLOCK_ROWS);
    let mut offsets = vec![0u64; blocks + 1];
    let mut offset = (offsets.len() * 8) as u64;
    file.seek(SeekFrom::Start(offset))?;
    let mut compressor = zstd::bulk::Compressor::new(1)?;
    let mut raw = Vec::with_capacity(COLUMN_BLOCK_ROWS * 8);
    let mut compressed = vec![0; zstd::zstd_safe::compress_bound(COLUMN_BLOCK_ROWS * 8)];
    for (i, block) in values.chunks(COLUMN_BLOCK_ROWS).enumerate() {
        offsets[i] = offset;
        if block.iter().all(|&count| count == 0) {
            continue;
        }
        raw.clear();
        for value in block {
            raw.extend_from_slice(&value.to_le_bytes());
        }
        let length = compressor.compress_to_buffer(&raw, &mut compressed[..])?;
        file.write_all(&compressed[..length])?;
        offset += length as u64;
    }
    offsets[blocks] = offset;
    file.seek(SeekFrom::Start(0))?;
    for offset in offsets {
        file.write_all(&offset.to_le_bytes())?;
    }
    file.flush()?;
    Ok(())
}

struct ColumnReader {
    file: BufReader<File>,
    decompressor: zstd::bulk::Decompressor<'static>,
    compressed: Vec<u8>,
    raw: Vec<u8>,
    loaded_block: Option<usize>,
}

impl ColumnReader {
    fn new(path: &Path) -> Result<Self> {
        Ok(Self {
            file: BufReader::new(File::open(path)?),
            decompressor: zstd::bulk::Decompressor::new()?,
            compressed: Vec::new(),
            raw: vec![0; COLUMN_BLOCK_ROWS * 8],
            loaded_block: None,
        })
    }

    fn count(&mut self, row: usize, total_rows: usize) -> Result<u64> {
        let block = row / COLUMN_BLOCK_ROWS;
        if self.loaded_block != Some(block) {
            self.file.seek(SeekFrom::Start(block as u64 * 8))?;
            let mut offsets = [0; 16];
            self.file.read_exact(&mut offsets)?;
            let start = u64::from_le_bytes(offsets[..8].try_into().unwrap());
            let end = u64::from_le_bytes(offsets[8..].try_into().unwrap());
            let expected = (total_rows - block * COLUMN_BLOCK_ROWS).min(COLUMN_BLOCK_ROWS) * 8;
            if start == end {
                self.raw[..expected].fill(0);
            } else {
                let compressed_len = end
                    .checked_sub(start)
                    .context("invalid matrix column offsets")?;
                ensure!(
                    compressed_len <= zstd::zstd_safe::compress_bound(expected) as u64,
                    "invalid matrix column block size"
                );
                self.compressed.resize(compressed_len as usize, 0);
                self.file.seek(SeekFrom::Start(start))?;
                self.file.read_exact(&mut self.compressed)?;
                let actual = self
                    .decompressor
                    .decompress_to_buffer(&self.compressed, &mut self.raw[..expected])?;
                ensure!(actual == expected, "wrong decoded matrix column block size");
            }
            self.loaded_block = Some(block);
        }
        let offset = (row % COLUMN_BLOCK_ROWS) * 8;
        Ok(u64::from_le_bytes(
            self.raw[offset..offset + 8].try_into().unwrap(),
        ))
    }
}

struct Sample<'a> {
    id: usize,
    name: &'a str,
    scale: u64,
    total: u128,
}

pub struct MatrixSamples<'a> {
    samples: Vec<Sample<'a>>,
}

impl<'a> MatrixSamples<'a> {
    pub fn from_manifest(datasets: &'a [Dataset], manifest: &[Value]) -> Result<Self> {
        let mut samples = Vec::new();
        for (id, (dataset, entry)) in datasets.iter().zip(manifest).enumerate() {
            if entry.is_null() {
                continue;
            }
            let total = entry["total_kmers"]["numerator"]
                .as_str()
                .context("missing weighted k-mer total for matrix normalization")?
                .parse()?;
            samples.push(Sample {
                id,
                name: &dataset.name,
                scale: dataset.mode.scale(),
                total,
            });
        }
        Ok(Self { samples })
    }
}

fn write_matrix(
    path: &Path,
    rows: &[usize],
    catalog: &Catalog,
    scratch: &Path,
    samples: &[Sample<'_>],
    normalization: MatrixNormalization,
    compression: Compression,
) -> Result<()> {
    output::csv(path, compression, |csv| {
        csv.write_record(
            ["target_id", "target_name", "gene_id", "gene_type"]
                .into_iter()
                .chain(samples.iter().map(|s| s.name)),
        )?;
        let block_rows = ((32 << 20) / (8 * samples.len())).clamp(1, 8192);
        // Transpose one bounded slice at a time, keeping a single sample file open.
        for block in rows.chunks(block_rows) {
            let mut cells = vec![0u64; block.len() * samples.len()];
            for (column, sample) in samples.iter().enumerate() {
                let mut reader =
                    ColumnReader::new(&scratch.join(format!("matrix-{}.bin", sample.id)))?;
                for (offset, &id) in block.iter().enumerate() {
                    cells[offset * samples.len() + column] =
                        reader.count(id, catalog.items.len())?;
                }
            }
            for (i, &id) in block.iter().enumerate() {
                let feature = &catalog.items[id];
                let name = if feature.kind == Kind::GeneExonic {
                    &catalog.items[feature.gene.unwrap()].name
                } else {
                    &feature.name
                };
                let gene = if feature.kind == Kind::GeneTotal {
                    Some(feature)
                } else {
                    feature.gene.map(|id| &catalog.items[id])
                };
                let gene_id = gene.map(|g| g.name.as_str());
                let biotype = gene.and_then(|g| g.biotype.as_deref());
                let row = &cells[i * samples.len()..(i + 1) * samples.len()];
                csv.serialize((
                    if feature.kind == Kind::GeneExonic {
                        feature.gene.unwrap() + 1
                    } else {
                        id + 1
                    },
                    name,
                    gene_id,
                    biotype,
                    row.iter()
                        .zip(samples)
                        .map(|(&count, sample)| MatrixValue {
                            count,
                            sample,
                            normalization,
                        })
                        .collect::<Vec<_>>(),
                ))?;
            }
        }
        Ok(())
    })
}

pub fn write_matrices(
    root: &Path,
    scratch: &Path,
    catalog: &Catalog,
    columns: &MatrixSamples<'_>,
    options: &crate::QueryOptions,
    junctions: bool,
) -> Result<Vec<String>> {
    let normalization = options.matrix_normalization.unwrap_or_default();
    let compression = options.compression;
    let by_gene_type = options.by_gene_type;
    let dir = root.join("matrices");
    fs::create_dir(&dir)?;
    ensure!(
        !columns.samples.is_empty(),
        "no successful samples to write"
    );
    let mut groups = BTreeMap::<String, Vec<usize>>::new();
    for label in [
        "genes",
        "genes-with-introns",
        "exons",
        "introns",
        "intergenic",
    ] {
        groups.insert(label.to_owned(), Vec::new());
    }
    if junctions {
        groups.insert("junctions".to_owned(), Vec::new());
    }
    if by_gene_type {
        fs::create_dir(dir.join("gene-types"))?;
    }
    for (id, item) in catalog.items.iter().enumerate() {
        let label = match item.kind {
            Kind::GeneExonic => "genes",
            Kind::GeneTotal => "genes-with-introns",
            Kind::Exon => "exons",
            Kind::Intron => "introns",
            Kind::Intergenic => "intergenic",
            Kind::Junction => "junctions",
        };
        groups.entry(label.to_owned()).or_default().push(id);
        if by_gene_type && item.kind == Kind::GeneExonic {
            let biotype = catalog.items[item.gene.unwrap()].biotype.as_deref();
            let biotype = biotype.map_or_else(|| "@unknown".into(), crate::exons::header_value);
            groups
                .entry(format!("gene-types/{biotype}"))
                .or_default()
                .push(id);
        }
    }
    let mut paths = Vec::new();
    for (label, rows) in groups {
        let relative = format!("matrices/{label}{}", compression.suffix());
        write_matrix(
            &root.join(&relative),
            &rows,
            catalog,
            scratch,
            &columns.samples,
            normalization,
            compression,
        )?;
        paths.push(relative);
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scratch_columns_preserve_zero_blocks_and_full_width_counts() {
        let temp = tempfile::tempdir().unwrap();
        let mut values = vec![0; COLUMN_BLOCK_ROWS * 2 + 1];
        values[0] = 123;
        values[COLUMN_BLOCK_ROWS - 1] = 1 << 53;
        values[COLUMN_BLOCK_ROWS * 2] = u64::MAX;
        write_column(temp.path(), 0, &values).unwrap();
        let mut reader = ColumnReader::new(&temp.path().join("matrix-0.bin")).unwrap();
        for id in [
            0,
            COLUMN_BLOCK_ROWS - 1,
            COLUMN_BLOCK_ROWS,
            values.len() - 1,
            0,
        ] {
            assert_eq!(reader.count(id, values.len()).unwrap(), values[id]);
        }
    }

    #[test]
    fn scratch_columns_reject_bad_offsets_dimensions_and_truncated_blocks() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("matrix-0.bin");
        write_column(temp.path(), 0, &[1, 2]).unwrap();
        let original = fs::read(&path).unwrap();
        let mut backwards = original.clone();
        backwards[..8].copy_from_slice(&u64::MAX.to_le_bytes());
        let mut oversized = original.clone();
        oversized[8..16].copy_from_slice(&u64::MAX.to_le_bytes());
        for (bytes, rows, message) in [
            (backwards.as_slice(), 2, "invalid matrix column offsets"),
            (oversized.as_slice(), 2, "invalid matrix column block size"),
            (
                &original[..original.len() - 1],
                2,
                "failed to fill whole buffer",
            ),
            (
                original.as_slice(),
                3,
                "wrong decoded matrix column block size",
            ),
        ] {
            fs::write(&path, bytes).unwrap();
            let mut reader = ColumnReader::new(&path).unwrap();
            assert!(
                reader
                    .count(0, rows)
                    .unwrap_err()
                    .to_string()
                    .contains(message)
            );
        }
    }
}
