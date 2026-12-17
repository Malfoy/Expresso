# Command-line recipes

[README](../README.md) · [Viewer guide](VIEWER.md) · [Isoforms](ISOFORMS.md)

Run commands from the repository root after installing EXPRESSO.
Use new output directory names for each analysis.

## Choose an input workflow

| Reference | Build options |
|---|---|
| Exon FASTA | `--exons exons.fa.gz` |
| Exons from annotation | `--level exon --gtf annotation.gtf.gz --genome genome.fa.gz` |
| Genes from annotation | `--level gene --gtf annotation.gtf.gz --genome genome.fa.gz` |
| Gene FASTA | `--level gene --genes genes.fa.gz` |
| Isoform features | `--isoforms --gtf annotation.gtf.gz --genome genome.fa.gz` |

Choose the genome assembly matching the annotation and use the same contig names.
`--k 31` is the default; the included toy examples use `--k 7`.

## Build once, quantify several collections

```bash
expresso build --exons exons.fa.gz --index exon-index \
  --k 31 --threads 16 --memory-gb 8

expresso quantify --index exon-index --fof batch-1.tsv \
  --output batch-1-results --threads 16 --jobs 4 --viewer-index

expresso quantify --index exon-index --fof batch-2.tsv \
  --output batch-2-results --threads 16 --jobs 4 --viewer-index
```

Inspect the reference and k-mer counts:

```bash
expresso inspect --index exon-index
```

## Make a dataset list

### Paths only

```bash
cat > reads.txt <<'LIST'
/data/sample_A.fastq.gz
/data/sample_B.fastq.xz
/data/sample_C.fasta.zstd
LIST

expresso quantify --index exon-index --fof reads.txt \
  --output read-results --mode reads --threads 16 --jobs 4
```

Names are generated from each path, for example `000001_sample_A`.
Relative paths resolve from the list's directory. Blank lines and `#` comments
are accepted.

### Named samples and mixed input types

`printf` writes the actual tab separators:

```bash
printf '%s\t%s\t%s\n' \
  sample_A /data/sample_A.fastq.gz reads \
  sample_B /data/sample_B.fasta.xz reads \
  sample_C /data/sample_C.fa.zstd unitigs > mixed.tsv

expresso quantify --index exon-index --fof mixed.tsv \
  --output mixed-results --threads 16 --jobs 4 --viewer-index
```

Names can contain letters, digits, `_`, `-`, and `.`.
A mode in the list overrides `--mode` for that sample.

## Quantify Logan or GGCAT unitigs

```bash
cat > unitigs.txt <<'LIST'
/data/sample_A.u.fa.zstd
/data/sample_B.u.fa.zstd
LIST

expresso quantify --index exon-index --fof unitigs.txt \
  --output unitig-results --mode unitigs \
  --threads 16 --jobs 4 --viewer-index
```

| Mode | Contribution of each matching k-mer occurrence |
|---|---|
| `reads` | 1 |
| `unitigs` | Header abundance |
| `auto` | Header abundance when present, otherwise 1 |

Supported abundance tags include `ka:f:`, `km:f:`, `ka:i:`, `km:i:`, and `KC:i:`.
For `KC:i:` unitigs assembled at a different k, add `--unitig-k`, for example:

```bash
expresso quantify --index exon-index --fof unitigs.txt \
  --output unitig-k63-results --mode unitigs --unitig-k 63 --threads 16
```

[Weight calculation and counting rules](IMPLEMENTATION.md#counting-rules).

## Extract an exon FASTA

```bash
expresso extract-exons --gtf annotation.gtf.gz --genome genome.fa.gz \
  --output exons.fa
```

For multiple genome FASTAs, repeat `--genome`:

```bash
expresso extract-exons --gtf annotation.gtf.gz \
  --genome chr1.fa.gz --genome chr2.fa.gz \
  --output exons.fa.zst --compression zstd
```

The FASTA has one header and one sequence line per exon.
You can also pass the GTF/genome directly to `build` or `run`.

## Build a gene reference

```bash
expresso build --level gene \
  --gtf annotation.gtf.gz --genome genome.fa.gz \
  --index gene-index --k 31 --threads 16
```

Genes use annotation `gene_id` values. Overlapping exon intervals within each
gene are merged. The index retains `reference-genes.fa` and its gene table.

For supplied gene FASTA, use one record per contiguous sequence; records sharing
the same first header token are grouped into one gene:

```bash
expresso build --level gene --genes genes.fa.gz \
  --index gene-fasta-index --k 31 --threads 16
```

[Add junctions](../README.md#include-exon-junctions-in-gene-quantification).

## Count reads in transcript orientation

Build a strand-specific exon or gene index when reads are oriented 5′ to 3′
in the same sense as the annotated transcript.

```bash
expresso build --level gene --strand-specific \
  --gtf annotation.gtf.gz --genome genome.fa.gz \
  --index stranded-gene-index --k 31 --threads 16

expresso quantify --index stranded-gene-index --fof sense-reads.tsv \
  --mode reads --output stranded-results --threads 16 --jobs 4 --viewer-index
```

`quantify` reads the strand setting from the index. `run` accepts `--strand-specific`
as well. EXPRESSO uses input sequence orientations as supplied. For antisense
reads, reverse-complement them before quantification. For paired-end libraries,
orient each mate according to the library protocol. Use unitigs in this mode
when their orientation represents the original transcript strand.

Reverse complements get separate target assignments. If the same oriented
k-mer occurs in multiple targets, it is excluded. The owner table uses two
slots per SSHash key. `inspect` reports canonical dictionary size in
`indexed_kmers`, observed orientations in `oriented_kmers`, and shared
oriented k-mers in `duplicate_kmers`. Isoform inference uses the canonical mode.

## Count genes, exons, and genomic regions together

```bash
expresso build --genomic-features \
  --gtf annotation.gtf.gz --genome genome.fa.gz \
  --reference-pair alternate.gtf.gz alternate.fa.gz \
  --junctions annotated --junction-min-anchor 5 --exon-flank 5 \
  --index feature-index --k 31 --threads 16

expresso quantify --index feature-index --fof datasets.tsv \
  --output feature-results --matrix-normalization fraction \
  --by-gene-type --threads 16 --jobs 4

expresso stat --index feature-index --output exon-coverage.csv
```

Repeat `--reference-pair GTF GENOME` for additional assemblies. Genes and
exons match by exact `gene_id` and `exon_id`, including version suffixes.
Exons without IDs get separate coordinate-based targets for each reference.
Junctions match by gene, contig, donor, acceptor and strand.

Each matrix under `feature-results/matrices/` has one column per sample.

| Matrix | Rows and counts |
|---|---|
| `genes` | One row per gene with exonic and junction counts |
| `genes-with-introns` | One row per gene with all assigned counts, including introns |
| `exons` | One row per exon with its specific counts |
| `introns` | One row per gene with counts specific to its intronic sequence |
| `intergenic` | One row per gap outside the union of gene spans, named by contig and neighboring genes |
| `junctions` | One row per junction when `--junctions annotated` or `all` is used |
| `gene-types/` | Separate gene matrices when `--by-gene-type` is used |

Intronic sequence comes from the gaps left after combining all exons within a
gene span. An occurrence shared by multiple targets can contribute once to their
common gene. Occurrences shared by different genes or distinct intergenic regions
are excluded. Exonic and intronic ambiguity within a gene contributes only to
the total that includes introns. The existing per-sample vectors, global sum,
and optional viewer index use the exonic gene counts.

`--matrix-normalization raw` preserves the weighted abundance, including
fractional unitig weights. `fraction` divides by the weighted total of all
valid input k-mer positions, including unassigned positions. `cpm` scales
that fraction by one million. Matrix files follow `--compression`.

The exon flank adds up to five contiguous genomic windows at each end
of each exon by default. Set `--exon-flank 0` for exon sequence alone.
Junction windows require at least five bases on each side by default.
Set `--junction-min-anchor 1` for the previous one-base rule.

`stat` reports distributions of the percentages of undefined and shared
k-mer windows in each exon. The optional CSV includes each exon, the number
of windows in its indexed sequences, and how many can be counted for that exon.
Undefined windows contain a non-ACGT base. Shared windows match multiple
targets and cannot be assigned to that exon. The table also reports repeated
positions within each exon sequence, including repeats that remain usable.
Exons shorter than k after applying the configured flank have no percentage.

## Choose output precision and compression

```bash
# More compact quantized counts.
expresso quantify --index exon-index --fof reads.txt \
  --output compact-results --bits 8 --compression zstd

# Higher precision.
expresso quantify --index exon-index --fof reads.txt \
  --output precise-results --bits 16 --compression zstd

# Exact counts written directly as CSV.
expresso quantify --index exon-index --fof reads.txt \
  --output exact-csv-results --format csv --compression gz
```

| Option | Choices | Default |
|---|---|---|
| `--bits` | 2–16 | 8 |
| `--compression` | `zstd`, `gz`, `xz`, `none` | `zstd` |
| `--format` | `compact`, `csv` | `compact` |

Exporting a compact result decodes the stored quantized counts.
Choose exact CSV output during quantification to retain exact integer counts.

## Add statistics or continue past failed datasets

Add mean, median, min, max, and detected-dataset counts:

```bash
expresso quantify --index exon-index --fof reads.txt \
  --output statistics-results --stats --threads 16 --jobs 4
```

Record input errors and continue with successful samples:

```bash
expresso quantify --index exon-index --fof reads.txt \
  --output tolerant-results --keep-going --threads 16 --jobs 4
```

Use either `--stats` or `--keep-going` in a run. The manifest records failures;
failed datasets contribute no partial counts to the global sum.

## Export target and dataset lists

The commands here use the demo built in the [README](../README.md#run-your-first-analysis).

```bash
printf '%s\n' GENE_A GENE_B > selected-genes.txt
printf '%s\n' sample_A1 sample_B1 > selected-datasets.txt

expresso export --input viewer-demo-results --output list-selection \
  --target-list selected-genes.txt --dataset-list selected-datasets.txt \
  --min-value 100 --max-value 10000 --compression zstd
```

| Selection | Options |
|---|---|
| Target names | Repeat `--target NAME`; aliases: `--exon`, `--gene` |
| Target name list | `--target-list FILE` |
| Original numeric target IDs | Repeat `--target-id ID` |
| Dataset names | Repeat `--dataset NAME` |
| Dataset name list | `--dataset-list FILE` |
| Inclusive count range | `--min-value N --max-value N` |
| Global vector only | `--global-only` |

Lists contain one exact name per line. Repeated flags and lists are combined.
Target/value filters automatically include IDs and names in the CSV.
Value filters apply separately to each dataset's raw decoded counts.

### Export directly from the viewer file

```bash
expresso export --input examples/viewer/toy.eai --output packed-selection \
  --dataset sample_A1 --gene GENE_A --compression none
```

### Normalize exported values

```bash
expresso export --input viewer-demo-results --output length-adjusted \
  --dataset sample_A1 --normalization length-cpm \
  --with-names --compression none
```

`cpm` adjusts for full dataset k-mer abundance; `coverage` adjusts for target
length in k-mers; `length-cpm` does both. [Formulas](IMPLEMENTATION.md#normalization).

## Command help

```bash
expresso extract-exons --help
expresso build --help
expresso quantify --help
expresso pack --help
expresso view --help
expresso export --help
expresso infer-isoforms --help
```
