# filter_variants germline-mitochondria CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Input VCF from GATK `Mutect2` in mitochondria mode. | Path to an existing VCF file |
| **--bam-input** | Input BAM from GATK `Mutect2` `--bamout`. | Path to an existing BAM file |
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `Mutect2`. | Path to an existing FASTA file (can be gzipped) |
| --config | Path to a configuration JSON file. This subcommand selects the germline mitochondria configuration. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| --skip-variants-vcf | VCF file containing variants not counted by `--max-variants-per-read` and `--max-variants-per-read-normalized`. | Path to an existing VCF file |

All input VCFs must be coordinate-sorted, bgzip-compressed, and indexed.
All input BAMs must be coordinate-sorted, indexed, and contain sequence and quality strings.
When multiple BAMs are given, they must be from the same sample, and duplicate alignments across BAMs are counted once.

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-dir | Path to the output directory. | Path to a directory [default: `.` (the current working directory)] |
| --vcf-output | VCF output location, relative to output directory. | File name ending in `.vcf` or `.vcf.gz` [default: `output.vcf.gz`] |
| --output-metrics | Summary metrics TSV location, relative to the output directory. | File name [default: `metrics/metrics.tsv`] |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts filtering to 0-based target regions. Variants outside the regions remain in the output with a `FAIL` FILTER status. Empty files are treated as absent with a warning. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --blocklist-bed | Specifies 0-based, half-open regions whose variant starts are tagged `blocklist`. Empty files are treated as absent with a warning. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Read filtering options

| Parameter | Description | Value(s) | Default |
|:---|:---|:---|:---|
| --decode-yc | Decode base types for duplex consensus reads using `YC` tags. Option `none`: do not find and decode YC tags; base types are inferred from base quality. Option `consensus`: decode YC tags to infer base types for consensus reads. Option `split`: decode YC tags to split each consensus read into two constituent reads (R1, R2) before feature extraction. | One of {`none`, `consensus`, `split`} | `consensus` |
| --duplex-lowbq | Include or exclude `duplex_lowbq` in `duplex_dp` and `duplex_af` feature calculations. | One of {`include`, `exclude`} | `exclude` |
| --min-base-type | Minimum base type in duplex reads for variant support. | One of {`discordant`, `simplex`, `concordant`} | `concordant` |
| --sequencing-protocol | The sequencing protocol used to generate the input data. Option `simplex`: raw simplex sequencing data. Option `duplex`: duplex data, e.g. SBX-Duplex (SBX-D). Option `duplex-simplex`: hybrid duplex and simplex data, e.g. SBX-Duplex (SBX-D) and SBX-Simplex (SBX-S). Option `umi`: UMI consensus data. | One of {`simplex`, `duplex`, `duplex-simplex`, `umi`} | `duplex` |
| --min-mapq | Minimum mapping quality. Read alignments supporting the variant with a mapping quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `1` |
| --min-bq | Minimum base quality. Read alignments supporting the variant with a base quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `0` |
| --min-dist | Minimum distance of variant from fragment end. If the variant is less than this number of bases from the end of a read's alignment, the alignment is not counted as variant supporting. | Integer >= 0 | `5` |
| --min-family-size | Minimum cluster size. Set this value to 2 if using Roche SBX-Duplex (SBX-D) sequencing data. | Integer >= 0 | `1` |
| --filter-homopolymer | Skip variant adjacent to homopolymer that spans beyond the alignment's end position. | One of {`none`, `alignment-end`} | `none` |
| --min-homopolymer-length | Minimum length of homopolymer in reference. Only has an effect when `--filter-homopolymer alignment-end` is set. Only runs of identical bases greater or equal to this value are considered homopolymers. | Integer >= 0 | `0` |
| --max-variants-per-read | Maximum number of variants allowed per read. A value of 0 means no maximum. When greater than 0, read alignments containing more than this many variants are skipped. | Integer >= 0 | `0` |
| --max-variants-per-read-normalized | Maximum number of variants allowed per read, normalized by alignment length (match, mismatch, and insertion only). A value of 0 means no maximum. When greater than 0, read alignments exceeding this normalized count are skipped. | Float >= 0 | `0` |

### Filtering threshold options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --min-af | Minimum allele frequency threshold for a variant to pass. Variants below this threshold are tagged `low_af`. | Float [0.0, 1.0] inclusive [default: `0.015`] |
| --min-dp | Minimum depth threshold for a variant to pass. Variants below this threshold are tagged `low_dp`. | Integer >= 0 [default: `400`] |
| --min-hom-alt-af | Minimum allele frequency at or above which a variant is genotyped as homozygous ALT (`1/1`). Variants below this threshold are genotyped as heterozygous (`0/1`). | Float [0.0, 1.0] inclusive [default: `0.95`] |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads to use (`0` = available hardware threads). | Integer >= 0 [default: `1`] |
| --max-bam-region-size-per-thread | Maximum BAM region size per thread during feature extraction (inclusive). | Integer > 0 [default: `16384`] |
| --max-vcf-region-size-per-thread | Maximum VCF region size per thread during variant filtering (inclusive). | Integer > 0 [default: `64000`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
