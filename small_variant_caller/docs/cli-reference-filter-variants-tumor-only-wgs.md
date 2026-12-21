# filter_variants tumor-only-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Input VCF from GATK `Mutect2` for the tumor sample only. | Path to an existing VCF file |
| **--bam-input** | Input BAM from GATK `Mutect2` `--bamout` for the tumor sample only. | Path to an existing BAM file |
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `Mutect2`. | Path to an existing FASTA file (can be gzipped) |
| --config | Path to a configuration JSON file. This subcommand selects the tumor-only WGS configuration. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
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
| --output-shap-value-tsv | Path to the SHAP value output TSV file, relative to the output directory. Intended to be applied to target regions due to slow runtime. Needs `--target-regions`. See [SHAP value TSV column definition](file-formats.md#shap-value-tsv-column-definition). | File name ending in `.tsv` |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts filtering to 0-based target regions. Variants outside the regions remain in the output with a `FAIL` FILTER status. Empty files are treated as absent with a warning. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --interest-regions | Defines 0-based regions of interest. You can ignore the warning message `VCF feature 'at_interest' is specified, but there are no Interest regions!` when using the pre-trained models because they were not trained with interest regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Read filtering options

| Parameter | Description | Value(s) | Default |
|:---|:---|:---|:---|
| --decode-yc | Decode base types for duplex consensus reads using `YC` tags. Option `none`: do not find and decode YC tags; base types are inferred from base quality. Option `consensus`: decode YC tags to infer base types for consensus reads. Option `split`: decode YC tags to split each consensus read into two constituent reads (R1, R2) before feature extraction. | One of {`none`, `consensus`, `split`} | `consensus` |
| --duplex-lowbq | Include or exclude `duplex_lowbq` in `duplex_dp` and `duplex_af` feature calculations. | One of {`include`, `exclude`} | `include` |
| --min-base-type | Minimum base type in duplex reads for variant support. | One of {`discordant`, `simplex`, `concordant`} | `concordant` |
| --sequencing-protocol | The sequencing protocol used to generate the input data. Option `simplex`: raw simplex sequencing data. Option `duplex`: duplex data, e.g. SBX-Duplex (SBX-D). Option `duplex-simplex`: hybrid duplex and simplex data, e.g. SBX-Duplex (SBX-D) and SBX-Simplex (SBX-S). Option `umi`: UMI consensus data. | One of {`simplex`, `duplex`, `duplex-simplex`, `umi`} | `duplex` |
| --min-mapq | Minimum mapping quality. Read alignments supporting the variant with a mapping quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `1` |
| --min-bq | Minimum base quality. Read alignments supporting the variant with a base quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `23` |
| --min-dist | Minimum distance of variant from fragment end. If the variant is less than this number of bases from the end of a read's alignment, the alignment is not counted as variant supporting. | Integer >= 0 | `2` |
| --min-family-size | Minimum cluster size. Set this value to 2 if using Roche SBX-Duplex (SBX-D) sequencing data. | Integer >= 0 | `2` |
| --filter-homopolymer | Skip variant adjacent to homopolymer that spans beyond the alignment's end position. | One of {`none`, `alignment-end`} | `none` |
| --min-homopolymer-length | Minimum length of homopolymer in reference. Only has an effect when `--filter-homopolymer alignment-end` is set. Only runs of identical bases greater or equal to this value are considered homopolymers. | Integer >= 0 | `7` |
| --max-variants-per-read | Maximum number of variants allowed per read. A value of 0 means no maximum. When greater than 0, read alignments containing more than this many variants are skipped. | Integer >= 0 | `0` |
| --max-variants-per-read-normalized | Maximum number of variants allowed per read, normalized by alignment length (match, mismatch, and insertion only). A value of 0 means no maximum. When greater than 0, read alignments exceeding this normalized count are skipped. | Float >= 0 | `0` |

### Sample metadata options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --sd-chr-name | Name of an autosomal chromosome used for sex determination. | Chromosome name [default: `chr1`] |
| --par-bed-x | 0-based BED file defining chromosome X pseudoautosomal regions. | Existing BED file |
| --par-bed-y | 0-based BED file defining chromosome Y pseudoautosomal regions. | Existing BED file |

### Model selection options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--pop-af-vcf** | Path to a VCF containing population allele frequency in the *AF* INFO field. These values are used by the ML model. Required when using a pre-trained tumor-only model. | Path to an existing VCF file |
| **--pon-vcf** | Indexed Panel of Normals VCF used for tumor-only filtering. | Path to an existing indexed VCF file |
| --catalog-vcf | Path to an indexed catalog VCF used to annotate the binary `in_catalog` VCF feature. | Path to an existing indexed VCF file |
| --aligner | Aligner used for BAM alignment. Set to `bwa` to auto-select the model from the inferred or explicit sample type. Set to `custom` and provide `--model` for a custom-trained model. | One of {`custom`, `bwa`} [default: `bwa` when `--model` is omitted; `custom` with explicit `--model`] |
| --sample-type | Sample preparation type for model selection. `auto-detect` infers the sample type from the input VCF. Explicit `ffpe` or `cell-line` bypasses inference. The option is ignored when `--model` is provided. | One of {`auto-detect`, `ffpe`, `cell-line`} [default: `auto-detect`] |
| --sample-type-max-af | Maximum allele frequency for SNV error observations used by sample-type auto-detection. | Fraction [default: `0.10`] |
| --sample-type-max-ffpe-phred | Maximum VCF phred classified as FFPE by sample-type auto-detection. Values above this threshold are classified as cell-line. | Non-negative float [default: `42.5`] |
| --model | Path to an input model file. Supports gzip- or zstd-compressed files with extension `.gz` or `.zst`. When omitted, the BWA model is auto-selected from the inferred or explicit sample type. | Path to an existing model file |
| --normalize-features | Normalize feature values. Use this parameter only when input models were trained with this parameter in `train_model`. Option `none`: Do not normalize feature values. Option `median-dp`: Normalize read-depth related feature values by the chromosome's median DP value. | One of {`none`, `median-dp`} [default: `none`] |

### Filtering threshold options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --snv-min-ml-score | Minimum ML score threshold for SNVs. | Float [0,1] [FFPE BWA default: `0.929`; cell-line BWA default: `0.07`] |
| --indel-min-ml-score | Minimum ML score threshold for indels. | Float [0,1] [FFPE BWA default: `0.818`; cell-line BWA default: `0.09`] |
| --catalog-snv-min-ml-score | Relaxed minimum ML score threshold applied to SNVs present in the catalog VCF (`--catalog-vcf`). Requires `--catalog-vcf`; when unset, `--snv-min-ml-score` is used. | Float [0,1] [default: value of `--snv-min-ml-score`] |
| --catalog-indel-min-ml-score | Relaxed minimum ML score threshold applied to indels present in the catalog VCF (`--catalog-vcf`). Requires `--catalog-vcf`; when unset, `--indel-min-ml-score` is used. | Float [0,1] [default: value of `--indel-min-ml-score`] |
| --min-support | Minimum alternative allele support threshold for variants. | Integer >= 0 [default: `1`] |
| --min-tumor-af | Minimum allele frequency threshold for the tumor sample. The existing `--min-af` spelling is accepted as an alias. | Float [0,1] [FFPE BWA default: `0.05`; cell-line BWA default: `0.03`] |
| --catalog-min-tumor-af | Relaxed minimum tumor allele frequency threshold applied to variants present in the catalog VCF (`--catalog-vcf`). Requires `--catalog-vcf`; when unset, `--min-tumor-af` is used. | Float [0,1] [default: value of `--min-tumor-af`] |
| --max-indel-size | Maximum indel size in base pairs (inclusive). | Integer > 0 [default: `30`] |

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
