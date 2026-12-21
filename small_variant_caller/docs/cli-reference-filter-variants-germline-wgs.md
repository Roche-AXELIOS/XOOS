# filter_variants germline-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Input VCF from GATK `HaplotypeCaller`. | Path to an existing VCF file |
| **--bam-input** | Input BAM(s) from GATK `HaplotypeCaller`. | Path(s) to existing BAM files |
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `HaplotypeCaller`. | Path to an existing FASTA file (can be gzipped) |
| --config | Path to a configuration JSON file. This subcommand selects the germline WGS configuration. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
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
| --output-snv-shap-value-tsv | Path to the SHAP value output TSV file for SNVs, relative to the output directory. Intended to be applied to target regions due to slow runtime. Needs `--target-regions`. See [SHAP value TSV column definition](file-formats.md#shap-value-tsv-column-definition). | File name ending in `.tsv` |
| --output-indel-shap-value-tsv | Path to the SHAP value output TSV file for indels, relative to the output directory. Intended to be applied to target regions due to slow runtime. Needs `--target-regions`. See [SHAP value TSV column definition](file-formats.md#shap-value-tsv-column-definition). | File name ending in `.tsv` |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts filtering to 0-based target regions. Variants outside the regions remain in the output with a `FAIL` FILTER status. Empty files are treated as absent with a warning. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --blocklist-bed | Specifies 0-based regions to exclude during variant filtering. Empty files are treated as absent with a warning. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --interest-regions | Defines 0-based regions of interest. You can ignore the warning message `VCF feature 'at_interest' is specified, but there are no Interest regions!` when using the pre-trained models because they were not trained with interest regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --par-bed-x | Defines 0-based chromosome X pseudoautosomal regions. Required only when filtering chromosome X variants. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --par-bed-y | Defines 0-based chromosome Y pseudoautosomal regions. Required only when filtering chromosome Y variants. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Sample metadata options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --sd-chr-name | Name of an autosomal chromosome in the reference genome to use for sex determination. | [default: `chr1`] |

### Read filtering options

Defaults depend on the selected or auto-detected `--library-type` where noted.
See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs) for the supported library types.

| Parameter | Description | Value(s) | Default |
|:---|:---|:---|:---|
| --decode-yc | Decode base types for duplex consensus reads using `YC` tags. Option `none`: do not find and decode YC tags; base types are inferred from base quality. Option `consensus`: decode YC tags to infer base types for consensus reads. Option `split`: decode YC tags to split each consensus read into two constituent reads (R1, R2) before feature extraction. | One of {`none`, `consensus`, `split`} | `--library-type sbx-d` or `sbx-fast`: `consensus`<br>`--library-type sbx-s`: `none` |
| --duplex-lowbq | Include or exclude `duplex_lowbq` in `duplex_dp` and `duplex_af` feature calculations. | One of {`include`, `exclude`} | `--library-type sbx-d` or `sbx-fast`: `include`<br>`--library-type sbx-s`: `exclude` |
| --min-base-type | Minimum base type in duplex reads for variant support. | One of {`discordant`, `simplex`, `concordant`} | `simplex` |
| --sequencing-protocol | The sequencing protocol used to generate the input data. Option `simplex`: raw simplex sequencing data. Option `duplex`: duplex data, e.g. SBX-Duplex (SBX-D). Option `duplex-simplex`: hybrid duplex and simplex data, e.g. SBX-Duplex (SBX-D) and SBX-Simplex (SBX-S). Option `umi`: UMI consensus data. | One of {`simplex`, `duplex`, `duplex-simplex`, `umi`} | `--library-type sbx-s`: `simplex`<br>`--library-type sbx-d` or `sbx-fast`: `duplex` |
| --min-mapq | Minimum mapping quality. Read alignments supporting the variant with a mapping quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `1` |
| --min-bq | Minimum base quality. Read alignments supporting the variant with a base quality below the minimum are ignored and not counted as variant supporting. | Integer >= 0 | `0` |
| --min-dist | Minimum distance of variant from fragment end. If the variant is less than this number of bases from the end of a read's alignment, the alignment is not counted as variant supporting. | Integer >= 0 | `2` |
| --min-family-size | Minimum cluster size. Set this value to 2 if using Roche SBX-Duplex (SBX-D) sequencing data. | Integer >= 0 | `1` |
| --filter-homopolymer | Skip variant adjacent to homopolymer that spans beyond the alignment's end position. | One of {`none`, `alignment-end`} | `alignment-end` |
| --min-homopolymer-length | Minimum length of homopolymer in reference. Only has an effect when `--filter-homopolymer alignment-end` is set. Only runs of identical bases greater or equal to this value are considered homopolymers. | Integer >= 0 | `4` |
| --max-variants-per-read | Maximum number of variants allowed per read. A value of 0 means no maximum. When greater than 0, read alignments containing more than this many variants are skipped. | Integer >= 0 | `0` |
| --max-variants-per-read-normalized | Maximum number of variants allowed per read, normalized by alignment length (match, mismatch, and insertion only). A value of 0 means no maximum. When greater than 0, read alignments exceeding this normalized count are skipped. | Float >= 0 | `0` |

### Model selection options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--pop-af-vcf** | Path to a VCF containing population allele frequency (i.e. [af-only-gnomad.hg38.vcf.gz](https://console.cloud.google.com/storage/browser/_details/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz;tab=live_object)) in the *AF* INFO field. These values are used by the ML models to filter variants. Required when using pre-trained germline models. Optional if custom models were trained without the `popaf` scoring feature. | Path to an existing VCF file |
| --aligner | Aligner used for BAM alignment. Set to `bwa` or `giraffe` to auto-select models, or leave as `custom` and provide `--snv-model` and `--indel-model` explicitly. | One of {`custom`, `bwa`, `giraffe`} [default: `custom`] |
| --library-type | Library type for config and model selection. The supported library types are SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and SBX-Fast; use the corresponding values `sbx-s`, `sbx-d`, or `sbx-fast`. See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs). `auto-detect` inspects BAM metadata and read content; explicit values bypass detection. | One of {`auto-detect`, `sbx-s`, `sbx-d`, `sbx-fast`} [default: `auto-detect`] |
| --snv-model | Path to input SNV model file. Support gzip/zstd-compressed file with extension `.gz` or `.zst`. Required when `--aligner` is `custom`. | Path to an existing model file |
| --indel-model | Path to input indel model file. Support gzip/zstd-compressed file with extension `.gz` or `.zst`. Required when `--aligner` is `custom`. | Path to an existing model file |
| --min-qual-af-rescue | Minimum model-derived VCF `QUAL` (inclusive) required for eligible AF-based rescue when reconciling an ML genotype classification. | Non-negative float [default: `100`] |
| --normalize-features | Normalize feature values. Use this parameter only when input models were trained with this parameter in `train_model`. Option `none`: Do not normalize feature values. Option `median-dp`: Normalize read-depth related feature values by the chromosome's median DP value. | One of {`none`, `median-dp`} [default: `median-dp`] |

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
