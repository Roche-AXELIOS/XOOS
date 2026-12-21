# filter_variants tumor-normal-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Input VCF from GATK `Mutect2` for the tumor and normal samples. | Path to an existing VCF file |
| **--bam-input** | Input BAM(s) from GATK `Mutect2` for the tumor and normal samples, with read groups. | Path(s) to existing BAM files |
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `Mutect2`. | Path to an existing FASTA file (can be gzipped) |
| --config | Path to a configuration JSON file. This subcommand selects the tumor-normal WGS configuration. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| --skip-variants-vcf | VCF file containing variants not counted by `--max-variants-per-read` and `--max-variants-per-read-normalized`. | Path to an existing VCF file |

All input VCFs must be coordinate-sorted, bgzip-compressed, and indexed.
All input BAMs must be coordinate-sorted, indexed, and contain sequence and quality strings.
When multiple BAMs are given for the same sample, duplicate alignments across those BAMs are counted once.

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

### Sample metadata options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--tumor-sample-name** | Name of the tumor sample's read group. Used to identify which alignments come from the tumor sample. | Sample name as a String |
| --sd-chr-name | Name of an autosomal chromosome used for sex determination. | Chromosome name [default: `chr1`] |
| --par-bed-x | 0-based BED file defining chromosome X pseudoautosomal regions. | Existing BED file |
| --par-bed-y | 0-based BED file defining chromosome Y pseudoautosomal regions. | Existing BED file |
| --pon-vcf | Indexed Panel of Normals VCF. Required when using a bundled pre-trained tumor-normal model. Custom models or schemas without PON features may omit this option; omitted PON features are zero-filled. | Path to an existing indexed VCF file |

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

### Model selection options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--pop-af-vcf** | Path to a VCF containing population allele frequency (i.e. [af-only-gnomad.hg38.vcf.gz](https://console.cloud.google.com/storage/browser/_details/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz;tab=live_object)) in the *AF* INFO field. These values are used by the ML model to filter variants. Required when using a pre-trained tumor-normal model. Optional if custom models were trained without the `popaf` scoring feature. | Path to an existing VCF file |
| --aligner | Aligner used for BAM alignment. When `--model` is omitted, the BWA model is auto-selected from the inferred sample type unless another accepted aligner is explicitly provided. Set to `custom` and provide `--model` explicitly for custom-trained models. `giraffe` is not an accepted value for `tumor-normal-wgs`; the CLI rejects it. For giraffe-aligned data, use `custom` with a custom-trained `--model`. | One of {`custom`, `bwa`} [default: `bwa` when `--model` is omitted; `custom` with explicit `--model`] |
| --sample-type | Sample preparation type for model selection. Ignored when `--model` is provided. `auto-detect` infers the concrete sample type from the input VCF during BWA auto-selection. Explicit `ffpe` or `cell-line` bypasses inference. | One of {`auto-detect`, `ffpe`, `cell-line`} [default: `auto-detect`] |
| --sample-type-max-af | Maximum allele frequency for SNV error observations used by sample-type auto-detection. | Fraction [default: `0.10`] |
| --sample-type-max-ffpe-phred | Maximum VCF phred classified as FFPE by sample-type auto-detection. Values above this threshold are classified as cell-line. | Non-negative float [default: `42.5`] |
| --model | Path to input model file. Supports gzip- or zstd-compressed files with extension `.gz` or `.zst`. Optional by default; when omitted, the BWA model is auto-selected from inferred or explicit `--sample-type`. Required when `--aligner` is `custom`; when provided, sample type is ignored and no sample-type detection is run. | Path to an existing model file |
| --normalize-features | Normalize feature values. Use this parameter only when input models were trained with this parameter in `train_model`. Option `none`: Do not normalize feature values. Option `median-dp`: Normalize read-depth related feature values by the chromosome's median DP value. | One of {`none`, `median-dp`} [default: `none`] |

### Filtering threshold options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --snv-min-ml-score | Minimum ML score threshold for SNVs. Explicit values override model-specific thresholds. | Float [0,1] [configuration default: `0.03`; auto-selected FFPE model: `0.9409799`; auto-selected cell-line model: `0.5257580`] |
| --indel-min-ml-score | Minimum ML score threshold for indels. Explicit values override model-specific thresholds. | Float [0,1] [configuration default: `0.008`; auto-selected FFPE model: `0.4324554`; auto-selected cell-line model: `0.6091591`] |
| --catalog-vcf | Path to an indexed VCF of catalog variants (e.g. TCGA) used to relax thresholds for likely true positives. Required by the `--catalog-*` relaxed thresholds. | Path to an existing indexed VCF file |
| --catalog-snv-min-ml-score | Relaxed minimum ML score threshold applied to SNVs present in the catalog VCF (`--catalog-vcf`). Variants in the catalog (e.g. TCGA) are more likely to be true positives, so a lower threshold increases sensitivity. Requires `--catalog-vcf`. When unset, `--snv-min-ml-score` is used (no relaxation). | Float [0,1] [default: value of `--snv-min-ml-score`] |
| --catalog-indel-min-ml-score | Relaxed minimum ML score threshold applied to indels present in the catalog VCF (`--catalog-vcf`). Requires `--catalog-vcf`. When unset, `--indel-min-ml-score` is used (no relaxation). | Float [0,1] [default: value of `--indel-min-ml-score`] |
| --min-tumor-support | Minimum support threshold for variants in the tumor sample. | Integer >= 0 [default: `1`] |
| --max-normal-support | Maximum support threshold for variants in the normal sample. | Integer >= 0 [default: `2`] |
| --min-tumor-af | Minimum allele frequency threshold for variants in the tumor sample. | Float [0,1] [default: `0.05`] |
| --catalog-min-tumor-af | Relaxed minimum tumor allele frequency threshold applied to variants present in the catalog VCF (`--catalog-vcf`). Requires `--catalog-vcf`. When unset, `--min-tumor-af` is used (no relaxation). | Float [0,1] [default: value of `--min-tumor-af`] |
| --min-dp-ratio | Minimum ratio (inclusive) of DP to chromosome's median DP for variants in the tumor sample. Ratios below this value are filtered with the `min_dp_ratio` filter. Set to `0` to disable. | Float >= 0 [default: `0.15`] |
| --max-indel-size | Maximum indel size in base pairs (inclusive). Indels larger than this value are filtered out with the `max_indel_size` FILTER reason. Only applies to insertions and deletions; SNVs are not affected. | Integer > 0 [default: `30`] |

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
