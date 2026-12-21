# compute_bam_features tumor-normal-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `Mutect2`. | Path to an existing FASTA file (can be gzipped) |
| **--bam-input** | GATK `Mutect2` BAM(s) (with read groups) | Path to GATK `Mutect2` BAM file(s) (coordinate-sorted and indexed) |
| --config | Configuration JSON for `tumor-normal-wgs`. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| --skip-variants-vcf | VCF file containing variants not counted by `--max-variants-per-read` and `--max-variants-per-read-normalized`. | Path to an existing indexed VCF file |

Input BAMs must be coordinate-sorted, indexed, and contain sequence and quality strings for each alignment.
Tumor and normal BAMs need not be from the same sample; multiple BAMs for either sample must be from that same sample.
Duplicate alignments across BAMs are counted once.
Use `--tumor-sample-name` to identify the tumor read group.

#### Feature resource options

These resources provide additional inputs for tumor-normal WGS BAM feature extraction.

| Parameter          | Description                                                                                                                                                                                                                                      | Value(s)                     |
|:-------------------|:-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:------------------------------|
| --interest-regions | Defines 0-based regions of interest for the BAM feature `at_interest`.                                                                                                                                                                           | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --pop-af-vcf       | Path to a VCF containing population allele frequency in the *AF* INFO field. Required if the selected tumor-normal WGS feature schema uses `popaf`.                                                                                             | Path to an existing indexed VCF file |
| --pon-vcf          | Path to an indexed Panel of Normals VCF. Required if the selected tumor-normal WGS feature schema uses PON-derived features.                                                                                                                    | Path to an existing indexed VCF file |
| --catalog-vcf      | Path to an indexed VCF of catalog variants. When provided, the `in_catalog` feature is set to `1` for variants matching a catalog record (chromosome + position + trimmed REF/ALT) and `0` otherwise. Required only if `in_catalog` is a scoring feature. | Path to an existing indexed VCF file |

The selected tumor-normal WGS feature schema determines whether `--pop-af-vcf`, `--pon-vcf`, or `--catalog-vcf` is required.
See [Custom configurations](file-formats.md#custom-configurations).

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Path to the output features TSV file. | Non-existent file [default: `bam_features.txt`] |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts processing to 0-based target regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Sample metadata options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--tumor-sample-name** | Name of the tumor sample's read group. Used to identify which alignments come from the tumor sample. | Sample name as a String |

### Read filtering options

Options `--decode-yc`, `--duplex-lowbq`, and `--min-base-type` apply only when
`--sequencing-protocol` is `duplex` or `duplex-simplex`.

| Parameter | Description | Value(s) | Default |
|:---|:---|:---|:---|
| --sequencing-protocol | The sequencing protocol used to generate the input data. Option `simplex`: raw simplex sequencing data. Option `duplex`: duplex sequencing data, e.g. SBX-Duplex (SBX-D). Option `duplex-simplex`: a hybrid of duplex and simplex sequencing data, e.g. SBX-Duplex (SBX-D) and SBX-Simplex (SBX-S). Option `umi`: UMI consensus sequencing data. | One of {`simplex`, `duplex`, `duplex-simplex`, `umi`} | `duplex` |
| --decode-yc | Decode base types for duplex consensus reads using `YC` tags. Option `none`: do not find and decode YC tags; base types are inferred from base quality. Option `consensus`: decode YC tags to infer base types for consensus reads. Option `split`: decode YC tags to split each consensus read into two constituent reads (R1, R2) before feature extraction. | One of {`none`, `consensus`, `split`} | `consensus` |
| --duplex-lowbq | Include or exclude `duplex_lowbq` in `duplex_dp` and `duplex_af` feature calculations. | One of {`include`, `exclude`} | gwd/tnw/tow/pon: `include`<br>gws/gm: `exclude` |
| --min-base-type | Minimum base type in duplex reads for variant support. | One of {`discordant`, `simplex`, `concordant`} | `concordant` |
| --min-mapq | Minimum mapping quality. Adjusting this parameter can alter the BAM support for variant calls. Any read alignments that support the variant but have a mapping quality less than the minimum specified will be ignored and not counted as a variant supporting alignment. | Integer [0, 255] inclusive | `1` |
| --min-bq | Minimum base quality. Adjusting this parameter can alter the BAM support for variant calls. Any read alignments that support the variant but have a base quality less than the minimum specified will be ignored and not counted as a variant supporting alignment. | Integer [0, 93] inclusive | `23` |
| --min-dist | Minimum distance of variant from fragment end. If the variant is found to be less than this number of bases from the end of a read's alignment, the alignment will not be counted as a variant supporting alignment. | Integer >= 0 | `2` |
| --min-family-size | Minimum cluster size. Raw simplex reads use a fixed family size of 1. If `--sequencing-protocol duplex`, values greater than 2 are capped at 2. | Integer >= 0 | `2` |
| --filter-homopolymer | Skip variant adjacent to homopolymer that spans beyond the alignment's end position. | One of {`none`, `alignment-end`} | `none` |
| --min-homopolymer-length | Minimum length of homopolymer in reference. Only has an effect when `--filter-homopolymer alignment-end` is set. The `--min-homopolymer-length` value is used as a threshold to determine whether or not a stretch of identical bases in a read is considered a homopolymer. Only runs of identical bases greater or equal to the value of this parameter are considered homopolymers. | Integer >= 0 | `7` |
| --max-variants-per-read | Maximum number of variants allowed per read. By default, this is set to 0, meaning there is no set maximum. If the value is set to a number greater than 0, read alignments that contain more than the value number of variants are skipped. | Integer >= 0 | `0` |
| --max-variants-per-read-normalized | Maximum number of variants allowed per read, normalized by alignment length (i.e. match, mismatch, and insertion only). By default, this is set to 0, meaning there is no set maximum. If the value is set to a number greater than 0, read alignments that contain more than the value number of variants normalized to the alignment length are skipped. | Float [0.0, 1.0] inclusive | `0` |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads used (`0` = available hardware threads). | Integer >= 0 [default: `1`] |
| --max-region-size-per-thread | Maximum genomic region size per thread in base pairs. | Integer > 0 [default: `16384`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
