# compute_bam_features germline-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--genome** | Path to a reference genome (indexed) FASTA file. Reference must match the reference used by GATK `HaplotypeCaller`. | Path to an existing FASTA file (can be gzipped) |
| **--bam-input** | GATK `HaplotypeCaller` BAM(s) | Path to GATK `HaplotypeCaller` BAM file(s) (coordinate-sorted and indexed) |
| --config | Configuration JSON for `germline-wgs`. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| --library-type | Library type used to select germline WGS defaults. The supported library types are SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and SBX-Fast; use the corresponding values `sbx-s`, `sbx-d`, or `sbx-fast`. See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs). `auto-detect` inspects every input BAM; explicit values bypass detection. | One of {`auto-detect`, `sbx-s`, `sbx-d`, `sbx-fast`} [default: `auto-detect`] |
| --skip-variants-vcf | VCF file containing variants not counted by `--max-variants-per-read` and `--max-variants-per-read-normalized`. | Path to an existing indexed VCF file |

Input BAMs must be coordinate-sorted, indexed, and contain sequence and quality strings for each alignment.
When multiple BAMs are given, they must be from the same sample, and duplicate alignments across BAMs are counted once.

#### Feature resource options

These resources provide additional inputs for germline WGS BAM feature extraction.

| Parameter          | Description                                                                                                                                                                                                                                  | Value(s)                     |
|:-------------------|:---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:------------------------------|
| --interest-regions | Defines 0-based regions of interest for the BAM feature `at_interest`.                                                                                                                                                                       | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --pop-af-vcf       | Path to a VCF containing population allele frequency in the *AF* INFO field. Required if the selected germline WGS feature schema uses `popaf`.                                                                                             | Path to an existing indexed VCF file |
| --catalog-vcf      | Path to an indexed VCF of catalog variants. When provided, the `in_catalog` feature is set to `1` for variants matching a catalog record (chromosome + position + trimmed REF/ALT) and `0` otherwise. Required only if `in_catalog` is a scoring feature. | Path to an existing indexed VCF file |

The selected germline WGS feature schema determines whether `--pop-af-vcf` or `--catalog-vcf` is required.
See [Custom configurations](file-formats.md#custom-configurations).

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Path to the output features TSV file. | Non-existent file [default: `bam_features.txt`] |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts processing to 0-based target regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Read filtering options

Options `--decode-yc`, `--duplex-lowbq`, and `--min-base-type` apply only when
`--sequencing-protocol` is `duplex` or `duplex-simplex`.

| Parameter | Description | Value(s) | Default |
|:---|:---|:---|:---|
| --sequencing-protocol | The sequencing protocol used to generate the input data. Option `simplex`: raw simplex sequencing data. Option `duplex`: duplex sequencing data, e.g. SBX-Duplex (SBX-D). Option `duplex-simplex`: a hybrid of duplex and simplex sequencing data, e.g. SBX-Duplex (SBX-D) and SBX-Simplex (SBX-S). Option `umi`: UMI consensus sequencing data. | One of {`simplex`, `duplex`, `duplex-simplex`, `umi`} | `duplex` if `--library-type sbx-d` or `sbx-fast`; `simplex` if `--library-type sbx-s` |
| --decode-yc | Decode base types for duplex consensus reads using `YC` tags. Option `none`: do not find and decode YC tags; base types are inferred from base quality. Option `consensus`: decode YC tags to infer base types for consensus reads. Option `split`: decode YC tags to split each consensus read into two constituent reads (R1, R2) before feature extraction. | One of {`none`, `consensus`, `split`} | `consensus` if `--library-type sbx-d` or `sbx-fast`; `none` if `--library-type sbx-s` |
| --duplex-lowbq | Include or exclude `duplex_lowbq` in `duplex_dp` and `duplex_af` feature calculations. | One of {`include`, `exclude`} | gwd/tnw/tow/pon: `include`<br>gws/gm: `exclude` |
| --min-base-type | Minimum base type in duplex reads for variant support. | One of {`discordant`, `simplex`, `concordant`} | `concordant` if `--library-type sbx-d` or `sbx-fast`; `simplex` if `--library-type sbx-s` |
| --min-mapq | Minimum mapping quality. Adjusting this parameter can alter the BAM support for variant calls. Any read alignments that support the variant but have a mapping quality less than the minimum specified will be ignored and not counted as a variant supporting alignment. | Integer [0, 255] inclusive | `1` |
| --min-bq | Minimum base quality. Adjusting this parameter can alter the BAM support for variant calls. Any read alignments that support the variant but have a base quality less than the minimum specified will be ignored and not counted as a variant supporting alignment. | Integer [0, 93] inclusive | `23` if `--library-type sbx-d` or `sbx-fast`; `0` if `--library-type sbx-s` |
| --min-dist | Minimum distance of variant from fragment end. If the variant is found to be less than this number of bases from the end of a read's alignment, the alignment will not be counted as a variant supporting alignment. | Integer >= 0 | `2` |
| --min-family-size | Minimum cluster size. Raw simplex reads use a fixed family size of 1. If `--sequencing-protocol duplex`, values greater than 2 are capped at 2. | Integer >= 0 | `2` if `--library-type sbx-d` or `sbx-fast`; `1` if `--library-type sbx-s` |
| --filter-homopolymer | Skip variant adjacent to homopolymer that spans beyond the alignment's end position. | One of {`none`, `alignment-end`} | `alignment-end` |
| --min-homopolymer-length | Minimum length of homopolymer in reference. Only has an effect when `--filter-homopolymer alignment-end` is set. The `--min-homopolymer-length` value is used as a threshold to determine whether or not a stretch of identical bases in a read is considered a homopolymer. Only runs of identical bases greater or equal to the value of this parameter are considered homopolymers. | Integer >= 0 | `4` |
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
