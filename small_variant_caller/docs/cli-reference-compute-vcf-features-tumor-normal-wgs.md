# compute_vcf_features tumor-normal-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Path to a tumor-normal WGS candidate VCF file (`*.vcf.gz`) produced by GATK `Mutect2` using a tumor sample and its matched normal sample. The VCF must be coordinate-sorted, bgzip-compressed, and indexed. | Path to an existing indexed VCF file |
| **--genome** | Path to an indexed reference genome FASTA file matching the reference used by GATK `Mutect2` for tumor-normal calling. | Path to an existing FASTA file (can be gzipped) |
| --config | Path to a configuration JSON file. The `tumor-normal-wgs` subcommand selects the tumor-normal WGS configuration. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |

#### Feature resource options

These resources provide additional inputs for tumor-normal WGS VCF feature extraction.

| Parameter          | Description                                                                                                                                                                                                                                                                                            | Value(s)                     |
|:--------------------|:------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|:------------------------------|
| --interest-regions | Defines 0-based regions of interest for the VCF feature `at_interest_region`.                                                                                                                                                                                                                    | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --pop-af-vcf       | Path to a VCF containing population allele frequency in the *AF* INFO field for tumor-normal WGS feature extraction. Required if the selected tumor-normal WGS feature schema uses `popaf`. | Path to an existing indexed VCF file |
| --pon-vcf          | Path to an indexed panel-of-normals VCF produced by `generate_pon`. Optional unless the selected tumor-normal WGS feature schema uses PON-derived scoring features. | Path to an existing indexed VCF file |
| --catalog-vcf      | Path to an indexed VCF of catalog variants. When provided, the binary `in_catalog` feature is set to `1` for variants matching a catalog record (chrom + position + trimmed REF/ALT) and `0` otherwise. Required only if `in_catalog` is a scoring feature.                                             | Path to an existing indexed VCF file |

The selected tumor-normal WGS feature schema determines whether `--pop-af-vcf`, `--pon-vcf`, or `--catalog-vcf` is required.
See [Custom configurations](file-formats.md#custom-configurations).

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Path to the output features TSV file. | Non-existent file [default: `vcf_features.txt`] |
| --output-bed | Path to an output BED file for extracted features. | Path to a non-existent BED file |

#### Output BED shaping options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --left-pad | Left-padding to variant start position for the output BED file. | Integer >= 0 [default: `0`] |
| --right-pad | Right-padding to variant end position for the output BED file. | Integer >= 0 [default: `0`] |
| --collapse-distance | Distance to collapse nearby variants after padding is applied for the output BED file. | Integer >= 0 [default: `0`] |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts processing to 0-based target regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads used (`0` = available hardware threads). | Integer >= 0 [default: `1`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
