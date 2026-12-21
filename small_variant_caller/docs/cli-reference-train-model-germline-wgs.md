# train_model germline-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --config | Path to a configuration JSON file. The use case selected is based on the subcommand used. A file containing the default configurations for each supported use case is provided. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| **--library-type** | Library type used to select germline WGS defaults. The supported library types are SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and SBX-Fast; use the corresponding values `sbx-s`, `sbx-d`, or `sbx-fast`. See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs). Required because this command has no BAM input and cannot use `auto-detect`. | One of {`sbx-s`, `sbx-d`, `sbx-fast`} |
| **--positive-bam-features** | Path to a text file that lists BAM features file path(s), one path per line. Each file in this list is generated from a single sample using the `compute_bam_features` submodule. If the sample's alignments are split into multiple BAM files, a single features file must be computed for the sample by passing all BAM files to `compute_bam_features`. The number and order of the features files must match those passed to `--positive-vcf-features` and `--truth-vcfs`. | Path to an existing text file |
| **--positive-vcf-features** | Path to a text file that lists VCF features file path(s), one path per line. Each file in this list is generated from a single sample using the `compute_vcf_features` submodule. The number and order of the features files must match those passed to `--positive-bam-features` and `--truth-vcfs`. | Path to an existing text file |
| **--truth-vcfs** | Path to a text file that lists truth VCF file path(s), one path per line. Each variant record in the VCF file must have a `GT` genotype tag. The number and order of the VCF files must match those passed to `--positive-vcf-features` and `--positive-bam-features`. | Path to an existing text file |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --snv-output-file | Output path for the SNV model. File extension `.gz` or `.zst` turns on gzip or Zstandard compression. | Non-existent file; default: `snv_model.txt.gz` |
| --indel-output-file | Output path for the indel model. File extension `.gz` or `.zst` turns on gzip or Zstandard compression. | Non-existent file; default: `indel_model.txt.gz` |
| --snv-output-training-data-tsv | Output path for the SNV model training data TSV. This file is useful for debugging purposes. | Path |
| --indel-output-training-data-tsv | Output path for the indel model training data TSV. This file is useful for debugging purposes. | Path |

### Training options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --normalize-features | Normalize feature values based on the VCF feature `normal_dp`. `filter_variants` must also use `--normalize-features` for models trained with this parameter. Option `none`: Do not normalize feature values. Option `median-dp`: Normalize read-depth related feature values by the chromosome's median DP value. | One of {`none`, `median-dp`}; default: `median-dp` |
| --model-type | Germline WGS model family whose training defaults should be used. `large` uses settings for better F1 performance, but may require more memory and run more slowly than `small`. `small` uses settings that require less memory and may have a faster runtime. | One of {`large`, `small`}; default: `large` |
| --snv-iterations | The maximum number of training iterations for the germline SNV model before stopping. Overrides the selected `--model-type` default. | Integer > 0; default: `1000` for `large`, `1500` for `small` |
| --indel-iterations | The maximum number of training iterations for the germline indel model before stopping. Overrides the selected `--model-type` default. | Integer > 0; default: `8000` for `large`, `1500` for `small` |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads to use (`0` = available hardware threads). | Integer >= 0 [default: `1`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
