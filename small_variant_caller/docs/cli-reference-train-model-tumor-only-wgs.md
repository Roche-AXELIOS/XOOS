# train_model tumor-only-wgs CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --config | Path to a configuration JSON file. The use case selected is based on the subcommand used. A file containing the default configurations for each supported use case is provided. See [Custom configurations](file-formats.md#custom-configurations) for details. | Path to an existing JSON file |
| **--positive-bam-features** | Path to a text file that lists BAM features file path(s), one path per line. Each file in this list is generated from a single somatic sample using the `compute_bam_features` submodule. If the sample's alignments are split into multiple BAM files, a single features file must be computed for the sample by passing all BAM files to `compute_bam_features`. | Path to an existing text file |
| --negative-bam-features | Path to a text file that lists BAM features file path(s), one path per line. Each file is generated from a single negative/healthy sample using the `compute_bam_features` submodule. | Path to an existing text file |
| **--positive-vcf-features** | Path to a text file that lists VCF features file path(s), one path per line. Each file is generated from a single somatic sample using the `compute_vcf_features` submodule. The number and order must match `--positive-bam-features`, `--somatic-truth-vcfs`, and `--germline-truth-vcfs`. | Path to an existing text file |
| --negative-vcf-features | Path to a text file that lists VCF features file path(s), one path per line. Each file is generated from a single negative/healthy sample using the `compute_vcf_features` submodule. The number and order must match `--negative-bam-features`. | Path to an existing text file |
| **--somatic-truth-vcfs** | Path to a text file that lists somatic truth VCF path(s), one path per line. The number and order of the VCF files must match those passed to `--positive-bam-features`. | Path to an existing text file |
| **--germline-truth-vcfs** | Path to a text file that lists germline truth VCF path(s), one path per line. The number and order of the VCF files must match those passed to `--positive-bam-features`. | Path to an existing text file |
| --somatic-positive-ratio | Fraction of eligible somatic positive variants to keep. | Float [0.0, 1.0] inclusive; default: `1.0` |
| --germline-positive-ratio | Fraction of eligible germline positive variants to keep. | Float [0.0, 1.0] inclusive; default: `1.0` |
| --negative-ratio | Fraction of eligible negative variants to keep. | Float [0.0, 1.0] inclusive; default: `1.0` |
| --min-support | Minimum alternate-read support for a variant to be eligible for training. | Integer >= 0; default: `1` |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Path to the output model file. A file name with extension `.gz` or `.zst` turns on gzip or Zstandard compression. | Non-existent file; default: `model.txt.gz` |
| --output-training-data-tsv | Path to the output model training data TSV. This file is useful for debugging purposes. | Path |

### Training options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --normalize-features | Normalize feature values. `filter_variants` must also use `--normalize-features` for models trained with this parameter. Option `none`: Do not normalize feature values. Option `median-dp`: Normalize read-depth related feature values by the chromosome's median DP value. | One of {`none`, `median-dp`}; default: `none` |
| --iterations | The maximum number of training iterations for the model before stopping. | Integer > 0; default: `6000` |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads to use (`0` = available hardware threads). | Integer >= 0 [default: `1`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
