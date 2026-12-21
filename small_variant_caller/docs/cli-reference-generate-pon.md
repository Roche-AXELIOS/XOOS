# generate_pon CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--feature-list** | Path to a text file containing one BAM features TSV path per line. | Path to an existing non-empty text file |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Path to the output PON VCF. | Non-existent path [default: `pon.vcf.gz`] |

### PON filtering options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --min-duplex-af | Minimum `duplex_af`, inclusive, for retaining a variant. | Float from `0.0` to `1.0` [default: `0.01`] |
| --max-duplex-af | Maximum `duplex_af`, inclusive, for retaining a variant. Must be greater than or equal to `--min-duplex-af`. | Float from `0.0` to `1.0` [default: `0.1`] |
| --min-mapq-mean | Minimum `mapq_mean`, inclusive, for retaining a variant. | Float greater than or equal to `0.0` [default: `10.0`] |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads used (`0` = available hardware threads). The command uses no more threads than input feature files. | Integer greater than or equal to `0` [default: `1`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | Boolean [default: `false`] |
