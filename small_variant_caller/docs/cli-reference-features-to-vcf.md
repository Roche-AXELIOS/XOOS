# features_to_vcf CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--input-file** | Path to the input BAM features TSV file. | Path to an existing non-empty file |
| **--genome** | Path to the indexed reference genome FASTA. | Path to an existing FASTA file |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Output VCF file name. | [default: `features.vcf.gz`] |
| --sample-name | Sample name to write in the output VCF header. | String [default: `SAMPLE`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
