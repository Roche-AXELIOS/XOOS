# detect_sample_type CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options. Unlike the other SVC submodules, it does not accept a
`--config` file.

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Path to input tumor-normal VCF file. | Path to an existing VCF file |
| --target-bed | Limits sample-type detection to 0-based target regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |
| --max-af | Maximum allele frequency for SNV error observations used by the detector. | Fraction [default: `0.10`] |
| --max-ffpe-phred | Maximum VCF phred classified as FFPE. Values above this threshold are classified as cell-line. | Non-negative float [default: `42.5`] |
| --threads | Number of threads used (`0` = available hardware threads). Indexed VCF required for parallel scanning. | Integer >= 0 [default: `1`] |
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
