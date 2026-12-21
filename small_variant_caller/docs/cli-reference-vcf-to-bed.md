# vcf_to_bed CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf-input** | Path to the input VCF file. | Path to an existing VCF file |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-file | Output BED file name. | [default: `vcf-regions.bed`] |

#### Output BED shaping options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --left-pad | Left-padding to variant start position for the output BED file. | Integer >= 0 [default: `0`] |
| --right-pad | Right-padding to variant end position for the output BED file. | Integer >= 0 [default: `0`] |
| --collapse-distance | Distance to collapse nearby variants after padding is applied for the output BED file. | Integer >= 0 [default: `0`] |

### Region options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --target-regions | Restricts output to 0-based target regions. | An existing BED file (uncompressed or gzip/BGZF-compressed `.gz`) |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of threads used (`0` = available hardware threads). | Integer >= 0 [default: `1`] |

### Developer options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --warn-as-error | Treat warning messages as errors. | [default: `false`] |
