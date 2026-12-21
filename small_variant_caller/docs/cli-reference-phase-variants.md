# phase_variants CLI reference

## CLI options

Required parameters are shown in **bold**.

This command also accepts the common `-h, --help`, `-v, --version`, and
`-l, --log-level` options.

### Workflow subcommands

| Subcommand | Description |
|:---|:---|
| **tumor-normal-wgs** | Phase a tumor-normal VCF. Requires `--tumor-sample-name` to identify tumor reads in the BAM. |
| **tumor-only-wgs** | Phase a single-sample tumor-only VCF. The command uses all tagged BAM reads and does not accept `--tumor-sample-name`. |

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--bam-input** | Path(s) to indexed GATK `Mutect2` BAM output. Reads from all supplied BAMs are considered. | One or more indexed BAM files |
| **--vcf-input** | Path to the candidate VCF. | Path to a non-empty VCF file |
| **--genome** | Indexed reference FASTA required for constructing merged REF and ALT alleles. BAM read sequences are not used as a fallback. | Path to an indexed FASTA file |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --output-dir | Directory for output files. | Directory path [default: `.`] |
| --vcf-output | Phased VCF filename, relative to `--output-dir`. | Filename [default: `output.phased.vcf.gz`] |

### Sample metadata options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --tumor-sample-name | Tumor read-group identifier in the BAM. Available and required for the `tumor-normal-wgs` subcommand. | Read-group ID |

### Phasing options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --max-phase-distance | Maximum distance between variants considered for phasing. | Integer >= 0 [default: `10`] |
| --min-shared-reads | Minimum number of reads spanning both variant positions. | Integer >= 0 [default: `2`] |
| --min-cis-reads | Minimum number of reads supporting the cis configuration. | Integer >= 0 [default: `2`] |
| --min-cis-fraction | Minimum fraction of informative reads supporting cis. | Float from `0` to `1` [default: `0.8`] |
| --min-base-quality | Minimum base quality at the variant position for a read to count. | Integer from `0` to `93` [default: `23`] |

### Annotation and merging options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --report-mnv | Add the `MNVTAG` INFO field to phased records. Merging also enables this annotation on the affected records. | Flag [default: `false`] |
| --merge-mnv | Merge phased SNV-only blocks into MNV records. | Flag [default: `true`] |
| --merge-complex | Merge phased blocks that include indels into complex records. | Flag [default: `true`] |
| --keep-components | Keep the original component records alongside merged records. | Flag [default: `true`] |

### Filtering options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --include-filtered | Include filtered variants in the phasing analysis. | Flag [default: `false`] |
| --rescue-filtered | Phase PASS and non-PASS pairs and rescue non-PASS variants when they phase with a PASS variant. | Flag [default: `false`] |
| --skip-ins-snv | Skip insertion and SNV pairs. | Flag [default: `false`] |

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of worker threads. | Integer >= 0, where `0` uses available hardware threads [default: `1`] |
| --warn-as-error | Treat warning messages as errors. | Flag [default: `false`] |
