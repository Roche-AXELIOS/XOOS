# Create a panel of normals for tumor-only filtering

Compute normal-sample BAM features and aggregate them into a panel-of-normals VCF before tumor-only filtering.

## How it works

![Panel-of-normals generation workflow](assets/panel-of-normals-workflow.svg)

First, run `compute_bam_features panel-of-normals` for each normal sample. The
command reads the normal Input BAM and Reference FASTA to produce one BAM
features table per sample, including per-allele features such as duplex allele
frequency and mean mapping quality.

Next, list the BAM features paths in a text file with one path per line and pass
that file to `generate_pon`. The command retains variants whose `duplex_af`
falls within the inclusive minimum and maximum thresholds and whose
`mapq_mean` meets the inclusive minimum. It aggregates retained variants
across the normal samples and writes an indexed PON VCF that can be supplied to
the tumor-only filtering workflow with `--pon-vcf`.

## Known limitations

- Supported library types and aligners: `generate_pon` does not select a
  library type or aligner. For use with `tumor-normal-wgs` or
  `tumor-only-wgs`, generate the PON from SBX-Duplex (SBX-D) data aligned with BWA to
  match the intended filtering data.
- Each normal-sample input alignment BAM supplied to
  `compute_bam_features panel-of-normals` must be duplicate-marked,
  coordinate-sorted, indexed, and use the same indexed reference as the
  feature-extraction run.
  Read Collapser `markdup` is an example of the required duplicate marking.
- Inter-consensus BAMs are not supported.
- The `generate_pon --feature-list` input must be a non-empty
  text file with one BAM-feature TSV path per normal sample, and each TSV must
  provide the fields required by `generate_pon`, including `chrom`, `pos`,
  `ref`, `alt`, `duplex_af`, and `mapq_mean`.
- `generate_pon --min-duplex-af`, `--max-duplex-af`, and
  `--min-mapq-mean` determine which variants are retained in the PON VCF.
  Changing these thresholds changes which variants enter the PON VCF.
- `generate_pon` aggregates normal-sample features into a
  filtering resource; it does not generate candidate calls or determine whether
  a tumor variant is somatic.

## Example commands

{% stepper %}
{% step %}

### Compute BAM features for each normal sample

```shell
compute_bam_features panel-of-normals \
  --genome REFERENCE.fa --bam-input NORMAL.bam --output-file normal_features.tsv
```

#### `compute_bam_features panel-of-normals` inputs

Use coordinate-sorted, indexed BAMs and a matching indexed reference FASTA.
Choose normal samples representative of the sequencing protocol and analysis
workflow used for production tumor samples.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Normal-sample BAM | Coordinate-sorted and indexed alignment for a normal sample. | `--bam-input` | Yes |
| Reference FASTA | Indexed reference matching the BAM alignment. | `--genome` | Yes |

#### `compute_bam_features panel-of-normals` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| BAM-feature TSV | Feature table for one normal sample. | `compute_bam_features panel-of-normals --output-file` |

{% endstep %}
{% step %}

### Aggregate features into a panel of normals

```shell
generate_pon --feature-list normal_feature_files.txt --output-file pon.vcf.gz
```

**Additional options:**

`generate_pon` accepts `--min-duplex-af`, `--max-duplex-af`, and
  `--min-mapq-mean` to set inclusive feature thresholds; `--threads` controls
  parallel processing.

#### `generate_pon` inputs

`--feature-list` must name a text file with one BAM-feature TSV path per normal
sample. Each feature table should contain `chrom`, `pos`, `ref`, `alt`,
`duplex_af`, and `mapq_mean`.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| BAM-feature list | Text file with one `compute_bam_features` TSV path per normal sample. | `--feature-list` | Yes |

#### `generate_pon` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Panel-of-normals VCF | Aggregated PON resource for tumor-only filtering; compressed output is indexed automatically. | `generate_pon --output-file` |

`generate_pon` retains variants within the inclusive
`--min-duplex-af`/`--max-duplex-af` range and at or above `--min-mapq-mean`.

{% endstep %}
{% endstepper %}

## Tips for analysis

Review the resulting PON VCF before using it as a filtering resource.
