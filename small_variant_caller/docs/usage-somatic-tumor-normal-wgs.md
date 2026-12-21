# Call and filter somatic small variants using tumor-normal WGS data

Create matched tumor-normal candidates with the upstream caller and filter them with the tumor-normal model.

## How it works

![Tumor-normal variant filtering workflow](assets/tumor-normal-wgs-variant-filtering.svg)

- GATK `Mutect2` or Parabricks `mutectcaller` reads the Tumor input BAM, Normal
  input BAM, and Reference FASTA to generate the Assembly VCF and Assembly BAM.
- `filter_variants tumor-normal-wgs` filters and re-genotypes the Assembly VCF
  using the Assembly BAM and configured resources:

  - The Reference FASTA, POPAF VCF, PON VCF, and ML model provide resources for
    feature extraction and model scoring.
  - Each variant allele in the VCF record is matched against the computed BAM
    and VCF features.
  - Variants without matching BAM and VCF features are designated `FAIL` in the
    FILTER column.
  - Before model scoring, hard filters are applied for tumor and normal read
    support, tumor allele frequency, and—when configured—tumor-to-normal depth
    ratio. Candidates that fail a hard filter do not pass based on the model
    score.
  - The computed features for each variant are converted into a numeric vector
    and scored by the LightGBM model generated in
    [train_model](usage-train-somatic-tumor-normal-wgs.md).
    - Based on the score, variants are designated PASS or FAIL in the FILTER
      column.
    - For germline variants, the genotype can also be re-assigned.
  - Variant filtering can be parallelized and restricted to target regions via
    the input BED file.
  - Parallelization uses [Taskflow](https://github.com/taskflow/taskflow),
    splitting work into per-region tasks that process only overlapping BAM and
    VCF records.
  - The output is a filtered and re-genotyped VCF file, which is
    coordinate-sorted, bgzip-compressed, and indexed.
  - Optionally, `phase_variants` reads the Filtered VCF, Assembly BAM, and
    Reference FASTA to produce a Phased VCF.

For how the model score is written to the output VCF as `PRED_ML`, `GQ`, and
`QUAL`, see
[Understanding PRED_ML, GQ, and QUAL](appendix.md#understanding-pred_ml-gq-and-qual-in-the-output-vcf).

The filtered VCF can be further processed with `phase_variants` to phase variants using read-level evidence from the input BAMs and determine whether nearby variants occur on the same or opposite haplotype. The phasing step works as follows:

- Bi-allelic variant records from the input VCF are read with nearby variants within `--max-phase-distance`; filtered records are skipped unless `--include-filtered` or `--rescue-filtered` is enabled.
- Reads that span both variants are counted and classified as cis or
  trans.
- Phase blocks are then created from pairwise results that meet the read-count and
  cis-fraction thresholds.
- Phased records are annotated with `PGT`, `PID`, and `PS` FORMAT fields, with merged MNV or complex records optionally emitted. If MNV or complex records are emitted their component records are either marked or removed according to the merge options.

## Known limitations

- Supported library types: SBX-Duplex (SBX-D).
- Supported aligners: BWA for bundled pre-trained models used with FFPE and
  cell-line samples within specific tumor and normal coverage ranges.
  Performance is not guaranteed outside those ranges. Giraffe-aligned data
  require a compatible custom model (`--aligner custom --model PATH`) because
  `filter_variants tumor-normal-wgs --aligner giraffe` is rejected.
- Input alignment BAMs for GATK `Mutect2` or Parabricks `mutectcaller` must be
  duplicate-marked, coordinate-sorted, indexed, and compatible with the
  matching indexed reference.
  Read Collapser `markdup` is an example of the required duplicate marking.
- Inter-consensus BAMs are not supported.
- `filter_variants tumor-normal-wgs` accepts only GATK `Mutect2` or Parabricks
  `mutectcaller` BAM and VCF outputs. The BAM must be indexed and contain read
  groups, and the VCF must be coordinate-sorted, bgzip-compressed, and indexed.
  The tumor read-group identifier must be supplied with
  `--tumor-sample-name`.
- The bundled pre-trained `filter_variants tumor-normal-wgs` models require
  indexed population allele-frequency and panel-of-normals VCFs supplied with
  `--pop-af-vcf` and `--pon-vcf`.
- `phase_variants tumor-normal-wgs` considers only bi-allelic records with
  reads that span both variants. Filtered records are skipped unless
  `phase_variants tumor-normal-wgs --include-filtered` or
  `--rescue-filtered` is enabled.

## Example commands

{% stepper %}
{% step %}

### Generate candidate somatic calls

Generate candidate variants from a matched tumor-normal pair with GATK `Mutect2`
or NVIDIA Parabricks `mutectcaller`.

Run GATK as follows:

```bash
gatk Mutect2 \
    -R REFERENCE.fa \
    -I TUMOR_ALIGNMENT.bam \
    -I NORMAL_ALIGNMENT.bam \
    --tumor TUMOR_SAMPLE_NAME \
    --normal NORMAL_SAMPLE_NAME \
    --output GATK_OUTPUT.vcf.gz \
    --bam-output GATK_OUTPUT.bam \
    --bam-writer-type CALLED_HAPLOTYPES \
    --native-pair-hmm-threads 4 \
    --min-base-quality-score 35 \
    --base-quality-score-threshold 35 \
    --minimum-mapping-quality 1 \
    --f1r2-median-mq 1 \
    --initial-tumor-lod -5 \
    --tumor-lod-to-emit -5 \
    --pruning-lod-threshold -9 \
    --max-reads-per-alignment-start 0 \
    --active-probability-threshold 0.00005 \
    --smith-waterman FASTEST_AVAILABLE \
    -A AssemblyComplexity \
    -A TandemRepeat \
    --normal-lod 2.2 \
    --min-pruning 2 \
    --max-mnp-distance 0 \
    --min-dangling-branch-length 0 \
    --allow-non-unique-kmers-in-ref true \
    --enable-dynamic-read-disqualification-for-genotyping true \
    --recover-all-dangling-branches true \
    --linked-de-bruijn-graph false \
    --pileup-detection false \
    --genotype-germline-sites true \
    --create-output-bam-index true \
    --create-output-variant-index true
```

**Important notes:**

- Use GATK `Mutect2` 4.3 or NVIDIA Parabricks `mutectcaller` 4.7.1. Other GATK
  versions can produce missing or incompatible VCF annotations that affect
  SVC filtering.
- `-A AssemblyComplexity` and `-A TandemRepeat` in the GATK `Mutect2` command
  produce additional VCF
  annotations for machine learning features in SVC.
- `--min-base-quality-score 35` and `--base-quality-score-threshold 35` use only
  concordant bases in duplex consensus reads.
- `--max-mnp-distance 0` splits MNVs into SNVs.
This is required to properly filter and re-genotype SNVs.

See the [GATK Mutect2 user guide](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2)
for other parameters.

#### `gatk Mutect2` inputs

Use duplicate-marked tumor and normal BAMs, such as Read Collapser `markdup`
outputs, not inter-consensus BAMs.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Tumor BAM | Duplicate-marked BAM from the tumor sample. | `-I` | Yes |
| Normal BAM | Duplicate-marked BAM from the matched normal sample. | `-I` | Yes |
| Reference FASTA | Reference used to align both BAMs. | `-R` | Yes |
| Tumor sample name | Tumor read-group/sample identifier. | `--tumor` | Yes |
| Normal sample name | Normal read-group/sample identifier. | `--normal` | Yes |

#### `gatk Mutect2` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered matched tumor-normal candidate calls. | `gatk Mutect2 --output` |
| BAM-out alignment | Realigned alignment used for feature extraction and phasing. | `gatk Mutect2 --bam-output` |

Run NVIDIA Parabricks as follows:

```bash
pbrun mutectcaller \
    --ref REFERENCE.fa \
    --in-tumor-bam TUMOR_ALIGNMENT.bam \
    --tumor-name TUMOR_SAMPLE_NAME \
    --in-normal-bam NORMAL_ALIGNMENT.bam \
    --normal-name NORMAL_SAMPLE_NAME \
    --mutect-bam-output PARABRICKS_OUTPUT.bam \
    --out-vcf PARABRICKS_OUTPUT.vcf.gz \
    --num-htvc-threads 32 \
    --minimum-mapping-quality 1 \
    --min-base-quality-score 35 \
    --f1r2-median-mq 1 \
    --base-quality-score-threshold 35 \
    --allow-non-unique-kmers-in-ref \
    --enable-dynamic-read-disqualification-for-genotyping \
    --recover-all-dangling-branches \
    --mutectcaller-options '-A AssemblyComplexity -min-dangling-branch-length 0 -max-reads-per-alignment-start 0' \
    --filter-reads-too-long \
    --active-probability-threshold 0.00005 \
    --pruning-lod-threshold -9 \
    --tumor-lod-to-emit -5 \
    --initial-tumor-lod -5 \
    --max-mnp-distance 0 \
    --genotype-germline-sites \
    --normal-lod 2.2

samtools index PARABRICKS_OUTPUT.bam
bcftools index --tbi PARABRICKS_OUTPUT.vcf.gz
```

**Important notes:**

- SVC was tested with NVIDIA Parabricks `mutectcaller` 4.7.1.
- The Parabricks command omits `--pileup-detection` to preserve the validated
  recipe; validate caller output before adding it.
- The current Parabricks documentation does not list `--min-pruning`; the
  command uses the Parabricks default.
- `--recover-all-dangling-branches` is a flag without a value in Parabricks,
  whereas GATK takes a Boolean value.

See the [NVIDIA Parabricks Mutectcaller user guide](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/mutectcaller)
for other parameters.

#### `pbrun mutectcaller` inputs

Use duplicate-marked tumor and normal BAMs, such as Read Collapser `markdup`
outputs, not inter-consensus BAMs.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Tumor BAM | Duplicate-marked BAM from the tumor sample. | `--in-tumor-bam` | Yes |
| Normal BAM | Duplicate-marked BAM from the matched normal sample. | `--in-normal-bam` | Yes |
| Reference FASTA | Reference used to align both BAMs. | `--ref` | Yes |
| Tumor sample name | Tumor read-group/sample identifier. | `--tumor-name` | Yes |
| Normal sample name | Normal read-group/sample identifier. | `--normal-name` | Yes |

#### `pbrun mutectcaller` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered matched tumor-normal candidate calls. | `pbrun mutectcaller --out-vcf` |
| BAM-out alignment | Realigned alignment used for feature extraction and phasing. | `pbrun mutectcaller --mutect-bam-output` |
| BAM index | Index for the Parabricks BAM-out alignment. | `samtools index` |
| VCF index | Tabix index for the Parabricks candidate VCF. | `bcftools index --tbi` |

{% endstep %}
{% step %}

### Filter candidate somatic calls

Once candidate somatic calls have been generated with `mutectcaller`, use the `filter_variants` tool to filter them based on various criteria. The following command automatically selects the bundled model that supports both FFPE and cell-line data aligned using BWA.

```shell
filter_variants tumor-normal-wgs \
    --bam-input GATK_OUTPUT.bam \
    --vcf-input GATK_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --pop-af-vcf POPAF.vcf.gz \
    --aligner bwa \
    --sample-type auto-detect \
    --tumor-sample-name TUMOR_SAMPLE_NAME \
    --output-dir /PATH/TO/OUTPUT/DIRECTORY \
    --vcf-output FILTER_VARIANTS.vcf.gz \
    --threads 16
```

**Notes on model selection:**

Pre-trained models are provided for BWA-aligned cell-line and FFPE samples.
When `--model` is omitted with `--aligner bwa`, the model is automatically selected based on the inferred sample type or an explicitly provided `--sample-type` (`ffpe` or `cell-line`). When the model is auto-selected, INDEL, and minimum allele frequency thresholds are also automatically set to the recommended values for the selected model.

Auto-detection uses the input VCF phred metric and the same classification
controls as `tumor-normal-wgs`.
Phred values at or below 42.5 select the FFPE model, and higher values select
the cell-line model.
If `--target-regions` is provided, only records overlapping the BED intervals
are evaluated and the BED interval length is used as the denominator length.
Otherwise, the denominator length is the sum of `##contig` lengths in the VCF
header, falling back to 3 Gbp when contig lengths are absent or sum to zero.

| Sample type | Aligner | Model file |
|:---|:---|:---|
| FFPE | BWA | `/resources/model-tumor-normal-wgs-ffpe-bwa.txt.gz` |
| Cell line | BWA | `/resources/model-tumor-normal-wgs-cell-line-bwa.txt.gz` |

Cell line models were trained only on cell line samples, while FFPE models were trained on a combination of FFPE and cell-line samples.

See [Pre-trained model files](appendix.md#pre-trained-model-files) for training
details.

For custom aligners or when using a pre-trained model not included in the bundle, specify `--aligner custom` and provide the path to the model with `--model`. `--sample-type` is ignored when `--model` is explicitly provided.

```bash
filter_variants tumor-normal-wgs \
    --bam-input GATK_OUTPUT.bam \
    --vcf-input GATK_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --aligner custom \
    --model /path/to/model.txt.gz \
    --pop-af-vcf POPAF.vcf.gz \
    --tumor-sample-name TUMOR_SAMPLE_NAME \
    --output-dir /PATH/TO/OUTPUT/DIRECTORY \
    --vcf-output FILTER_VARIANTS.vcf.gz \
    --threads 16
```

**Important notes:**

- The bundled models were trained within specific tumor and normal coverage
  ranges. Performance is not guaranteed outside those ranges. Train a custom
  model when the data fall outside them.
- Expand the following section for guidance on relaxing thresholds for catalog variants when using a catalog VCF with `--catalog-vcf`.

<details>

<summary>Relaxing thresholds for catalog variants</summary>

When a catalog VCF is supplied via `--catalog-vcf`, for example a variants VCF
from The Cancer Genome Atlas (TCGA), candidate variants that match a catalog
record are more likely to be true positives.
A catalog of recurrent TCGA somatic hotspots (GRCh38) is bundled with the tool
at `/resources/tcga_hotspots.vcf.gz` and can be passed directly to
`--catalog-vcf`.
For these variants, the standard thresholds can be relaxed to increase
sensitivity without applying the same permissiveness genome-wide:

- `--catalog-min-tumor-af` — relaxed minimum tumor allele frequency for catalog
  variants, which falls back to `--min-tumor-af`.
- `--catalog-snv-min-ml-score` — relaxed minimum ML score for catalog SNVs,
  which falls back to `--snv-min-ml-score`.
- `--catalog-indel-min-ml-score` — relaxed minimum ML score for catalog indels,
  which falls back to `--indel-min-ml-score`.

Each relaxed threshold applies only to variants flagged `in_catalog`, present in
the catalog VCF, and requires `--catalog-vcf`.
When a relaxed threshold is not specified, the corresponding standard threshold
is used, so behavior is unchanged unless you opt in.
There is no requirement that a relaxed threshold be lower than its standard
counterpart.
Values are only range-checked to `[0, 1]`.

For example, to recover low-AF TCGA hotspots while keeping the genome-wide
threshold strict:

```bash
filter_variants tumor-normal-wgs \
    ... \
    --catalog-vcf /resources/tcga_hotspots.vcf.gz \
    --min-tumor-af 0.05 \
    --catalog-min-tumor-af 0.02 \
    --snv-min-ml-score 0.03 \
    --catalog-snv-min-ml-score 0.01
```

</details>

**Additional options:**

- `--aligner custom --model PATH` selects a compatible custom model. `--sample-type` is ignored when `--model` is explicitly provided.
- `--snv-min-ml-score FLOAT` and `--indel-min-ml-score FLOAT` override the model-default minimum ML score thresholds for calling SNVs and indels as PASS, respectively.
- `--min-af FLOAT` overrides the model-specific minimum AF.
- `--target-regions PATH` can be used to specify a target region BED file. Records outside those regions remain in the output and are marked `FAIL`. An empty optional BED resource is treated as absent and produces a warning.
- `--vcf-output PATH` specifies the path for the filtered output VCF file. It defaults to `output.vcf.gz` in the output directory.
- `--output-metrics PATH` specifies a custom path for the summary metrics file. It defaults to `metrics/metrics.tsv` in the output directory.

#### `filter_variants tumor-normal-wgs` inputs

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| GATK `Mutect2` BAM-out alignment | BAM output from GATK `Mutect2` or Parabricks `mutectcaller`. | `--bam-input` | Yes |
| Candidate VCF | Candidate somatic calls from GATK `Mutect2` or Parabricks `mutectcaller`. | `--vcf-input` | Yes |
| Reference FASTA | Indexed reference matching the caller outputs. | `--genome` | Yes |
| Tumor sample name | Tumor read-group identifier in the BAM. | `--tumor-sample-name` | Yes |
| Population-AF VCF | Indexed population allele-frequency resource. | `--pop-af-vcf` | Required with bundled models; otherwise conditional on the model feature schema |
| Custom model | Model file for custom model selection. | `--model` | No; required when `--aligner custom` is selected |
| Target BED | Optional 0-based intervals restricting filtering. | `--target-regions` | No |

Set `--tumor-sample-name` to the tumor read-group identifier in the BAM.

`--pop-af-vcf` is required with a bundled model; custom models trained without
the `popaf` feature can omit it. The gnomAD population allele frequency VCF
is available at [af-only-gnomad.hg38.vcf.gz](https://console.cloud.google.com/storage/browser/_details/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz;tab=live_object)

A custom model must be compatible with the
feature schema and can be selected with `--aligner custom --model PATH`.
The `--aligner` option accepts `bwa` or `custom`; the CLI rejects
`--aligner giraffe`. By default, `--sample-type auto-detect` selects a bundled
BWA model using the inferred sample type when `--model` is omitted. Use
`--sample-type ffpe` or `--sample-type cell-line` when automatic detection is
not appropriate.

If an input model file is empty, LightGBM validation and scoring are skipped.
Candidate VCF variants are still written with a `FAIL` FILTER status, and the
QC metrics file is written with `has_pass_variant=false`.

#### `filter_variants tumor-normal-wgs` outputs

| Output              | Description                            |
|:--------------------|:---------------------------------------|
| *output.vcf.gz*     | Filtered output variant call VCF file  |
| *output.vcf.gz.tbi* | Filtered output variant call VCF index |
| *metrics/metrics.tsv* | Tab-separated summary metrics file   |

The output VCF uses a set of FILTER tags to describe the filtering status of
each record. See [FILTER tags in the tumor-normal-wgs output VCF](file-formats.md#filter-tags-in-the-tumor-normal-wgs-output-vcf)
in the file formats page. For the fields added or modified in the output VCF, see
[Added and modified fields in the output VCF](file-formats.md#tumor-normal-wgs)
in the file formats page.

{% endstep %}
{% step %}

### Phase filtered calls

```bash
phase_variants \
    tumor-normal-wgs \
    --bam-input MUTECT2_BAMOUT_1.bam MUTECT2_BAMOUT_2.bam \
    --vcf-input SVC_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --output-dir phased \
    --vcf-output PHASED_OUTPUT.vcf.gz \
    --tumor-sample-name TUMOR_READ_GROUP
```

**Important notes:**

- A GATK `Mutect2` BAM output file and the corresponding SVC filtered somatic VCF are required so that the read alignments and candidate records describe the same analysis.
- The default maximum phase distance is 10 bp, and the default minimum base
  quality is 23, matching the `filter_variants tumor-normal-wgs` setting.
- MNV and complex merging, and retention of component records, are enabled by
  default.

**Additional options:**

- Use `--include-filtered` to include filtered variants in phasing.
  Use `--rescue-filtered` when a filtered variant can be retained after it
  phases with a PASS variant.
- Use `--skip-ins-snv` to skip insertion and SNV pairs when those pairs produce
  unwanted phase relationships.

#### `phase_variants tumor-normal-wgs` inputs

After filtering, `phase_variants tumor-normal-wgs` can phase nearby biallelic
records using one or more BAMs. Supply the tumor read-group ID with
`--tumor-sample-name`.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Indexed BAM(s) | GATK `Mutect2` BAM-out files containing read-group tags. | `--bam-input` | Yes |
| Filtered VCF | SVC-filtered VCF containing the records to phase. | `--vcf-input` | Yes |
| Reference FASTA | Indexed reference used to construct merged alleles. | `--genome` | Yes |
| Tumor sample name | Tumor read-group identifier in the BAM. | `--tumor-sample-name` | Yes |

#### `phase_variants tumor-normal-wgs` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Phased VCF | Phasing annotations and optional merged MNV/complex records. | `phase_variants tumor-normal-wgs --vcf-output` |

{% endstep %}
{% endstepper %}

## Tips for analysis

- Review the filter tags and `metrics/metrics.tsv` together when assessing the
filtered call set.
- Use [detect_sample_type](cli-reference-detect-sample-type.md) to
inspect automatic FFPE/cell-line classification.

`detect_sample_type` estimates a phred-like metric from low-AF tumor SNVs. The
default denominator uses contig lengths from the VCF header, or 3 Gbp when
those lengths are unavailable; `--target-bed` restricts the estimate to a BED.
Values at or below `--max-ffpe-phred` are reported as `ffpe`, and higher values
as `cell-line`. The result is written to stdout and can drive explicit model
selection in a downstream run.

<details>

<summary>Relaxing thresholds for catalog variants</summary>

When a catalog VCF is supplied via `--catalog-vcf`, for example a variants VCF
from The Cancer Genome Atlas (TCGA), candidate variants that match a catalog
record are more likely to be true positives.
A catalog of recurrent TCGA somatic hotspots (GRCh38) is bundled with the tool
at `/resources/tcga_hotspots.vcf.gz` and can be passed directly to
`--catalog-vcf`.
For these variants, the standard thresholds can be relaxed to increase
sensitivity without applying the same permissiveness genome-wide:

- `--catalog-min-tumor-af` — relaxed minimum tumor allele frequency for catalog
  variants, which falls back to `--min-tumor-af`.
- `--catalog-snv-min-ml-score` — relaxed minimum ML score for catalog SNVs,
  which falls back to `--snv-min-ml-score`.
- `--catalog-indel-min-ml-score` — relaxed minimum ML score for catalog indels,
  which falls back to `--indel-min-ml-score`.

Each relaxed threshold applies only to variants flagged `in_catalog`, present in
the catalog VCF, and requires `--catalog-vcf`.
When a relaxed threshold is not specified, the corresponding standard threshold
is used, so behavior is unchanged unless you opt in.
There is no requirement that a relaxed threshold be lower than its standard
counterpart.
Values are only range-checked to `[0, 1]`.

For example, to recover low-AF TCGA hotspots while keeping the genome-wide
threshold strict:

```bash
filter_variants tumor-normal-wgs \
    ... \
    --catalog-vcf /resources/tcga_hotspots.vcf.gz \
    --min-tumor-af 0.05 \
    --catalog-min-tumor-af 0.02 \
    --snv-min-ml-score 0.03 \
    --catalog-snv-min-ml-score 0.01
```

</details>
