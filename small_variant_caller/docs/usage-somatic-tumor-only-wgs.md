# Call and filter somatic small variants using tumor-only WGS data

Create tumor-only candidates with the upstream caller and filter them with a tumor-only model.

## How it works

![Tumor-only variant filtering workflow](assets/tumor-only-wgs-workflow.svg)

- GATK `Mutect2` or Parabricks `mutectcaller` reads the Input BAM and Reference
  FASTA to generate the Assembly VCF and Assembly BAM.
- `filter_variants tumor-only-wgs` filters the Assembly VCF using the Assembly
  BAM and configured resources:
  - The Assembly BAM and Assembly VCF are read to compute BAM and VCF features,
        respectively.
  - The POPAF VCF, PON VCF, and ML model provide resources for feature
        extraction and model scoring.
  - Each variant allele in the VCF record is matched against the computed BAM
        and VCF features. Variants without matching features are designated `FAIL`
        in the FILTER column.
  - Hard filters are applied for alternate-read support and allele frequency;
        oversized indels are excluded.
  - The features for each remaining variant are converted into a numeric
        vector and scored by the selected tumor-only LightGBM model. The score
        determines model-based FILTER and annotation values.
  - Filtering can be parallelized and restricted to `--target-regions`;
        variants outside the selected regions remain in the output and are marked
        `FAIL`.
  - The output is a Filtered VCF that is coordinate-sorted, compressed, and
        indexed.
- Optionally, `phase_variants` reads the Filtered VCF, Assembly BAM, and
    Reference FASTA to produce a Phased VCF.
- The Filtered VCF can optionally be processed with
    `phase_variants tumor-only-wgs` to phase nearby variants using read-level
    evidence from the tumor BAM:
  - Biallelic variant records are read with nearby variants within
        `--max-phase-distance`. Filtered records are skipped unless
        `--include-filtered` or `--rescue-filtered` is enabled.
  - Reads that span both variants are counted and classified as cis or trans.
  - Phase blocks are created from pairwise results that meet the read-count
        and cis-fraction thresholds.
  - Phased records are annotated with `PGT`, `PID`, and `PS` FORMAT fields.
        Merged MNV or complex records can optionally be emitted, with component
        records marked or removed according to the merge options.

For tumor-only phasing, use a single-sample VCF. The command does not accept
`--tumor-sample-name`; it uses eligible reads with read-group (`RG`) tags
across the BAM's read groups, skipping reads without an `RG` tag and unmapped,
secondary, supplementary, duplicate, or QC-fail reads.

## Known limitations

- Supported library types: SBX-Duplex (SBX-D).
- Supported aligners: BWA for bundled pre-trained models used with FFPE and
  cell-line samples within the specific tumor-coverage ranges described in
  [Pre-trained model files](appendix.md#pre-trained-model-files).
  Performance is not guaranteed outside those ranges.
  Giraffe-aligned data require a compatible custom model
  (`--aligner custom --model PATH`) because
  `filter_variants tumor-only-wgs --aligner giraffe` is rejected.
- Input alignment BAMs for GATK `Mutect2` or Parabricks `mutectcaller` must be
  duplicate-marked, coordinate-sorted, indexed, and compatible with the caller
  reference and PON resource.
  Read Collapser `markdup` is an example of the required duplicate marking.
- Inter-consensus BAMs are not supported.
- `filter_variants tumor-only-wgs` accepts only GATK `Mutect2` or Parabricks
  `mutectcaller` BAM and VCF outputs for a single tumor sample. The BAM and
  caller reference must be indexed, and the VCF must be coordinate-sorted,
  bgzip-compressed, and indexed.
- The bundled pre-trained `filter_variants tumor-only-wgs` models require
  indexed population allele-frequency and panel-of-normals VCFs supplied with
  `--pop-af-vcf` and `--pon-vcf`.
- `filter_variants tumor-only-wgs --max-indel-size` excludes larger indels.
- `phase_variants tumor-only-wgs` does not accept `--tumor-sample-name`.
  It uses eligible reads with `RG` tags and skips reads without those tags or
  reads that are unmapped, secondary, supplementary, duplicate, or QC-fail.

## Example commands

{% stepper %}
{% step %}

### Generate candidate somatic calls

Use GATK `Mutect2` or NVIDIA Parabricks `mutectcaller` without a matched normal
to generate candidate variants for the `tumor-only-wgs` workflow.

Run GATK as follows:

```bash
gatk Mutect2 \
    --input INPUT.bam \
    --reference REFERENCE.fa \
    --output GATK_OUTPUT.vcf.gz \
    --bamout GATK_OUTPUT.bam \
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
    --max-mnp-distance 0 \
    -A AssemblyComplexity \
    -A TandemRepeat \
    --min-pruning 2 \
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
- `--max-mnp-distance 0` splits MNVs into SNVs for downstream SVC filtering.

#### `gatk Mutect2` inputs

Use a duplicate-marked BAM and a reference compatible with the PON used in
downstream filtering.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Tumor BAM | Duplicate-marked BAM for the tumor-only call. | `--input` | Yes |
| Reference FASTA | Reference used to align the tumor BAM. | `--reference` | Yes |

#### `gatk Mutect2` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered tumor-only candidate calls. | `gatk Mutect2 --output` |
| BAM-out alignment | Realigned alignment used for feature extraction. | `gatk Mutect2 --bamout` |

Run NVIDIA Parabricks as follows:

```bash
pbrun mutectcaller \
    --ref REFERENCE.fa \
    --in-tumor-bam INPUT.bam \
    --tumor-name TUMOR_SAMPLE_NAME \
    --out-vcf PARABRICKS_OUTPUT.vcf.gz \
    --mutect-bam-output PARABRICKS_OUTPUT.bam \
    --num-htvc-threads 32 \
    --minimum-mapping-quality 1 \
    --min-base-quality-score 35 \
    --f1r2-median-mq 1 \
    --base-quality-score-threshold 35 \
    --allow-non-unique-kmers-in-ref \
    --enable-dynamic-read-disqualification-for-genotyping \
    --recover-all-dangling-branches \
    --genotype-germline-sites \
    --initial-tumor-lod -5 \
    --tumor-lod-to-emit -5 \
    --pruning-lod-threshold -9 \
    --active-probability-threshold 0.00005 \
    --max-mnp-distance 0 \
    --mutectcaller-options '-A AssemblyComplexity -min-dangling-branch-length 0 -max-reads-per-alignment-start 0' \
    --filter-reads-too-long

samtools index PARABRICKS_OUTPUT.bam
bcftools index --tbi PARABRICKS_OUTPUT.vcf.gz
```

**Important notes:**

- The GATK command uses `AssemblyComplexity` and `TandemRepeat` annotations for
    SVC model features. The current NVIDIA Parabricks `mutectcaller` documentation
    lists `AssemblyComplexity`, but does not list `TandemRepeat`, among the
    annotations accepted through `--mutectcaller-options`.
- Validate the Parabricks annotation set against the GATK recipe before
    treating the outputs as equivalent.

See the [NVIDIA Parabricks Mutectcaller user guide](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/mutectcaller)
for other parameters.

#### `pbrun mutectcaller` inputs

Use a duplicate-marked BAM and a reference compatible with the PON used in
downstream filtering.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Tumor BAM | Duplicate-marked BAM for the tumor-only call. | `--in-tumor-bam` | Yes |
| Reference FASTA | Reference used to align the tumor BAM. | `--ref` | Yes |
| Tumor sample name | Sample identifier used by Parabricks. | `--tumor-name` | Yes |

#### `pbrun mutectcaller` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered tumor-only candidate calls. | `pbrun mutectcaller --out-vcf` |
| BAM-out alignment | Realigned alignment used for feature extraction. | `pbrun mutectcaller --mutect-bam-output` |
| BAM index | Index for the Parabricks BAM-out alignment. | `samtools index` |
| VCF index | Tabix index for the Parabricks candidate VCF. | `bcftools index --tbi` |

{% endstep %}
{% step %}

### Filter candidate somatic calls

Once candidate somatic calls have been generated with GATK `Mutect2` or `mutectcaller`,
use the `filter_variants` tool to filter them based on various criteria. The
following command automatically selects the bundled model that supports both
FFPE and cell-line data aligned using BWA.

```bash
filter_variants tumor-only-wgs \
    --bam-input MUTECT2_BAMOUT.bam \
    --vcf-input MUTECT2_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --pop-af-vcf POPAF.vcf.gz \
    --pon-vcf PON.vcf.gz \
    --aligner bwa \
    --sample-type auto-detect \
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

| Sample type | Bundled BWA model |
|:---|:---|
| FFPE | `/resources/model-tumor-only-wgs-ffpe-bwa.txt.gz` |
| Cell line | `/resources/model-tumor-only-wgs-cell-line-bwa.txt.gz` |

Cell line models were trained only on cell line samples, while FFPE models were trained on a combination of FFPE and cell-line samples.

See [Pre-trained model files](appendix.md#pre-trained-model-files) for training
details.

For custom aligners or when using a pre-trained model not included in the bundle, specify `--aligner custom` and provide the path to the model with `--model`. `--sample-type` is ignored when `--model` is explicitly provided.

```bash
filter_variants tumor-only-wgs \
    --bam-input GATK_OUTPUT.bam \
    --vcf-input GATK_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --aligner custom \
    --model /path/to/model.txt.gz \
    --pop-af-vcf POPAF.vcf.gz \
    --pon-vcf PON.vcf.gz \
    --output-dir /PATH/TO/OUTPUT/DIRECTORY \
    --vcf-output FILTER_VARIANTS.vcf.gz \
    --threads 16
```

**Important notes:**

- The bundled models were trained within specific tumor and (if applicable) normal coverage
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
- `--target-regions PATH` can be used to specify a target region BED file. Records outside those regions remain in the output and are marked `FAIL`. An empty optional BED resource is treated as absent and produces a warning. Reference FASTA files and their indexes remain required to be non-empty.
- `--vcf-output PATH` specifies the path for the filtered output VCF file. It defaults to `output.vcf.gz` in the output directory.
- `--output-metrics PATH` specifies a custom path for the summary metrics file. It defaults to `metrics/metrics.tsv` in the output directory.

#### `filter_variants tumor-only-wgs` inputs

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Candidate VCF | GATK `Mutect2` tumor-only candidate calls. | `--vcf-input` | Yes |
| BAM-out alignment | GATK `Mutect2` realigned BAM used for feature extraction. | `--bam-input` | Yes |
| Reference FASTA | Indexed reference used to create the caller outputs. | `--genome` | Yes |
| Population-AF VCF | Indexed population allele-frequency resource. | `--pop-af-vcf` | Required with bundled models; otherwise conditional on the model feature schema |
| Panel-of-normals VCF | Indexed PON resource. | `--pon-vcf` | Required when the selected model uses PON features |
| Custom model | Model file for custom model selection. | `--model` | No; required when `--aligner custom` is selected |

Provide a panel-of-normals VCF with `--pon-vcf`. See
[Create a panel of normals for tumor-only filtering](usage-panel-of-normals.md)
for guidance on preparing a PON VCF. A PON is required when the selected scoring schema uses
PON-derived features.

`--pop-af-vcf` is required with a bundled model; custom models trained without
the `popaf` feature can omit it. The gnomAD population allele frequency VCF
is available at [af-only-gnomad.hg38.vcf.gz](https://console.cloud.google.com/storage/browser/_details/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz;tab=live_object). Use a duplicate-marked caller BAM and a reference
compatible with the PON, as described for candidate generation above.

The `--aligner` option accepts `bwa` or `custom`; the CLI rejects
`--aligner giraffe`. By default, `--sample-type auto-detect` selects a bundled
BWA model using the inferred sample type when `--model` is omitted. Use
`--sample-type ffpe` or `--sample-type cell-line` when automatic classification
is not appropriate. A custom model is selected via `--aligner custom --model PATH`;
do not use `--aligner giraffe --model PATH`.

If an input model file is empty, LightGBM validation and scoring are skipped.
Candidate VCF variants are still written with a `FAIL` FILTER status, and the
QC metrics file is written with `has_pass_variant=false`.

#### `filter_variants tumor-only-wgs` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Filtered somatic VCF | Indexed VCF with tumor-only filters and model annotations. | `filter_variants tumor-only-wgs --vcf-output` |
| Filtering metrics | Summary metrics at `metrics/metrics.tsv` in the output directory. | `filter_variants tumor-only-wgs` |

The output VCF uses a single-sample somatic model and requires the indexed PON VCF used by its scoring schema. See [tumor-only-wgs output fields and FILTER tags](file-formats.md#tumor-only-wgs) in the file formats page.

{% endstep %}
{% step %}

### Phase filtered calls

After filtering, `phase_variants tumor-only-wgs` can phase nearby records from a
single-sample VCF and BAM. It does not accept `--tumor-sample-name`; it uses
eligible reads with an `RG` tag across the BAM's read groups, skipping reads
without an `RG` tag and unmapped, secondary, supplementary, duplicate, or
QC-fail reads.

```bash
phase_variants \
    tumor-only-wgs \
    --bam-input MUTECT2_BAMOUT_1.bam MUTECT2_BAMOUT_2.bam \
    --vcf-input SVC_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --output-dir phased \
    --vcf-output PHASED_OUTPUT.vcf.gz
```

[phase_variants CLI reference](cli-reference-phase-variants.md) for supported
options.

#### `phase_variants tumor-only-wgs` inputs

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Indexed BAM | Tumor BAM output from GATK `Mutect2`. | `--bam-input` | Yes |
| Filtered VCF | SVC-filtered single-sample call set. | `--vcf-input` | Yes |
| Reference FASTA | Indexed reference used to construct merged alleles. | `--genome` | Yes |

#### `phase_variants tumor-only-wgs` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Phased VCF | Phasing annotations and optional merged MNV/complex records. | `phase_variants tumor-only-wgs --vcf-output` |

{% endstep %}
{% endstepper %}

## Tips for analysis

- Review the filter tags and `metrics/metrics.tsv` together when assessing the
filtered call set.
- Use [detect_sample_type](cli-reference-detect-sample-type.md) to
inspect automatic FFPE/cell-line classification.
