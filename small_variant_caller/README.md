# Small Variant Caller

## Guide contents

- **Usage** — guides for supported analysis workflows.
  - [Call and filter germline small variants using WGS data](docs/usage-germline-wgs.md).
  - [Call and filter mitochondrial small variants](docs/usage-germline-mitochondria.md).
  - [Call and filter somatic small variants using tumor-normal WGS data](docs/usage-somatic-tumor-normal-wgs.md).
  - [Call and filter somatic small variants using tumor-only WGS data](docs/usage-somatic-tumor-only-wgs.md).
- **CLI references** — complete option references for supported commands.
  - `filter_variants`: [germline-wgs](docs/cli-reference-filter-variants-germline-wgs.md), [germline-mitochondria](docs/cli-reference-filter-variants-germline-mitochondria.md), [tumor-normal-wgs](docs/cli-reference-filter-variants-tumor-normal-wgs.md), and [tumor-only-wgs](docs/cli-reference-filter-variants-tumor-only-wgs.md).
  - `train_model`: [germline-wgs](docs/cli-reference-train-model-germline-wgs.md), [tumor-normal-wgs](docs/cli-reference-train-model-tumor-normal-wgs.md), and [tumor-only-wgs](docs/cli-reference-train-model-tumor-only-wgs.md).
  - `compute_bam_features`: [germline-wgs](docs/cli-reference-compute-bam-features-germline-wgs.md), [germline-mitochondria](docs/cli-reference-compute-bam-features-germline-mitochondria.md), [tumor-normal-wgs](docs/cli-reference-compute-bam-features-tumor-normal-wgs.md), and [tumor-only-wgs](docs/cli-reference-compute-bam-features-tumor-only-wgs.md).
  - `compute_vcf_features`: [germline-wgs](docs/cli-reference-compute-vcf-features-germline-wgs.md), [germline-mitochondria](docs/cli-reference-compute-vcf-features-germline-mitochondria.md), [tumor-normal-wgs](docs/cli-reference-compute-vcf-features-tumor-normal-wgs.md), and [tumor-only-wgs](docs/cli-reference-compute-vcf-features-tumor-only-wgs.md).
  - [phase_variants](docs/cli-reference-phase-variants.md), [generate_pon](docs/cli-reference-generate-pon.md), [vcf_to_bed](docs/cli-reference-vcf-to-bed.md), [detect_sample_type](docs/cli-reference-detect-sample-type.md), and [features_to_vcf](docs/cli-reference-features-to-vcf.md).
- [File formats](docs/file-formats.md): configuration JSON keys and output VCF
  field definitions, model-feature schemas, and SHAP TSV schemas.
- [Troubleshooting](docs/troubleshooting.md): common issues and resolutions.
- **Advanced usage** — guides for model training and panel-of-normals generation.
  - [Train germline WGS models](docs/usage-train-germline-wgs.md).
  - [Train somatic tumor-normal WGS models](docs/usage-train-somatic-tumor-normal-wgs.md).
  - [Train somatic tumor-only WGS models](docs/usage-train-somatic-tumor-only-wgs.md).
  - [Create a panel of normals for tumor-only filtering](docs/usage-panel-of-normals.md).
- [Appendix](docs/appendix.md): concepts, terminology, pre-trained models, and
  output-field definitions.
- [Release notes](CHANGELOG.md): notable changes by version.

## Overview

The Small Variant Caller (SVC) filters and re-genotypes candidate single
nucleotide variants (SNVs) and short insertions and deletions (indels, up to
50 bp) produced by an upstream caller such as GATK.
It applies pre-trained machine learning (ML) models to separate real variants
from sequencing and alignment artifacts, so downstream analysis works from a
higher-confidence call set.

At a glance: **candidate VCF + aligned BAM + reference genome** → **filtered,
re-genotyped VCF**.

![Introduction](docs/assets/introduction.svg)

SVC does not discover variants itself.
It consumes the candidate calls of an upstream variant caller, GATK
HaplotypeCaller for germline data and GATK Mutect2 for somatic and
mitochondrial data, together with the aligned reads and the reference genome,
then decides which candidates to keep and, for germline data, what genotype to
assign.
The decision is made by
[LightGBM](https://lightgbm.readthedocs.io/en/latest/index.html)
gradient-boosted decision-tree models trained on labeled truth data.

Filtering uses features computed from both the reads (BAM) and the candidate
calls (VCF).
`compute_bam_features` and `compute_vcf_features` produce those features as
tabular files, `train_model` fits models to them against a truth VCF, and
`filter_variants` applies the trained models to a new sample.
The four workflow commands share a common set of use-case subcommands so the
same feature definitions and model layout are used end to end.
For tumor-only WGS, `compute_bam_features panel-of-normals` and `generate_pon`
build the PON VCF used during feature extraction and filtering.

SVC ships nine commands:

- `filter_variants` — apply models to a call set.
- `phase_variants` — phase nearby variants from aligned reads and optionally
  merge phased variants.
- `train_model` — train new models.
- `compute_bam_features` — extract the ML features used for training from BAM.
- `compute_vcf_features` — extract the ML features used for training from VCF.
- `generate_pon` — aggregate normal-sample BAM features into a PON VCF.
- `vcf_to_bed` — turn variant positions into a BED file.
- `detect_sample_type` — infer FFPE vs cell-line sample type from a
  tumor-normal VCF.
- `features_to_vcf` — turn a BAM features TSV into an indexed single-sample VCF.

For the meaning of SNV, indel, germline variant, genotype, and other domain
terms, see [Concepts and terminology](docs/appendix.md#concepts-and-terminology).

Expand the sections below for help choosing a use case and for how the output
score fields are set:

<details>

<summary>Choosing a use case</summary>

- **germline-wgs** — whole-genome germline calling. See [Library types for
  germline WGS](docs/appendix.md#library-types-for-germline-wgs) for
  the supported SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and SBX-Fast library
  types and `--library-type` behavior. To use bundled models, also set `--aligner` to
  `bwa` or `giraffe`; the default `custom` aligner requires explicit model
  paths. `--model-type` selects the bundled model family and defaults to
  `large`.
- **germline-mitochondria** — mitochondrial variant filtering from GATK Mutect2
  mitochondria-mode calls. See [Library types for
  germline WGS](docs/appendix.md#library-types-for-germline-wgs) for the supported SBX-Duplex (SBX-D), and SBX-Fast library
  types.
- **tumor-normal-wgs** — somatic calling from a matched tumor and normal pair,
  using the normal to suppress germline and artifact calls.
- **tumor-only-wgs** — somatic whole-genome calling without a matched normal,
  using a Panel of Normals to model recurrent background variants.

</details>

<details>

<summary>How PRED_ML, GQ, and QUAL are set</summary>

The output VCF records the model score and, for germline data, the genotype
quality derived from it.
The exact meaning of `PRED_ML`, `GQ`, and `QUAL` depends on the use case.
See
[Understanding PRED_ML, GQ, and QUAL](docs/appendix.md#understanding-pred_ml-gq-and-qual-in-the-output-vcf)
for the per-use-case definitions.

</details>

### Example applications

Expand each example below for a representative scenario, its objective, the
command to run, and a link to the matching usage section:

<details>

<summary>Germline whole-genome</summary>

- **Data type:** single-sample germline WGS; GATK HaplotypeCaller calls.
- **Objective:** remove artifacts and re-genotype germline SNVs and indels.
- **Command:** `filter_variants germline-wgs`

See [filter_variants germline-wgs usage](docs/usage-germline-wgs.md).

</details>

<details>

<summary>Germline mitochondria</summary>

- **Data type:** mitochondrial reads; GATK Mutect2 mitochondria-mode calls.
- **Objective:** filter candidate mitochondrial variants.
- **Command:** `filter_variants germline-mitochondria`

See [filter_variants germline-mitochondria usage](docs/usage-germline-mitochondria.md).

</details>

<details>

<summary>Tumor-normal whole-genome</summary>

- **Data type:** matched tumor and normal WGS; GATK Mutect2 calls.
- **Objective:** call somatic SNVs and indels, using the normal to suppress
  germline and artifact calls.
- **Command:** `filter_variants tumor-normal-wgs`

See [filter_variants tumor-normal-wgs usage](docs/usage-somatic-tumor-normal-wgs.md).

</details>

<details>

<summary>Tumor-only whole-genome</summary>

- **Data type:** tumor-only WGS; GATK Mutect2 calls.
- **Objective:** call somatic SNVs and indels without a matched normal, using a
  Panel of Normals to suppress recurrent background variants.
- **Command:** `filter_variants tumor-only-wgs`

See [filter_variants tumor-only-wgs usage](docs/usage-somatic-tumor-only-wgs.md).

</details>

<details>

<summary>Panel of Normals generation</summary>

- **Data type:** aligned normal-sample WGS BAM files.
- **Objective:** aggregate recurrent background variants across normal samples
  into a PON VCF for tumor-only WGS filtering.
- **Command:** `compute_bam_features panel-of-normals`, followed by
  `generate_pon`.

See [Generate a panel of normals](docs/usage-panel-of-normals.md).

</details>

### System requirements

|        | Requirements                                                                                    |
|:--------|:-------------------------------------------------------------------------------------------------|
| CPU    | Utilization scales well up to 32 cores on a modern (4th Gen Intel Xeon or 4th Gen AMD EPYC) CPU |
| Memory | At least 32 GiB with 16 threads, memory usage scales with number of threads specified           |
