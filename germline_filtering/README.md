# Germline Variant Filtering

> **Warning:** Germline Variant Filtering is for research use only.

## Guide contents

- [Overview](#overview): module purpose, example applications, and system requirements.
- Usage: guides on running the Germline Variant Filtering tool.
  - [Filter germline variants in tumor-only WGS data](docs/usage-predict.md): classify variants in a sample.
- CLI reference: detailed command-line options for each subcommand.
  - germline_filtering
    - [train](docs/cli-reference-train.md)
    - [predict](docs/cli-reference-predict.md)
- [File formats](docs/file-formats.md): input and output schemas.
- [Metrics](docs/metrics.md): reported metrics.
- [Troubleshooting](docs/troubleshooting.md): common issues and resolutions.
- Advanced usage: guides on advanced use cases.
  - [Train a model](docs/usage-train.md): build a classifier from labeled cohort data.
- [Appendix](docs/appendix.md): concepts, terminology, and model details.
- [Release notes](CHANGELOG.md): notable changes by version.

## Overview

Germline Variant Filtering classifies variants in tumor-only samples as likely germline or somatic for research analysis.
Removing likely germline variants helps downstream analyses focus on the somatic variant set.

The tool uses LightGBM gradient boosting to classify variants as germline or somatic.
Each variant becomes a 31-feature vector combining VCF evidence with copy-number context from a SEG file.
SNVs and indels are scored by separate models, and optional deterministic overrides can reclassify a model-somatic call as germline.

At a glance: **tumor-only VCF + copy-number SEG** → **[germline/somatic-tagged VCF](docs/file-formats.md#tagged-vcf)** (`predict`).

The module has distinct training and prediction workflows:

- **Train a model** builds SNV and indel models from labeled cohort data described by a JSON configuration.
- **Apply a model** uses trained or shipped models to classify variants in one sample and produce a tagged variant set.

See [Train a model](docs/usage-train.md) and [Apply a model](docs/usage-predict.md) for their separate workflows.

### Key features

- Separate SNV and indel models, each using 23 model features from a 31-feature matrix.
- Integration of tumor purity, ploidy, and copy-number alterations from the SEG file.
- Optional deterministic classification overrides.
- No-call statuses for loci with missing or ambiguous copy-number context or insufficient read depth.
- Multithreaded prediction with output identical regardless of thread count.
- Per-sample quality-control metrics and autosome-only filtering.

### Example applications

#### Filter germline variants from a tumor-only sample

- **Data type:** Tumor-only VCF with a matched copy-number SEG.
- **Objective:** Exclude likely germline variants from downstream research analysis of somatic calls using shipped models.
- **Usage:** See [Apply a model](docs/usage-predict.md).
- **Command:** `germline_filtering predict --vcf sample.vcf --seg sample.seg --output-prefix analysis_run`

#### Train a capture-specific classifier

- **Data type:** Labeled multi-sample cohort (VCF and SEG per sample) described by a JSON configuration.
- **Objective:** Build SNV and indel models tuned to a specific capture method.
- **Usage:** See [Train a model](docs/usage-train.md).
- **Command:** `germline_filtering train --input training_samples.json --output-prefix my_experiment`

### System requirements

| | Requirement |
|:--|:------------|
| CPU | Modern processor with multiple cores; prediction is multithreaded. |
| Memory | At least 16 GiB. |
| Software | Docker or an equivalent containerization environment. |
