# Train a model

The `train` subcommand builds a LightGBM classifier from labeled multi-sample data described by a JSON config.
The pipeline runs end to end from a single command; there is no separate feature-extraction or fitting step to invoke.
SNVs and indels are trained as separate models.

## How it works

![Train workflow](assets/train-workflow.svg)

1. Parse each sample's VCF (tumor `DP`/`AF`, `INFO/POPAF`, `FILTER` label) and SEG file (copy number, purity, ploidy). Records below `--min-tumor-depth` and records without a recognized `FILTER` label are dropped.
2. Turn each surviving variant into a 31-feature vector; 23 features are used to train the model, and the
   remaining 8 are retained for output and bookkeeping. The label is set from the `FILTER` value
   (0 = somatic, 1 = germline).
3. Split rows into SNV and indel subsets by variant ID; the remaining steps run once per subset.
4. Shuffle (seeded by `--seed`) and split 60% train / 40% validation, then boost up to `--num-iterations` with early stopping.
5. Serialize the SNV booster to the SNV model path and the indel booster to the indel model path.

For the fixed hyperparameters and POPAF-blind training, see
[Training internals](appendix.md#training-internals) and
[POPAF-blind training](appendix.md#popaf-blind-training) in the Appendix.

## Known limitations

- Training requires a JSON cohort containing one or more VCF and SEG pairs produced by Copy Number Caller (CNC), one pair per sample.
  The VCF and SEG inputs must use the same reference build and compatible sample and copy-number context.
- The VCF `FILTER` column provides the training truth.
  `PASS` is treated as somatic, while `germline` alone or with `normal_artifact` and/or `high_af` is treated as germline.
  Other filter combinations are skipped.
- Training removes records below `--min-tumor-depth` and trains separate SNV and indel models.
  Each model needs enough usable, correctly labeled examples after filtering, and the module does not specify a numeric minimum cohort or variant count.
- Training data must represent the intended assay, coverage, purity, and sample type.
  WGS FFPE is the tested scope; WES and target-enrichment training is technically supported but does not establish suitability without independent evaluation.
- A custom model must use compatible feature-generation conventions and the same reference and build assumptions as prediction.
  A model trained on one assay or feature layout is not guaranteed to transfer to another.
- The random seed makes the shuffle and train/validation split reproducible, but it does not compensate for biased, mislabeled, or nonrepresentative training data.
- Empty or severely filtered feature sets can cause training to fail after row filtering, and a successful training run is not an analytical-performance claim.
- `--popaf-blind` prevents the model from splitting on `popaf` during training.
  It does not enable prediction-time population-frequency overrides; those overrides are separate and disabled by default.

## Example command

```bash
germline_filtering train \
  --training-config training_samples.json \
  --output-prefix my_experiment
```

Advanced model paths and training controls are available through `train --help-advanced`.

```bash
germline_filtering train \
  --training-config cohort_training.json \
  --output-prefix cohort \
  --snv-model trained_snv_model.txt \
  --indel-model trained_indel_model.txt \
  --min-tumor-depth 30 \
  --seed 123
```

**Important notes:**

- Training uses a multi-sample cohort and builds separate SNV and indel models. Ensure that both classes have sufficient labeled, usable variants for each model after filtering; there is no documented numeric minimum cohort or variant count.
- The VCF `FILTER` values provide the training truth: `germline` or `germline;normal_artifact` means germline, and `PASS` means somatic. Use consistent, high-confidence labels from a matched-normal comparison, a germline database, or a curated truth set; mislabeled records become incorrect training examples.
- Records below `--min-tumor-depth` (default `20`) and records without a recognized truth label are dropped. Confirm that the cohort's coverage and VCF/SEG annotations leave enough records for training.
- Train separately for each library or capture method because WGS, WES, and targeted panels have different depth and allele-fraction distributions. Custom training on WES or target-enrichment data is supported, but the module has only been tested on WGS FFPE samples; independent evaluation is needed for other sample types.

**Additional options:**

- `--min-tumor-depth`: Adjust the read-depth threshold used to filter training variants.
- `--seed`: Set a reproducible shuffle and train/validation split.
- `--no-qc-metrics`: Skip per-sample QC metrics.
- `train --help-advanced`: Review model-path overrides and advanced training controls.

For the complete list of parameters, see the [train CLI reference](cli-reference-train.md).

### `germline_filtering train` inputs

The `train` subcommand reads a JSON configuration file listing the samples and their VCF/SEG inputs.

| Input | Description | CLI option | Required |
|:------|:------------|:-----------|:---------|
| JSON configuration file | Lists the samples and their VCF/SEG inputs. See [JSON configuration file](file-formats.md#json-configuration-file). | `--training-config` | Yes. |
| VCF files | One per sample, referenced from the JSON config. Each `FILTER` column must encode the germline/somatic truth. See [VCF file](file-formats.md#vcf-file) and [How to create these VCF files](file-formats.md#how-to-create-these-vcf-files). | `--training-config` | Yes; supplied through the configuration file. |
| SEG files | One per sample, referenced from the JSON config. See [SEG file](file-formats.md#seg-file). | `--training-config` | Yes; supplied through the configuration file. |

### `germline_filtering train` outputs

| Output | Description |
|:-------|:------------|
| *\<output-prefix>_snv_model.txt* | The trained LightGBM model for SNVs. See [Model files](file-formats.md#model-files). |
| *\<output-prefix>_indel_model.txt* | The trained LightGBM model for indels. See [Model files](file-formats.md#model-files). |
| *\<output-prefix-parent>/metric/\<sample>.tsv* | Per-sample QC metrics for each training sample (enabled by default; pass `--no-qc-metrics` to skip). See [QC metrics TSV](metrics.md#qc-metrics-tsv). |

## Tips for analysis

- **Inspect feature importance** in the console output to confirm the copy-number and population features are
  contributing as expected.
- **Review per-sample counts** in the [QC metrics](metrics.md) to identify samples that lose many variants during
  depth, label, sex-chromosome, or missing-feature filtering.
