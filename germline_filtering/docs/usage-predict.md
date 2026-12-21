# Apply a model to a sample

The `predict` subcommand applies trained models to a single sample and produces a filtered, germline/somatic-tagged variant set for downstream somatic analysis.
It takes the sample's VCF and SEG files directly (no JSON config).
SNVs are scored by the SNV model and indels by the indel model.

## How it works

![Predict workflow](assets/predict-workflow.svg)

1. Parse the sample VCF and SEG; drop records below `--min-tumor-depth` and featurize the rest into a
   31-feature vector. The model uses 23 features for prediction; the remaining 8 are retained for output and
   bookkeeping.
2. Route each variant to the model matching its type and score it, producing a germline probability.
3. Apply a fixed candidate-tier cutoff shared by SNVs and indels, and a fixed `0.05` cutoff for the population-known tier.
4. Apply the two deterministic overrides (AF, then POPAF) to reclassify model-somatic calls as germline where their cutoffs are met (disabled by default).
5. Write the prediction CSV and the tagged VCF, plus per-sample QC metrics.

For the exact override cutoffs, see [Classification overrides](appendix.md#classification-overrides).

## Known limitations

- Germline Variant Filtering supports tumor-only research analysis and has been tested only on whole-genome sequencing (WGS) FFPE samples.
  WES and target-enrichment prediction are outside the tested scope and require independent evaluation.
- Prediction requires a VCF and a genome-wide SEG file produced by Copy Number Caller (CNC) for the same sample and reference build.
  The documented test data and shipped-model validation use GRCh38.
  Alternate reference builds require independent validation, and the VCF and SEG must use the same build.
- The input VCF must provide `FORMAT/DP` and `FORMAT/AF` values.
- Multi-sample VCFs must include `##tumor_sample=<sample_id>` matching a sample column, while single-sample VCFs can fall back to their only sample column.
- Callable prediction records should use `FILTER=PASS`; records with other filters are not scored, although `--emit-all` can preserve them in the output.
- The SEG input must be genome-wide and provide copy-number, purity, ploidy, and allelic-evidence fields.
  See [SEG file](file-formats.md#seg-file) for the required headers.
  Missing segments, missing BAF evidence, or an untrustworthy copy-number state can produce `nocall_segment_missing` or `ambiguous_cna`, and those records are excluded from both the final germline and somatic sets.
- The classifier uses separate SNV and indel models.
- Custom models must match the current feature schema, and shipped models are not general-purpose models for unvalidated sample types.
- Sex-chromosome variants are not scored by the model.
  PASS sex-chromosome records remain in the tagged VCF with an `unknown` status.
  CYP2D6/CYP2D7 and HLA/MHC variants may be scored, but are overridden to no-call statuses in the tagged VCF because alignments in these regions are unreliable.
  Their GRCh38 coordinates are hardcoded, so confirm the reference build before relying on those statuses.
- Purity above `0.95` yields `nocall_purity`; records with tumor `FORMAT/DP` below `--min-tumor-depth` (default `20`) are not scored and are marked `nocall_coverage` when emitted in the tagged VCF.
  Other input-quality conditions can also yield no-call or `unknown` statuses rather than a germline or somatic classification.
- `INFO/POPAF` is strongly recommended because it is a discriminative feature, but missing POPAF is supported and is not equivalent to a population frequency of zero.
- `--performance-metrics` is meaningful only for a labeled validation VCF containing both the supported germline labels and `FILTER=PASS` records.
  A raw tumor-only VCF cannot establish those performance metrics; see [Prediction performance TSV](metrics.md#prediction-performance-tsv).

## Example command

`--snv-model` and `--indel-model` are optional: when omitted, `predict` uses the models shipped with the tool, so the minimal invocation is:

```bash
germline_filtering predict \
  --vcf sample.vcf \
  --seg sample.seg \
  --output-prefix analysis_run
```

To use your own models instead, pass their paths explicitly:

```bash
germline_filtering predict \
  --vcf sample.vcf \
  --seg sample.seg \
  --snv-model my_experiment_snv_model.txt \
  --indel-model my_experiment_indel_model.txt \
  --output-prefix analysis_run \
  --min-tumor-depth 20
```

A model file may be plain text or gzip-compressed (*.gz*).

**Important notes:**

- Labels are optional for prediction; unlabeled tumor-only inputs work when candidate records carry `FILTER=PASS`.
- `--performance-metrics` requires a labeled validation VCF containing both truth-negative `FILTER=PASS` records and truth-positive `FILTER=germline` or `FILTER=germline;normal_artifact` records. Germline is the positive class and `PASS` is the negative class.
- A raw tumor-only VCF, where all real variants carry `FILTER=PASS`, does not provide the required truth labels. If either label group is absent, the command logs an error and skips only the performance metrics file; the tagged VCF, prediction CSV, and QC metrics are still written, and the run exits successfully. See [Prediction performance TSV](metrics.md#prediction-performance-tsv).

**Additional options:**

- `--snv-model` and `--indel-model`: Supply custom model files; otherwise, the bundled models are used.
- `--min-tumor-depth`: Change the minimum tumor read-depth threshold; the default is `20`.
- `--performance-metrics`: Request performance metrics when the input is a suitably labeled validation VCF.
- `--threads`: Set the number of worker threads; `0` uses all available hardware threads.
- `--no-qc-metrics`: Skip per-sample QC metrics.
- `predict --help-advanced`: Review model overrides, classification thresholds, output-path overrides, and other advanced controls.

For the complete list of parameters, see the [predict CLI reference](cli-reference-predict.md).

### `germline_filtering predict` inputs

The `predict` subcommand takes `--vcf` and `--seg` directly.

| Input | Description | CLI option | Required |
|:------|:------------|:-----------|:---------|
| VCF file | Input sample VCF. See [VCF file](file-formats.md#vcf-file). | `--vcf` | Yes. |
| SEG file | Input sample copy-number SEG. See [SEG file](file-formats.md#seg-file). | `--seg` | Yes. |

### `germline_filtering predict` outputs

Outputs are written using `--output-prefix`; the sample name is the final path component of that prefix.

| Output | Description |
|:-------|:------------|
| *\<output-prefix>_prediction.csv* | Variant classifications with probabilities. See [Prediction CSV](file-formats.md#prediction-csv). |
| *\<output-prefix>.vcf.gz* (with a *.tbi* index) | The germline/somatic-tagged VCF. See [Tagged VCF](file-formats.md#tagged-vcf). |
| *\<output-prefix-parent>/metric/\<sample>.tsv* | Per-sample QC metrics (enabled by default; pass `--no-qc-metrics` to skip). See [QC metrics TSV](metrics.md#qc-metrics-tsv). |
| *\<output-prefix-parent>/metric/\<sample>.performance.tsv* | Optional performance metrics (pass `--performance-metrics`) reporting specificity/false-positive-rate on truth-negative (`FILTER=PASS`) records; germline is the positive class. Not written if the input VCF lacks either required truth label (see Important notes above) -- the run still succeeds, only this file is skipped. |

## Tips for analysis

- **Use the tagged VCF for downstream somatic-only filtering.** Select the somatic variants with a standard `FILTER=PASS` query (for example, `bcftools view -f PASS`); germline-classified records (`FILTER=germline`, `high_af`, `common_germline`) and no-call/ambiguous records (`FILTER=nocall_*` / `ambiguous_cna`) are all excluded by that selection.
- **Read `INFO/GERMLINE_STATUS`** for the exact per-variant status (germline / somatic / an override / a no-call). No-call records are the loci the tool cannot trust and abstains on; see [No-call statuses](appendix.md#no-call-statuses).
- **Review classifications in context.** Use `INFO/GERMLINE_STATUS`, the prediction CSV probability, POPAF
  annotation, and [QC metrics](metrics.md) together when evaluating variants retained in the somatic set.
