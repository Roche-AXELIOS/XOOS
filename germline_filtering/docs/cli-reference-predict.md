# germline_filtering predict CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `--help-advanced`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--vcf** | Input VCF file for the sample. | Path to an existing *.vcf* or *.vcf.gz* file. |
| **--seg** | Input copy-number SEG file for the sample. | Path to an existing SEG file. |
| --min-tumor-depth | Minimum tumor read-depth threshold; variants below it are dropped before featurization. The former `--min-depth` name remains an alias. | Integer [default: `20`]. |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--output-prefix** | Prefix for output filenames; its final path component is used as the sample name, and the tagged VCF is written to *\<output-prefix>.vcf.gz*. Rejected if that final path component contains no alphanumeric character (e.g. empty, `.`, `..`, or whitespace-only). | Prefix string. |
| --emit-all / --no-emit-all | Emit every input record in the tagged VCF. Pass `--no-emit-all` to write only the original `PASS` records. See the [Tagged VCF](file-formats.md#tagged-vcf) section. | Flag (no value) [default: `--emit-all`]. |
| --qc-metrics / --no-qc-metrics / --metric / --no-metric | Write per-sample QC metrics to *\<output-prefix-parent>/metric/\<sample>.tsv*. | Flag (no value) [default: `--qc-metrics`]. |

### Default classification options

The default policy applies one fixed `--min-probability-score` cutoff of `0.96` to every sample, chosen from validation across multiple samples rather than estimated per sample (earlier per-sample estimators were found unreliable; see [Default threshold](appendix.md#default-threshold) for details).
Population-known variants (`INFO/POPAF >= 0.001`) use a separate, lower fixed cutoff of `0.05`, since they are germline with very high probability regardless of purity or copy number.

Use `--min-probability-score` to select a different candidate-tier cutoff instead of the default.

Run `germline_filtering predict --help-advanced` to see model overrides, the candidate-tier cutoff, the population-known POPAF boundary, output-path overrides, optional AF/POPAF rules, and `--performance-metrics` (an infrequently used, advanced-only option; see below).

### Performance options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --threads | Number of worker threads for prediction. The input VCF is partitioned into genomic regions that are extracted, scored, and tag-written in parallel, then concatenated in order. `1` uses the single-threaded path; `0` uses all available hardware threads. Decompressed VCF content is identical regardless of thread count. | Integer >= 0 [default: `1`]. |

### Advanced options (`--help-advanced`)

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --performance-metrics / --no-performance-metric | Write overall, SNV, and indel counts and rates for how truth-negative (`FILTER=PASS`) records were classified: correctly retained somatic (true negative) vs. incorrectly reclassified germline (false positive). Germline is the positive class; predict only scores `PASS` candidates, so truth-positive (germline-labeled) records are never scored and are not part of this measurement (reported informationally in the file's summary counts only). Requires a labeled validation VCF containing both `FILTER=PASS` and `FILTER=germline[;normal_artifact]` records; a Tumor-Only VCF (all `PASS`) logs an error and skips this file only -- the rest of predict's outputs are still written and the run still succeeds. | Flag (no value) [default: disabled]. |

### Other advanced options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --snv-model | Use a custom SNV model instead of the shipped model. | File path. |
| --indel-model | Use a custom indel model instead of the shipped model. | File path. |
| --prediction-file | Override the prediction CSV output path. | File path. |
| --min-popaf | Set the raw `INFO/POPAF` boundary between the candidate and population-known tiers. | Float in `[0, 1]` [default: `0.001`]. |
| --max-somatic-af | Reclassify model-somatic calls with tumor allele fraction at or above this value as `high_af`. Set to `1.0` to disable the override. | Float in `[0, 1]` [default: `1.0`, disabled]. |
| --common-germline-popaf | Reclassify model-somatic SNVs with `INFO/POPAF` at or above this value as `common_germline`. Set to `1.0` to disable the override. | Float in `[0, 1]` [default: `1.0`, disabled]. |
| --indel-common-germline-popaf | Set the independent `INFO/POPAF` cutoff for the indel population-frequency override. Set to `1.0` to disable it. | Float in `[0, 1]` [default: `1.0`, disabled]. |

Run `germline_filtering predict --help-advanced` for the complete option descriptions and defaults.
