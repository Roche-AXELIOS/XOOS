# germline_filtering train CLI reference

## CLI options

Required parameters are shown in **bold**.
This command also accepts the common `-h, --help`, `--help-advanced`, `-v, --version`, and `-l, --log-level` options.

### Input options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--training-config** | Input JSON file listing the samples and their VCF/SEG inputs. The former `--input` name remains an alias. | Path to a *.json* file. |
| --min-tumor-depth | Minimum tumor read-depth threshold; variants below it are dropped before featurization. The former `--min-depth` name remains an alias. | Integer [default: `20`]. |

### Output options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| **--output-prefix** | Prefix used to derive default output filenames. Rejected if the final path component contains no alphanumeric character (e.g. empty, `.`, `..`, or whitespace-only). | Prefix string. |
| --qc-metrics / --no-qc-metrics / --metric / --no-metric | Write per-sample QC metrics to *\<output-prefix-parent>/metric/\<sample>.tsv*. | Flag (no value) [default: `--qc-metrics`]. |

### Training options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --seed | Random seed for reproducible shuffling and the train/validation split. | Integer [default: `0`]. |

### Advanced model-development options

| Parameter | Description | Value(s) |
|:---|:---|:---|
| --train-max-popaf | Drop training rows whose raw `INFO/POPAF` is at or above this value. | Float in `[0, 1]` [default: `0.00001`]. |
| --num-iterations | Set the maximum number of boosting iterations. Early stopping can finish training earlier. | Positive integer [default: `1000`]. |
| --balance | Enable LightGBM class balancing during training. | Flag (no value; disabled by default). |
| --popaf-blind | Prevent the model from splitting on the `popaf` feature. | Flag (no value; disabled by default). |
| --feature-matrix-output / --feature-file | Write the complete training feature matrix for inspection or offline analysis. | CSV path. |
| --early-stopping-rounds | Stop after this many validation iterations without improvement. Set to `0` to disable early stopping. | Non-negative integer [default: `50`]. |
| --snv-model | Override the output path for the trained SNV model. | File path. |
| --indel-model | Override the output path for the trained indel model. | File path. |

Run the following command for the complete option descriptions:

```bash
germline_filtering train --help-advanced
```
