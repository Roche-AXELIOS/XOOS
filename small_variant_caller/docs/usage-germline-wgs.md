# Call and filter germline small variants using WGS data

Generate a germline candidate call set with GATK `HaplotypeCaller`, then filter and re-genotype it with the germline model.

## How it works

![Germline variant filtering workflow](assets/germline-variant-filtering.svg)

- GATK `HaplotypeCaller` or Parabricks `haplotypecaller` reads the Input BAM and
  Reference FASTA to generate the Assembly VCF and Assembly BAM containing
  reads realigned to candidate haplotypes.
- `filter_variants germline-wgs` filters and re-genotypes the candidate calls
  in the Assembly VCF using the Assembly BAM and configured resources:
  - The Reference FASTA, POPAF VCF, Target BED, chrX/Y PAR BEDs, and SNV and
    Indel models provide the resources used for feature extraction and model
    scoring.
  - BAM and VCF features are computed in the same manner as
    `compute_bam_features` and `compute_vcf_features`.
  - Each variant allele in the VCF record is matched against the computed BAM
    and VCF features. Variants without matching features are designated `FAIL`
    in the FILTER column.
  - The features for each variant are converted into a numeric vector and
    scored by the selected LightGBM model. The score determines PASS or FAIL,
    and germline genotypes can be reassigned.
  - Filtering can be parallelized and restricted to `--target-regions`.
    Parallelization uses [Taskflow](https://github.com/taskflow/taskflow) to
    process overlapping BAM and VCF records in per-region tasks.
  - The output is a filtered and re-genotyped VCF that is coordinate-sorted,
    bgzip-compressed, and indexed.

The `--aligner`, `--library-type`, and `--model-type` options determine the
applicable pre-trained germline model and its settings.

## Known limitations

- Supported library types: SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and
  SBX-Fast.
- Supported aligners: BWA and Giraffe. Giraffe alignments are preferred because
  they yield much higher F1 scores than BWA alignments.
- Input alignment BAMs for GATK `HaplotypeCaller` or Parabricks `haplotypecaller` must be
  duplicate-marked, coordinate-sorted, indexed, and compatible with the
  reference used to generate the calls.
  Read Collapser `markdup` is an example of the required duplicate marking.
- Inter-consensus BAMs are not supported.
- `filter_variants germline-wgs` accepts only GATK `HaplotypeCaller` BAM and VCF
  outputs. The BAM must be indexed, and the VCF must be coordinate-sorted,
  bgzip-compressed, and indexed.
- In `filter_variants germline-wgs`, use `--aligner bwa` or `--aligner giraffe`
  to select a bundled model, or provide explicit SNV and indel models with
  `--aligner custom`.
- The `filter_variants germline-wgs` bundled models require an indexed
  population allele-frequency VCF.
  A custom model can omit this resource only when its feature schema does not
  use population allele frequency.

## Example commands

{% stepper %}
{% step %}

### Generate candidate germline calls

First, generate candidate germline calls with GATK `HaplotypeCaller`. The specific command depends on your library type and sequencing setup. The supported library types are SBX-Simplex (SBX-S), SBX-Duplex (SBX-D), and
SBX-FAST.

<details>
<summary>Duplex data (SBX-D and SBX-FAST adapters)</summary>

Use GATK `HaplotypeCaller` or NVIDIA Parabricks `haplotypecaller` to generate
inputs for duplex `germline-wgs` runs.
See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs)
for the corresponding `--library-type` values.

Run GATK as follows:

```bash
gatk HaplotypeCaller \
    -I ALIGNMENT.bam \
    -R REFERENCE.fa \
    --intervals TARGET.bed \
    -O GATK_OUTPUT.vcf.gz \
    -bamout GATK_OUTPUT.bam \
    --bam-writer-type CALLED_HAPLOTYPES \
    -A AssemblyComplexity \
    -A TandemRepeat \
    -RF MappingQualityReadFilter \
    --activeregion-alt-multiplier 5 \
    --adaptive-pruning true \
    --enable-dynamic-read-disqualification-for-genotyping true \
    --mapping-quality-threshold-for-genotyping 1 \
    --minimum-mapping-quality 1 \
    --min-base-quality-score 6 \
    --native-pair-hmm-threads 4 \
    --smith-waterman FASTEST_AVAILABLE \
    --max-mnp-distance 0 \
    --create-output-bam-index true \
    --create-output-variant-index true \
    --tmp-dir /PATH/TO/TEMP/DIRECTORY
```

**Important notes:**

- `-A AssemblyComplexity` and `-A TandemRepeat` in the GATK `HaplotypeCaller`
  command produce additional VCF
  annotations for machine learning features in SVC.
- `--min-base-quality-score 6` skips discordant bases in duplex consensus
  reads.
- `--activeregion-alt-multiplier 5` increases sensitivity.
  Omit this option for SBX-Simplex (SBX-S) data.
- `--max-mnp-distance 0` splits multi-nucleotide variants (MNVs) into SNVs.
  - This is required to properly filter and re-genotype SNVs.

See the [GATK HaplotypeCaller user guide](https://gatk.broadinstitute.org/hc/en-us/articles/9570334998171-HaplotypeCaller)
for other parameters.

Run NVIDIA Parabricks as follows:

```bash
pbrun haplotypecaller \
    --ref REFERENCE.fa \
    --in-bam ALIGNMENT.bam \
    --interval-file TARGET.bed \
    --out-variants PARABRICKS_OUTPUT.vcf.gz \
    --htvc-bam-output PARABRICKS_OUTPUT.bam \
    --min-base-quality-score 6 \
    --num-htvc-threads 32 \
    --mapping-quality-threshold-for-genotyping 1 \
    --minimum-mapping-quality 1 \
    --adaptive-pruning \
    --enable-dynamic-read-disqualification-for-genotyping \
    --filter-reads-too-long \
    --haplotypecaller-options '-A AssemblyComplexity -A TandemRepeat --activeregion-alt-multiplier 5'

samtools index PARABRICKS_OUTPUT.bam
bcftools index --tbi PARABRICKS_OUTPUT.vcf.gz
```

**Important notes:**

- NVIDIA Parabricks `haplotypecaller` documentation does not list an option
  equivalent to GATK `--max-mnp-distance 0`; validate the outputs before
  treating them as equivalent for downstream filtering.
- The Parabricks command requires `--filter-reads-too-long` for reads longer
  than 500 bp, which it cannot process.

See the [NVIDIA Parabricks HaplotypeCaller user guide](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/haplotypecaller)
for other parameters.

</details>
<details>
<summary>Simplex data (YS adapters)</summary>

Use GATK `HaplotypeCaller` or NVIDIA Parabricks `haplotypecaller` to generate
inputs for simplex `germline-wgs` runs.
See [Library types for germline WGS](appendix.md#library-types-for-germline-wgs)
for the corresponding `--library-type` value.

Run GATK as follows:

```bash
gatk HaplotypeCaller \
    -I ALIGNMENT.bam \
    -R REFERENCE.fa \
    --intervals TARGET.bed \
    -O GATK_OUTPUT.vcf.gz \
    -bamout GATK_OUTPUT.bam \
    -A AssemblyComplexity \
    -A TandemRepeat \
    -RF MappingQualityReadFilter \
    --adaptive-pruning true \
    --enable-dynamic-read-disqualification-for-genotyping true \
    --mapping-quality-threshold-for-genotyping 1 \
    --minimum-mapping-quality 1 \
    --min-base-quality-score 6 \
    --native-pair-hmm-threads 16 \
    --smith-waterman FASTEST_AVAILABLE \
    --create-output-bam-index true \
    --create-output-variant-index true
```

**Important notes:**

- Use a duplicate-marked BAM, such as a Read Collapser `markdup` output.

See the [GATK HaplotypeCaller user guide](https://gatk.broadinstitute.org/hc/en-us/articles/9570334998171-HaplotypeCaller)
for other parameters.

Run NVIDIA Parabricks as follows:

```bash
pbrun haplotypecaller \
    --ref REFERENCE.fa \
    --in-bam ALIGNMENT.bam \
    --out-variants PARABRICKS_OUTPUT.vcf.gz \
    --htvc-bam-output PARABRICKS_OUTPUT.bam \
    -G StandardAnnotation \
    -G StandardHCAnnotation \
    --num-gpus GPUS \
    --run-partition \
    --num-htvc-threads 6 \
    --min-base-quality-score 6 \
    --haplotypecaller-options '-A TandemRepeat -A AssemblyComplexity --adaptive-pruning --mapping-quality-threshold-for-genotyping 1 --minimum-mapping-quality 1 --enable-dynamic-read-disqualification-for-genotyping --filter-reads-too-long'

samtools index PARABRICKS_OUTPUT.bam
bcftools index --tbi PARABRICKS_OUTPUT.vcf.gz
```

**Important notes:**

- Use a duplicate-marked BAM, such as a Read Collapser `markdup` output.
- NVIDIA Parabricks `haplotypecaller` cannot process reads longer than 500 bp.
  Specify `--filter-reads-too-long` through `--haplotypecaller-options` to
  filter these reads and prevent errors.

See the [NVIDIA Parabricks HaplotypeCaller user guide](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/haplotypecaller)
for other parameters.

</details>

#### `GATK HaplotypeCaller` and Parabricks `haplotypecaller` inputs

Use a duplicate-marked BAM, such as a Read Collapser `markdup` output, not an
inter-consensus BAM.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Alignment BAM | Duplicate-marked input BAM. | GATK `-I`; Parabricks `--in-bam` | Yes |
| Reference FASTA | Reference used to align the input BAM. | GATK `-R`; Parabricks `--ref` | Yes |
| Target BED | Target intervals for candidate calling. | GATK `--intervals`; Parabricks `--interval-file` | Optional; used in the GATK and duplex Parabricks examples |

#### `GATK HaplotypeCaller` and Parabricks `haplotypecaller` outputs

| Output | Description |
|:---|:---|
| Candidate VCF | Candidate calls from the upstream caller. Produced by GATK `HaplotypeCaller` `-O` or Parabricks `haplotypecaller --out-variants`. |
| BAM-out alignment | Realigned alignment used for filtering. Produced by GATK `HaplotypeCaller` `-bamout` or Parabricks `haplotypecaller --htvc-bam-output`. |

{% endstep %}
{% step %}

### Filter candidate germline calls

Once candidate germline calls have been generated with GATK `HaplotypeCaller`, use the `filter_variants` tool to filter them based on various criteria:

```shell
filter_variants germline-wgs \
  --bam-input SAMPLE.bamout.bam --vcf-input SAMPLE.g.vcf.gz \
  --genome REFERENCE.fa --aligner bwa --pop-af-vcf POPULATION_AF.vcf.gz \
  --output-dir filtered --vcf-output SAMPLE.filtered.vcf.gz --threads 16
```

**Notes on model selection:**

Pre-trained models are provided for BWA-aligned and Giraffe-aligned SBX-D, SBX-S, and SBX-FAST samples. When `--model` is omitted, the model is automatically selected based on the inferred library type or an explicitly provided `--library-type` (`sbx-s`, `sbx-d`, or `sbx-fast`).

- Set `--aligner` to `bwa` or `giraffe` to select bundled models based on the aligner used for the input BAMs.

**Additional options:**

- Use `--target-regions` for focused filtering; variants outside the intervals
  remain in the output and are marked `FAIL`. An empty optional BED resource is treated as absent and produces a warning.
- Supply `--snv-model` and `--indel-model` to use custom models, including models trained with `train_model germline-wgs --model-type small`.
- Use `--vcf-output` to specify the path for the filtered output VCF file. It defaults to `output.vcf.gz` in the output directory.
- Use `--output-metrics` to specify a custom path for the summary metrics file.

See [filter_variants germline-wgs CLI reference](cli-reference-filter-variants-germline-wgs.md) for detailed command-line options of the `germline-wgs` subcommand.

#### `filter_variants germline-wgs` inputs

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Candidate VCF | GATK `HaplotypeCaller` candidate calls. | `--vcf-input` | Yes |
| BAM-out alignment | GATK `HaplotypeCaller` realigned BAM used for feature extraction. | `--bam-input` | Yes |
| Reference FASTA | Indexed reference matching the caller outputs. | `--genome` | Yes |
| Population-AF VCF | Indexed population allele-frequency resource. | `--pop-af-vcf` | Required with bundled germline models; otherwise conditional on the model feature schema |
| Target BED | Optional 0-based intervals restricting processing. | `--target-regions` | No |
| Custom models | Model files for custom SNV and indel models. | `--snv-model` and `--indel-model` | No; required when using custom models |

`--pop-af-vcf` is required when using a bundled germline model. Custom models
trained without the `popaf` feature can omit it. The gnomAD population allele frequency VCF
is available at [af-only-gnomad.hg38.vcf.gz](https://console.cloud.google.com/storage/browser/_details/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz;tab=live_object)

If an input model file is empty, LightGBM validation and scoring are skipped. Candidate VCF variants are still written with a `FAIL` FILTER status, and the QC metrics file is written with `has_pass_variant=false`.

#### `filter_variants germline-wgs` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Filtered germline VCF | Compressed, indexed VCF with filter, genotype, and model-score annotations. | `filter_variants germline-wgs --vcf-output` |
| Filtering metrics | Summary metrics at `metrics/metrics.tsv` in the output directory. | `filter_variants germline-wgs` |

The VCF contains `PRED_ML`, `GQ`, and `QUAL` annotations; see the
[output field definitions](file-formats.md#germline-wgs).

{% endstep %}
{% endstepper %}

## Tips for analysis

Review the FILTER, genotype, model-score annotations, and `metrics/metrics.tsv`
together when assessing the filtered call set.
