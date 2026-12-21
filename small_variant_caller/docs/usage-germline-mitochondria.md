# Call and filter mitochondrial small variants

Apply mitochondrial filtering to candidate calls produced by the mitochondrial calling workflow.

This mode is normally run after the xoosnf mitochondrial calling workflow. If
Giraffe alignments are used, the mitochondrial BAM post-process module can
recover reads misaligned to nuclear mitochondrial segments before filtering.

## How it works

![Mitochondrial variant filtering workflow](assets/germline-mitochondria-workflow.svg)

- GATK `Mutect2` or Parabricks `mutectcaller` reads the Input BAM and Reference
  FASTA to generate the Assembly VCF and Assembly BAM.
- `filter_variants germline-mitochondria` filters and re-genotypes the Assembly
  VCF using the Assembly BAM and configured thresholds:
  - Records below `--min-af` are tagged `low_af`, and records below `--min-dp`
    are tagged `low_dp`.
  - When `--blocklist-bed` is provided, records whose zero-based start
    position is inside a listed half-open BED interval receive the additive
    `blocklist` FILTER tag and cannot remain `PASS`.
  - Genotypes are assigned from allele frequency. Variants at or above
    `--min-hom-alt-af` are genotyped as homozygous ALT (`1/1`).
  - The output is a filtered mitochondrial VCF and filtering metrics.

The BAM and reference used for filtering must correspond to the
candidate-calling run.

## Known limitations

- Supported library types: SBX-Duplex (SBX-D) and SBX-Fast.
- Supported aligners: BWA and Giraffe. For Giraffe-aligned BAMs, use the
  `bam-post-processing` module before calling to recover reads that may have
  originated from mitochondrial DNA but initially aligned to nuclear
  mitochondrial segments (NuMTs).
- Input alignment BAMs for GATK `Mutect2` or Parabricks `mutectcaller` must be
  duplicate-marked, coordinate-sorted, indexed, and use the indexed reference
  from candidate generation.
  Read Collapser `markdup` is an example of the required duplicate marking.
- Inter-consensus BAMs are not supported.
- `filter_variants germline-mitochondria` accepts only GATK `Mutect2` or
  Parabricks `mutectcaller` BAM and VCF outputs. The BAM must be indexed, and
  the VCF must be coordinate-sorted, bgzip-compressed, and indexed.
- `filter_variants germline-mitochondria` uses allele-frequency and depth
  thresholds tuned using SBX-Duplex data.
- Filtering with a different BAM or reference can make the computed features
  inconsistent with the candidate VCF.
- `filter_variants germline-mitochondria` assigns genotypes from allele
  frequency rather than an ML model.
- Calls in the bundled mitochondrial blocklist can be unreliable.
  Supplying the blocklist BED adds a `blocklist` FILTER tag, but does not remove
  those records from the output VCF.

## Example commands

{% stepper %}
{% step %}

### Generate candidate mitochondrial calls

Use GATK `Mutect2` or NVIDIA Parabricks `mutectcaller` in mitochondria mode to
generate candidate mitochondrial variants.
The input BAM file to GATK `Mutect2`/`mutectcaller` is either the output from
[mitochondrial bam_post_processing steps](../../bam_post_process/README.md)
run on an input Giraffe BAM or a BWA-aligned BAM.

Run GATK as follows:

```bash
gatk Mutect2 \
    -I INPUT.bam \
    -O GATK_OUTPUT.vcf.gz \
    -R REFERENCE.fa \
    --mitochondria-mode \
    -L chrM \
    --native-pair-hmm-threads 10 \
    --bamout GATK_OUTPUT.bam \
    --bam-writer-type CALLED_HAPLOTYPES \
    --max-mnp-distance 0 \
    --min-base-quality-score 23 \
    -RF MappingQualityReadFilter \
    --minimum-mapping-quality 1 \
    --create-output-bam-index true \
    --create-output-variant-index true
```

**Important notes:**

- The germline mitochondria workflow currently supports duplex data only.
- `--mitochondria-mode` enables the GATK `Mutect2` preset tuned for high-depth
  mitochondrial DNA.
- `-L chrM` restricts calling to the mitochondrial contig.
  Adjust the contig name to match the reference, for example, `chrM`.
- The input BAM must use the same reference as the caller and downstream
  filtering.
- `--bamout GATK_OUTPUT.bam`: emits the realigned BAM that SVC consumes for BAM
  feature extraction.
- `--max-mnp-distance 0`: disables merging of adjacent SNVs into multi-nucleotide
  variants, so each SNV is emitted as a separate record for SVC ingestion.
- `--min-base-quality-score 23`: minimum base quality for a base to be
  considered.
- `-RF MappingQualityReadFilter --minimum-mapping-quality 1`: drops reads with
  mapping quality `0`.

**Additional options:**

- `--native-pair-hmm-threads 10` sets the number of PairHMM threads.

See the [GATK Mutect2 user guide](https://gatk.broadinstitute.org/hc/en-us/articles/360037593851-Mutect2)
for other parameters.

#### `gatk Mutect2` inputs

For Giraffe-aligned input, use the output from
[mitochondrial BAM post-processing](../../bam_post_process/README.md); BWA-aligned
BAMs are also accepted. Use the same reference for calling and downstream
filtering.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Alignment BAM | BAM used for mitochondrial candidate calling. | `-I` | Yes |
| Reference FASTA | Reference used to align the input BAM. | `-R` | Yes |
| Mitochondrial interval | Contig to include in mitochondrial calling. | `-L` | Yes for restricting calls to the mitochondrial contig |

#### `gatk Mutect2` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered mitochondrial candidate calls. | `gatk Mutect2 -O` |
| BAM-out alignment | Realigned alignment used for feature extraction. | `gatk Mutect2 --bamout` |

The sample name is required by Parabricks and is not used by GATK.

Run NVIDIA Parabricks as follows:

```bash
pbrun mutectcaller \
    --ref REFERENCE.fa \
    --in-tumor-bam INPUT.bam \
    --tumor-name SAMPLE_NAME \
    --out-vcf PARABRICKS_OUTPUT.vcf.gz \
    --mutect-bam-output PARABRICKS_OUTPUT.bam \
    --mitochondria-mode \
    --interval chrM \
    --num-htvc-threads 32 \
    --max-mnp-distance 0 \
    --min-base-quality-score 23 \
    --minimum-mapping-quality 1 \
    --filter-reads-too-long

samtools index PARABRICKS_OUTPUT.bam
bcftools index --tbi PARABRICKS_OUTPUT.vcf.gz
```

**Important notes:**

- The germline mitochondria workflow currently supports duplex data only.
- Match `--interval` to the mitochondrial contig name in the reference.

See the [NVIDIA Parabricks Mutectcaller user guide](https://docs.nvidia.com/clara/parabricks/tool-reference/tools/mutectcaller)
for other parameters.

#### `pbrun mutectcaller` inputs

For Giraffe-aligned input, use the output from
[mitochondrial BAM post-processing](../../bam_post_process/README.md); BWA-aligned
BAMs are also accepted. Use the same reference for calling and downstream
filtering.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Alignment BAM | BAM used for mitochondrial candidate calling. | `--in-tumor-bam` | Yes |
| Reference FASTA | Reference used to align the input BAM. | `--ref` | Yes |
| Mitochondrial interval | Contig to include in mitochondrial calling. | `--interval` | Yes for restricting calls to the mitochondrial contig |
| Sample name | Sample identifier used by Parabricks. | `--tumor-name` | Yes |

#### `pbrun mutectcaller` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Candidate VCF | Unfiltered mitochondrial candidate calls. | `pbrun mutectcaller --out-vcf` |
| BAM-out alignment | Realigned alignment used for feature extraction. | `pbrun mutectcaller --mutect-bam-output` |
| BAM index | Index for the Parabricks BAM-out alignment. | `samtools index` |
| VCF index | Tabix index for the Parabricks candidate VCF. | `bcftools index --tbi` |

{% endstep %}
{% step %}

### Filter candidate mitochondrial calls

Once candidate mitochondrial calls have been generated with GATK `Mutect2` or `mutectcaller`, use the `filter_variants` tool to filter them based on various criteria.

```bash
filter_variants germline-mitochondria \
    --bam-input MUTECT_OUTPUT.bam \
    --vcf-input MUTECT_OUTPUT.vcf.gz \
    --genome REFERENCE.fa \
    --output-dir /PATH/TO/OUTPUT/DIR \
    --vcf-output mitochondria.vcf.gz \
    --threads 10
```

**Important notes:**

- As described in [Laricchia et al., 2022](https://genome.cshlp.org/content/early/2022/01/24/gr276013121), calls within the bundled blocklist BED file can be unreliable. Consider excluding these calls from subsequent evaluation. To apply the blocklist to the output VCF, pass the BED file with `--blocklist-bed /resources/hg38_germline_mitochondrial_blocklist.bed`.

**Additional options:**

- `--min-af` and `--min-dp` set the allele-frequency and depth thresholds.
- `--min-hom-alt-af` sets the threshold for homozygous-ALT genotype assignment.
- Use `--blocklist-bed` to add a region-based exclusion filter. Variants overlapping the specified intervals will receive the `blocklist` FILTER tag.
- Use `--vcf-output` to specify the path for the filtered output VCF file. It defaults to `output.vcf.gz` in the output directory.
- Use `--output-metrics` to specify a custom path for the summary metrics file.

#### `filter_variants germline-mitochondria` inputs

Use the matching candidate VCF, BAM-out alignment, and indexed reference
generated by the mitochondrial caller.

| Input | Description | CLI option | Required |
|:---|:---|:---|:---|
| Candidate VCF | GATK `Mutect2` or Parabricks mitochondrial candidate calls. | `--vcf-input` | Yes |
| BAM-out alignment | GATK `Mutect2` or Parabricks realigned BAM used for feature extraction. | `--bam-input` | Yes |
| Reference FASTA | Indexed reference used to create the caller outputs. | `--genome` | Yes |
| Blocklist BED | Optional 0-based, half-open intervals used to add a FILTER tag. | `--blocklist-bed` | No |

#### `filter_variants germline-mitochondria` outputs

| Output | Description | Producing command |
|:---|:---|:---|
| Filtered germline VCF | Compressed, indexed VCF with filter, genotype, allele-frequency, depth, and duplex read-count annotations. | `filter_variants germline-mitochondria --vcf-output` |
| Filtering metrics | Summary metrics at `metrics/metrics.tsv` in the output directory. | `filter_variants germline-mitochondria` |

Records below `--min-af` are tagged `low_af`; records below `--min-dp` are
tagged `low_dp`; passing records are tagged `PASS`. Other FILTER tags include
`blocklist` and `missing_feature`. A variant at or above `--min-hom-alt-af` is
genotyped as homozygous ALT (`1/1`).

{% endstep %}
{% endstepper %}

## Tips for analysis

Use the mitochondrial reference and BAM produced by the same calling workflow.
Review the output FILTER tags together with `metrics/metrics.tsv` rather than
treating every non-PASS record as an equivalent failure.

See the [mitochondrial filter_variants CLI reference](cli-reference-filter-variants-germline-mitochondria.md).
