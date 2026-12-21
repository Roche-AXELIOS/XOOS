# Mitochondrial BAM post-processing in xoosnf

## Overview

The `xoosnf` mitochondrial variant-calling workflow enables the calling of mitochondrial variants for germline WGS SBX-D and SBX-Fast runs. BWA aligned BAMs are directly passed to GATK Mutect2 or NVIDIA Parabricks `mutectcaller` in mitochondria mode, with SVC then filtering the Mutect candidate VCF using the Mutect realigned BAM and the reference genome.
Giraffe-aligned BAMs are post-processed before mitochondrial variants are called. The post-processing workflow recovers reads that may have originated from mitochondrial DNA but initially aligned to nuclear mitochondrial DNA segments (NuMTs).
It produces a coordinate-sorted, indexed BAM containing mitochondrial reads with posterior-derived mapping qualities.

![xoosnf mitochondrial BAM post-processing and variant-calling workflow](assets/mitochondrial-bam-xoosnf-workflow-text-outlined.svg)

In summary, for Giraffe aligned BAMs `xoosnf` recruits mitochondrial and NuMT-associated reads from the input BAM, realigns them to the Giraffe pangenome graph with multiple placements, assigns each read a mitochondrial-origin probability, and surjects the retained placements back to BAM. This process is only supported for giraffe aligned BAMs.
The processed giraffe BAM or a BWA aligned BAM is supplied to GATK Mutect2 or NVIDIA Parabricks `mutectcaller` in mitochondria mode, and SVC then filters the Mutect candidate VCF using the Mutect realigned BAM and the reference genome.

## When xoosnf enables post-processing

By default, `xoosnf` enables mitochondrial BAM post-processing when mitochondrial variant calling is enabled and the selected aligner is `pb_giraffe` or `vg_giraffe`.
Set `enable_giraffe_mitochondrial_bam_post_process` to `false` to bypass the stage explicitly.
When enabled, the workflow requires germline mitochondrial variant calling and a Giraffe-aligned, `NR`-tagged BAM.
If the stage is bypassed, the original BAM is passed directly to the mitochondrial caller.

## Workflow steps

1. **Read recruitment:** `XOOS_BAM_POST_PROCESS_RECRUIT` scans the coordinate-sorted input BAM and selects mitochondrial and NuMT-associated primary alignments.
   It uses the NuMT anchor catalog, reference NuMT intervals, and `NR` tag proximity information to write recruited read names, merged recruitment intervals, and a single-end FASTQ file.

2. **Graph realignment:** `VG_GIRAFFE_GAF` aligns the recruited reads to the same Giraffe graph and indexes used for the sample.
   It requests multiple candidate placements and writes a combined GAF file.

3. **Mitochondrial-origin assignment:** `XOOS_BAM_POST_PROCESS_CALL` combines the Giraffe placements with the original BAM, recruitment intervals, and a pre-generated mitochondrial-path GAF.
   It estimates mitochondrial and non-mitochondrial coverage, calculates a posterior mitochondrial-origin probability for each read, retains mitochondrial placements, and converts the posterior to a capped mapping quality in the GAF.

4. **BAM reconstruction:** `VG_SURJECT` converts the retained mitochondrial GAF placements back to a BAM against the Giraffe graph.
   `xoosnf` restores the original read-group header, sorts the BAM, and creates its BAI index.
   This sorted and indexed BAM is the post-processed mitochondrial BAM.

5. **Candidate calling with Mutect:** The post-processed Giraffe BAM or a BWA input BAM is passed to either GATK Mutect2 or NVIDIA Parabricks `mutectcaller`, depending on the pipeline configuration.
   The caller runs in mitochondria mode on the configured mitochondrial contig and emits a candidate VCF plus a realigned BAM.

6. **Filtering with SVC:** SVC runs its `germline-mitochondria` workflow on the Mutect candidate VCF and realigned BAM.
   This mode applies mitochondrial allele-frequency and depth thresholds rather than an ML model and writes the filtered mitochondrial VCF and SVC metrics.

## Inputs and outputs

| Input                       | Required | Notes                                                                                                                                                       |
|:----------------------------|:---------|:------------------------------------------------------------------------------------------------------------------------------------------------------------|
| Input BAM and BAI           | Yes      | Coordinate-sorted, Giraffe-aligned BAM with `NR` tags and read groups or BWA aligned BAM with read groups.                                                  |
| Reference FASTA and indexes | Yes      | Reference files passed to Mutect and SVC.                                                                                                                   |
| Giraffe indexes             | No       | The GBZ, minimizer, distance, and optional zipcode indexes used for graph realignment. Required for Giraffe-aligned BAM input.                              |
| Mitochondrial-path GAF      | No       | Pre-generated GAF that defines the mitochondrial graph path. Required for Giraffe-aligned BAM input                                                         |
| NuMT resources              | No       | The NuMT anchor catalog, reference NuMT BED, and autosomal control-region BED supplied to the post-processing image. Required for Giraffe-aligned BAM input |

| Output                                   | Description                                                                                                                             |
|:-----------------------------------------|:----------------------------------------------------------------------------------------------------------------------------------------|
| Post-processed mitochondrial BAM and BAI | Sorted BAM produced by the post-processing subworkflow and consumed by Mutect. Only produced if a Giraffe aligned BAM is used as input. |
| Mutect candidate VCF and realigned BAM   | Intermediate outputs used together by SVC.                                                                                              |
| Final mitochondrial VCF and TBI          | SVC-filtered mitochondrial variant calls.                                                                                               |
| SVC metrics                              | Metrics emitted by the mitochondrial SVC workflow.                                                                                      |
