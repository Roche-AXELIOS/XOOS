<!-- markdownlint-disable MD024 -->

# Changelog

All notable changes to Pipeline Launcher will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.2.1]

### Changed

- Treat workflow configuration protocol parameters as metadata rather than forwarding them to Nextflow; explicitly supplied pipeline parameters remain supported.
- Reduced verbose logging to DEBUG.

### Fixed

- Included the generic environment YAML templates in public exports and launcher packages.

## [1.2.0]

### Added

- `cram` accepted as a `--file-type` value wherever `bam` was, for pre-aligned CRAM input.
- `driver.cache_mode` env config field (`shared`/`user`) to set the default Singularity cache strategy per environment. An explicit `--singularity-cache` flag still overrides it; when neither is set the default remains `shared`. Misconfigured envs fail fast at load time: `cache_mode: user` requires `scratch_base`, and `cache_mode: shared` requires `singularity_cache`.
- `--env-override key=value` CLI option for overriding scalar env config fields without editing YAML files. Supports dot-notation for nested fields (e.g. `driver.singularity_cache=/my/path`). Repeatable.
- `slurm_qos` pipeline param for the Slurm config template. When set, it overrides the default time-based QoS ladder for all (CPU and GPU) processes.

### Changed

- All env configs and templates now set `VERIFY_CRAM` to `terminate` on a non-retryable failure (via a dedicated `withName: VERIFY_CRAM` block) so a CRAM validation failure aborts the run instead of falling back to the global `ignore` error strategy.
- Slurm config templates now let users configure scheduler options for driver jobs.
- A Slurm config template now enables per-user Singularity caching (`cache_mode: user`, `scratch_base` set, shared `singularity_cache` removed).
- GCP Batch executor (`gcp_batch`) for submitting Nextflow driver jobs to Google Cloud Batch. Uploads config and a rendered driver script to GCS, then submits a Batch job. Based on `germline_wgs/gcp/nextflow_submit.py` from PR #4782.
- Bundled GCP Batch config and driver templates.
- `google-cloud-batch` and `google-cloud-storage` as core dependencies.

### Fixed

- Synchronized all xoosnf Nextflow/YAML configuration templates with their
  corresponding reference configurations, restoring missing task overrides,
  queue routing, scheduler and accelerator policies, and driver settings.
  Retained deployment placeholders for site-specific settings.
- Local-execution configurations now use consistent tumor-normal small-variant
  filtering resources: 24 CPUs, 96 GB of memory per attempt, and 4 hours per
  attempt.
- Rescue-secondary tasks in the bundled environment configs now start with
  32 GiB of memory (with cloud retries capped at 120 GiB) to prevent
  out-of-memory failures while collecting unmapped-primary read names from
  whole-genome pangenome BAMs. AWS large-disk retries above the 64 GiB queue
  capacity now route to the 128 GiB queue instead of remaining unschedulable.
- Local runs (no scratch) now create the Nextflow `work/` directory under `{analysis-dir}/nextflow/work` instead of the user's shell directory. The launcher sets `NXF_FILE_ROOT` to the invocation cwd so relative passthrough paths (e.g. `--input`) resolve against the user's shell; Nextflow also resolves its *default* work dir against `NXF_FILE_ROOT`, so a `work/` directory leaked into the shell cwd whenever no explicit `-work-dir` was supplied. The local executor now passes an explicit absolute `-work-dir` for this case. A user-supplied `-work-dir` still takes precedence.
- Scratch (Slurm driver) runs now log a warning when the `{analysis-dir}/nextflow/work` convenience symlink cannot be created because a real directory or a symlink to a different location already exists there (e.g. left by a prior local run reusing the same analysis dir). Previously this was a silent no-op, so the displayed work-dir path could stale-mislead debugging and resume workflows.
- SLURM QoS ladders no longer request more wall-time than the selected QoS allows on retry. Slurm config templates cap `resourceLimits.time` at the configured maximum so Nextflow clamps `task.time` — which scales as `time * task.attempt` — before both the QoS ladder and the `#SBATCH -t` header are evaluated. Previously a retry of a long process (e.g. `PARABRICKS_MUTECTCALLER`) could request more wall-time than the scheduler allows, causing submission to fail. The `slurm.config.template` documents this invariant.
- Launcher-injected params no longer fail the xoos-nf-core nf-schema check. Each env profile and config template now declares `validation.ignoreParams` for the launcher params it injects, scoped to the profile that uses them.

## [1.1.0]

### Added

- Unified CLI tool (`xoos`) for launching Nextflow pipelines across different execution environments.
- Executor backends: `local`, `slurm`, `aws_batch`, and `gcp_batch`.
- `--env-override key=value` CLI option for overriding environment config fields without editing YAML files. Supports dot-notation for nested fields.
- Typer-based CLI with `run` and `rclone` subcommands.
- Parallel rclone copy with file partitioning.
- Cooperative file locking for serializing concurrent pipeline runs.
- Problem report generation (zip of logs and work artifacts) on failure.
- Work directory cleanup with configurable policies.
- Sample status report parsing to determine pipeline success.
- Nextflow config templates and Jinja2 driver templates for authoring environment configs.

<!-- Version comparison links -->
[1.2.1]: https://github.com/Roche-AXELIOS/XOOS/compare/1.2.0...1.2.1
[1.2.0]: https://github.com/Roche-AXELIOS/XOOS/compare/1.1.0...1.2.0
[1.1.0]: https://github.com/Roche-AXELIOS/XOOS/releases/tag/1.1.0
