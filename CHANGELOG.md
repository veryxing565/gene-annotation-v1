# Changelog

## 1.1 — 2026-12-17

Version 1.1 separates filtering from protein assessment. It also fixes two
ways a run could finish prediction with incomplete quality-control evidence
or stop while archiving an otherwise valid prediction.

### Scheduling

- Keep the native BRAKER baseline and run the eight alternative TSEBRA
  profiles (A–H) on the same predictions and hints. Each worker has separate
  CPU affinity, scratch space, configuration and logs.
- Set `filter_workers` to a value from 1 to 8 (default 8). With 56 CPUs
  and 240,000 MB, eight workers receive seven CPUs and a 30,000 MB
  scheduling budget each. The scheduler reduces concurrency when resources
  are limited. Samples still run one at a time.
- Start protein assessment only after all nine annotation sets pass their
  checks. A failed filter blocks assessment and final selection. Evaluate
  baseline, A, B, C, D, E, F, G and H in order, using the full CPU allocation
  for one lineage at a time. Each profile runs Arachnida first and Arthropoda
  second.
- Keep the existing thresholds and selection criteria. See the
  [profile table and selection rules](docs/UPSTREAM_PATCHES.md#nine-filtering-profiles).

### Fixes

- Use the configured host compleasm 0.2.9 executable and local odb12.2
  libraries for genome hints and protein assessments. Check cache metadata
  up front and remove the redundant container protein assessment.
- Stop if the genome hint command fails, its summary is invalid or no
  CDSpart hints are produced. Earlier runs could continue with an empty
  hint file after a failed database version lookup.
- Accept the four-category protein summary after checking the full marker
  table. Count each duplicated marker once and set the genome-only
  interspaced category to zero for this format.
- Archive the known AUGUSTUS alias `profile/default.qij -> blosum62.qij`
  as a regular file without changing the input. Continue to reject
  unexpected links and verify result checksums.

### Upgrading from 1.0.0rc1

1. Use fresh output and scratch roots. Keep earlier results for comparison.
   Reserve space for all eight sets of intermediate files until evaluation.
2. Prepare the [local databases](docs/DEPENDENCIES.md#lineage-caches-prepare-before-running)
   and run `python run_gene_annotation.py check` with your configuration and
   sample manifest before launching a new run.
3. For earlier predictions, inspect `compleasm_to_hints.log` and
   `compleasm_hints.gff` if retained. If the hint step failed, later
   protein assessments cannot restore evidence that was missing during
   prediction. Rerun the affected prediction steps if those hints are needed.
4. Use `03_reports/filtering_report.md` and `04_final/selected/` for the
   comparison and selected annotation. The native BRAKER report no longer
   contains a standalone protein completeness result.

### Validation

The 38 automated tests passed on Linux, including child CPU affinity,
filter failure handling, serial assessment order, archive integrity and
summary reconciliation. Both EP and ETP Snakemake dry runs passed. A
500 kb smoke test with the local Arachnida library produced 18 CDSpart
hints. Validation did not include a new whole-genome end-to-end run or
a biological accuracy benchmark.

## 1.0.0rc1 — 2026-10-31

- Package the in-use EP/ETP BRAKER4-based uniform gene annotation and exact
  baseline/A–H TSEBRA panel as a configurable Linux source project.
- Preserve native compleasm hints and disable BUSCO-directed post-merge recovery.
- Retain independent compleasm 0.2.9 protein assessments and deterministic
  target/compactness-based profile selection with text reports.
- Replace site paths with manifests and explicit local dependencies; add CPU
  affinity, input/source fingerprints, owned scratch, checksum verification,
  serial failure handling and success-only cleanup.
- Provide English documentation, licensing, source provenance, synthetic tests,
  CI and reproducible source archives. No containers, datasets, keys or private
  study inputs are bundled. This is a release candidate, not a new predictor.
