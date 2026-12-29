# MaskedAbstain-AMR

**Selective prediction (abstention)** for genome-based antibiotic-resistance calls, comparing confidence-based, genomic-distance-based and
combined abstention rules on a **coverage vs very-major-error (VME)** curve under **lineage-aware** evaluation, with geographic holdout
kept as a separate, proxy analysis. This is not claimed to be the first AMR predictor with abstention (decision D-007).

Status: **Stage 1 is complete. Candidate A remains provisional
(E. coli–ciprofloxacin, view A/raw CLSI). The attached 2026-12-27 retrieval
logs reconcile to all 4,093 canonical accessions, but the FASTA payloads are
not present in this checkout and their Drive copies have not passed this
pipeline's integrity preflight. Genome QC has not run. No final pair/view
decision or D-010 change has been made; no prediction, abstention, or Stage 3
experiment has begun.**

## Research question (D-007)
Does genomic distance provide additional value beyond prediction confidence in reducing very major errors (VME) under lineage-aware
evaluation, and does combining both signals improve the coverage-VME trade-off?

The comparison is non-directional: confidence-based abstention is the strong baseline, and no claim is made in advance that
distance-based abstention will outperform it. The VME budget is provisional (`docs/ERROR_BUDGET.md`).

## Current project state

- **Stage 1:** the censored-MIC investigation and reproducibility audit are
  complete. See `docs/STAGE_1_FINAL_AUDIT.md` and
  `docs/CENSORED_MIC_INVESTIGATION.md`.
- **Stage 2:** all eight pair/view combinations have been assessed
  descriptively. See `docs/STAGE_2_FINAL_CANDIDATE_ASSESSMENT.md`.
  Candidate A now has a separate genome-readiness audit; see
  `docs/CANDIDATE_A_GENOME_READINESS_AUDIT.md`.
- **Genome probe:** the environment-specific results are complementary.
  The Copilot workspace probe could not resolve NCBI Datasets or ENA and
  downloaded zero genomes. The attached Colab artifact independently records
  12/12 sampled accessions retrieved with HTTP 200, valid FASTA parsing and
  payload/FASTA SHA-256 values. The corresponding FASTA payloads are not
  persisted here. This result establishes preliminary network/retrieval
  evidence only; it does not perform QC or validate AST-genome linkage.
- **Integration (28-30 Dec 2026):** genome QC is no longer a gate (D-021; no genome
  is claimed QC-passed). `scripts/11_integrate_candidate_a.py` builds a deterministic
  BioSample-level table for Candidate A from committed artifacts: 4,364 BioSamples
  (987 R / 3,377 S), 4,093 assembly-listed, reconciled with an independent
  re-derivation. Outputs: `results/integration_candidate_a/`. No gene features are
  attached yet (`amr_merged_export.csv` was not found). Audit and blockers:
  `docs/PROJECT_STATUS_AUDIT_2026-12-28.md`; label policy proposal (not approved):
  `docs/LABEL_HANDLING_POLICY_PROPOSAL.md`.
- **Coursework pipeline (30 Dec 2026):** Candidate A view A approved as primary target by the user.
  Code for features, Mash lineage, splits, models, calibration, abstention, bootstrap and plots is
  implemented and tested on synthetic data only (`docs/COLAB_RUNBOOK.md`). **No real experiment has been
  run yet; no results exist.**
- **Open blockers:** pair/view approval and D-010; gene features; lineage clustering
  and threshold; geographic holdout is not evaluable for view A (only the USA has
  >=30 R and >=30 S); uncertainty/distance/combination definitions to be fixed.
  Optional: integrity preflight on the Drive FASTAs.
  The EUCAST censored-ciprofloxacin concern is unresolved, not a confirmed
  Portal bug.

## Pairs (provisional, D-001)
- *Escherichia coli* – ciprofloxacin (primary)
- *Klebsiella pneumoniae* – meropenem (secondary)
Neither pair is selected or locked. The candidate space is eight separate
pair/view combinations:

| View | Definition |
|---|---|
| A | Raw `resistance_phenotype` on CLSI-labelled rows |
| B | Raw `resistance_phenotype` on EUCAST-labelled rows |
| C | `Updated_phenotype_CLSI` |
| D | `Updated_phenotype_EUCAST` |

CLSI and EUCAST are never pooled. The per-view counts, source composition,
MIC exposure, and unresolved risks are in the Stage 2 assessment.

## Prospective feasibility criteria (D-008; provisional research-planning thresholds)
Per pair: at least 500 usable unique isolates; at least 200 resistant; at least 200 susceptible; at least 10 distinct genomic lineages/clusters.
These are research-planning thresholds, **not** universal clinical requirements and **not** analysis filters. "Usable" is defined in D-014
(phenotype-usable and assembly-listed counts are reported separately; an assembly accession is not proof of retrieval, QC or a validated AST-genome link; CLSI and EUCAST are never pooled). The target phenotype label is still open (D-010).

## Layout
| Path | Purpose |
|---|---|
| `configs/study.yaml` | pre-specified settings (pairs, split, budget, seeds) |
| `docs/PROTOCOL.md` | hypotheses, design, analysis plan, stop/go gates |
| `docs/DATA.md` | datasets, access, schema, known risks |
| `docs/DECISIONS.md` | dated log of every change to the plan |
| `docs/LIT_NOTES.md` | what the literature review does and does not establish |
| `docs/LITERATURE_VERIFICATION.md` | closest-paper comparison and what is/is not verified |
| `docs/ERROR_BUDGET.md` | VME budget evidence and sensitivity plan |
| `docs/DATA_INSPECTION_LOG.md` | manual vs script inspection results, test status, field provenance |
| `scripts/` | numbered, re-runnable pipeline steps |
| `src/maskedabstain/` | library code (metrics, splits, models, abstention) |
| `notebooks/` | thin Colab drivers that call `scripts/` and `src/` |
| `data/`, `logs/` | local only, git-ignored; mirrored to Google Drive |
| `results/` | tables and figures generated by code, never hand-edited |

## Working rules
1. Record the execution environment and actual output for every source-data run; a command or a failed workspace network probe is not evidence about a separate Colab runtime.
2. Every number in a manuscript traces to a file in `results/` and a commit hash.
3. For the main experiment, fix the lineage-distance threshold before using phenotype labels to define clusters or splits (`configs/study.yaml`).
4. Fixed seeds; the AMR Portal release used is recorded in the config.

## Candidate A genome-readiness audit

Candidate A is provisionally *Escherichia coli*–ciprofloxacin, view A:
raw `resistance_phenotype` on exact CLSI-labelled rows only. It remains
provisional and is not a genomically usable or lineage-cleared dataset.

The direct audit found:

- 4,364 binary-eligible BioSamples: 987 resistant / 3,377 susceptible;
- 4,093 assembly-listed eligible BioSamples: 891 resistant / 3,202 susceptible;
- 271 eligible BioSamples with no assembly accession;
- 4,093 unique assembly accessions;
- no one-BioSample-to-many or many-BioSample-to-one assembly mapping;
- no repeated SRA-to-BioSample mapping;
- 162 repeated pair-level isolate strings affecting 334 BioSamples;
- 585 assembly-linked eligible BioSamples with missing/ambiguous isolate metadata.

See `docs/CANDIDATE_A_GENOME_READINESS_AUDIT.md` and
`results/candidate_a_genome_readiness/`. The audit script is
`scripts/04_candidate_a_genome_readiness.py`.

The three Candidate A accessions in the documented 12-probe sample are
listed in `candidate_a_12_probe_overlap.csv`. The workspace probe produced
no FASTA files and no QC results. The Colab archive independently records
12/12 retrievals, HTTP 200, 19,235,302 downloaded bytes, 12 valid parsed
FASTAs and 12 unique payload/FASTA hashes. Its FASTA payloads are not
persisted. The later retrieval-log archive is summarized in
`results/candidate_a_retrieval/retrieval_evidence_summary.json`: status rows
cover all 4,093 canonical accessions with zero logged failures or duplicate
rows, but the archive contains no genome FASTA payloads. Retrieval evidence
does not close QC, taxonomic, AST-genome linkage, isolate-identity, or lineage
gates.

## Reproducibility and next steps

The completed Stage 1 procedures, dataset checksum, and test environment are
recorded in `docs/CENSORED_MIC_EXECUTION_LOG.md`. Run the existing test suite
from the repository root in that Python environment. `pytest` is a test-only
dependency not listed in `requirements.txt`; use the recorded versions for
reproducible results. The command is:

```python
!PYTHONPATH=src python -m pytest -q tests -rs
```

Candidate A manifest regeneration requires the external checksum-verified
parquet and can be run with:

```bash
PYTHONPATH=src python scripts/04_candidate_a_genome_readiness.py \
  --release 2026-07 \
  --parquet /path/to/phenotype.parquet \
  --out results/candidate_a_genome_readiness
```

### Candidate A controlled retrieval

The 4,093 unique Candidate A assemblies are listed in the canonical accession
manifest. The controlled 25-accession Batch 1 is complete; see
`results/candidate_a_retrieval/batch-01/`. Its logs reconcile exactly to the
first 25 accessions in the Candidate A manifest:

- 25/25 accessions retrieved with HTTP 200 and valid logged FASTA parses;
- 25 endpoint-attempt rows, zero failed results, and zero logged errors;
- 37,810,774 bytes of downloaded response payloads;
- 25 retained FASTA inventory entries totalling 38,921,337 compressed bytes
  (1,556,853.48 bytes/file on average; range 1,453,912–1,682,774);
- all 25 retained-file checksums are recorded and unique.

Colab reported 25/25 gzip-integrity checks and valid headers/nonempty sequence
content with zero parse errors. The transferred audit bundle contains logs and
the filename/size/SHA-256 inventory, but not the compressed FASTA files, so
those file bytes and checksums cannot be independently rehashed in this
repository. The run manifest's `retried_accessions` value is the configured
retry limit, not an observed retry count; the endpoint log has one request row
per accession. No genome QC thresholds, AST-genome linkage, deduplication, or
lineage analysis were performed.

The no-network preflight records 164 batches of 25 and a mean-payload
extrapolation of 6,560,840,924 bytes (about 6.11 GiB) for all 4,093 listed
assemblies. See `results/candidate_a_retrieval_preflight.json`. This is not a
storage reservation.

Batch 1's zero logged failures and 38.9 MB retained footprint support
continuing retrieval, but do not guarantee storage needs for all accessions.
The bulk runner uses operational chunks of 100 and enforces a Drive-space
preflight before each chunk. The 12-accession payload extrapolation and
Batch 1 retained-FASTA sizes are different quantities and must not be treated
as a full-run storage guarantee.

### Completed remaining-accession retrieval evidence

The attached 2026-12-27 archive includes all 41 remaining-chunk status,
attempt, and chunk-manifest records. In canonical order, 25 Batch 1 rows plus
4,068 remaining rows cover the 4,093 unique accession manifest exactly:
4,093 logged retrieved, zero failed, zero unverified, zero missing, and zero
duplicate accession rows. The remaining set has 4,068 successful HTTP 200
attempt records; one final status row is `recovered_existing_file` with no
new HTTP response, and its matching earlier attempt is HTTP 200 with the same
FASTA checksum. These are log-level findings only.

The archive has no `.fasta.gz` payloads. Its logged compressed-file checksums
and sizes therefore cannot be rehashed here. The Colab preflight reported 25
Batch 1 compressed files one byte larger than the accepted inventory; follow-up
Colab verification reports all 25 decompressed FASTA SHA-256 values match the
recorded sequence hashes (0/25 sequence-hash mismatches). The compressed
checksums still differ, so the accepted baseline and FASTAs remain untouched.
This follow-up is recorded, as researcher-supplied Colab evidence, in
`results/candidate_a_retrieval/retrieval_evidence_summary.json`.
The updated preflight records both compressed and sequence comparisons and
classifies a retrieved accession with a valid FASTA and matching recorded
sequence hash, but differing compressed size/hash, as
`compressed_mismatch_sequence_verified`. Exact compressed and sequence matches
remain `integrity_verified`; sequence-hash mismatch, gzip corruption, and
FASTA parse failure remain invalid. Missing expected sequence checksums or
retrieval records remain unverified.

The sequence-verified status does not by itself satisfy retrieval completion.
The gate still requires successful retrieval records for every canonical
accession, one FASTA per accession, no duplicate/unlisted records, and resolved
byte accounting. These outputs are integrity checks only, not genome QC or
taxonomic evidence.

The byte totals are not interchangeable. The bulk manifest sums remaining
endpoint-attempt bytes (6,295,857,639), while the combined accession-result
rows sum Batch 1 plus final remaining statuses (6,332,130,705). The recovered
accession has 1,537,708 bytes in its successful attempt but zero in its final
status row; the bulk-manifest counter also excludes Batch 1's 37,810,774
bytes. These definitions exactly explain the 36,273,066-byte difference.
Both original totals are preserved in the JSON evidence summary and preflight
report.

### Automated retrieval workflow (historical run/resume instructions)

The bulk runner processes the 4,068 accessions after Batch 1 in deterministic
chunks of 100 (41 chunks). The command below is retained for reproducibility
and safe resume only; do not rerun retrieval unless the Drive state has been
checked. It reads the canonical accession list and committed Batch 1
records, excludes those 25 accessions, and never writes into the Batch 1
directory. It preflights Drive space before each chunk.

In a fresh Colab runtime, mount Drive and clone the latest `main`:

```python
from google.colab import drive
drive.mount("/content/drive")
```

```bash
%cd /content
!git clone --depth 1 --branch main https://github.com/sumaiyaamin/maskedabstain-amr.git
%cd /content/maskedabstain-amr
!git rev-parse HEAD
```

Confirm the accepted Batch 1 FASTAs already exist at
`/content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas/batch-01`.
Then run this one command to start or resume the full remaining retrieval:

```bash
!python scripts/07_retrieve_candidate_a_remaining.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --baseline-fasta-dir /content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas/batch-01 \
  --drive-root /content/drive/MyDrive/maskedabstain-amr \
  --chunk-size 100 \
  --retry-count 5 \
  --backoff-seconds 1 \
  --throttle-seconds 1 \
  --timeout-seconds 30 \
  --safety-factor 2
```

Rerun that exact command after a Colab disconnect; there is no separate resume
flag. Logs and manifests persist under
`candidate_a_retrieval/remaining-chunk-100/`; newly retrieved FASTAs persist
under `candidate_a_fastas/remaining/`. Per-accession results and endpoint
attempts are checkpointed during each chunk. Verified successful files are
skipped, valid files left behind by an interruption are recovered without a
download, and an existing invalid file is preserved and reported as a failure.
Transient network/timeout/HTTP 429/5xx failures are retried with backoff and
remain visible in the status and attempt logs. A storage-blocked run exits
before starting that chunk; rerun after freeing or adding Drive space.

The retrieval run performs retrieval-integrity checks only: gzip decoding, FASTA header
and nonempty-sequence parsing, file byte size, and SHA-256. It does not perform
genome QC, taxonomic verification, AST-genome linkage, isolate deduplication,
or lineage validation. The stored FASTAs and logs remain outside Git.

### Candidate A genome QC (implemented, not run)

The resumable QC pipeline is for technical assembly integrity/statistics,
CheckM2 completeness/contamination, and FastANI comparison against a
researcher-supplied reference panel. Its proposed threshold defaults are
unapproved; QC candidate statuses do not establish AST-isolate identity,
linkage, deduplication, or lineage validity. No model or AMR prediction stage
is included.

The code is `scripts/08_genome_qc_preflight.py` and
`scripts/09_run_genome_qc.py`; focused synthetic tests are in
`tests/test_genome_qc_pipeline.py`. Colab commands and their Drive layout are
documented in [`docs/GENOME_QC_EXECUTION_GUIDE.md`](docs/GENOME_QC_EXECUTION_GUIDE.md),
including Drive mount/clone, Mamba installation, CheckM2 database setup,
input preflight, a three-genome smoke run, full execution, and resume with the
same output directory. The preflight emits one row per expected accession
and records expected/observed compressed sizes and hashes plus expected/
observed uncompressed FASTA hashes and a verification outcome. Exact
compressed/sequence matches and compressed mismatches with independently
matching sequence hashes have distinct statuses. The full gate additionally
requires successful retrieval logs for all accessions and reconciled
accounting. The execution guide documents outputs under
`results/genome_qc/{preflight,smoke,full}/`, database/resource constraints,
and unresolved scientific decisions.

Reference acquisition is implemented in
`scripts/10_prepare_taxonomy_references.py`. It checks versioned RefSeq
accessions and species against the live NCBI Datasets assembly report, obtains
only the selected genome FASTAs, validates FASTA and SHA-256 on download and
resume, and writes the existing FastANI manifest plus an NCBI provenance
record outside Git under the Drive project root. The selection input is
researcher-curated and must include diverse *E. coli*, at least two distinct
close-relative species, and at least two broader comparators; Shigella is
recorded separately and cannot satisfy the non-*E. coli* comparator
requirement. The current environment could not resolve NCBI hosts, so no
accessions or checksums have been asserted or added; use the preparation
instructions in the execution guide from Colab to verify and acquire the
panel before taxonomy QC.

To reproduce the input-only preflight in Colab after mounting Drive and
cloning `main` (this does not run QC):

```bash
!mamba run -n candidate-a-qc python scripts/08_genome_qc_preflight.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --fasta-root /content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas \
  --retrieval-root /content/drive/MyDrive/maskedabstain-amr/candidate_a_retrieval \
  --baseline-results results/candidate_a_retrieval/batch-01/accession_results.csv \
  --baseline-attempts results/candidate_a_retrieval/batch-01/endpoint_attempts.csv \
  --baseline-inventory results/candidate_a_retrieval/batch-01/fasta_inventory.csv \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/results/genome_qc/preflight \
  --chunk-size 100
```

Inspect `input_integrity.csv` and `preflight_report.json`; replace prior
preflight outputs only after preserving any run-specific evidence. Continue to
QC only after all 4,093 inputs and the separate retrieval/accounting gate pass.

To reproduce the evidence reconciliation locally (after transferring the
four small Batch 1 records and preserving the retained FASTAs outside Git):

```bash
python scripts/06_audit_candidate_a_batch.py \
  --accession-list results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --accession-column assembly_accession \
  --batch-manifest results/candidate_a_retrieval/batch-01/run_manifest.json \
  --accession-results results/candidate_a_retrieval/batch-01/accession_results.csv \
  --endpoint-attempts results/candidate_a_retrieval/batch-01/endpoint_attempts.csv \
  --fasta-inventory results/candidate_a_retrieval/batch-01/fasta_inventory.csv \
  --output results/candidate_a_retrieval/batch-01/audit_summary.json
```

Pass `--retained-fasta-dir /path/to/batch-01` to verify actual gzip bytes,
inventory size/SHA-256, and FASTA parsing against the recorded uncompressed
FASTA checksums. Without that option, the audit verifies the inventory and
accession-level logs only.

The older single-batch helper remains available, but use the automated runner
above for the remaining accessions. See
`docs/CANDIDATE_A_RETRIEVAL_WORKFLOW.md` for recovery and log details. Raw
FASTA files remain outside Git. Retrieval and parsing do not establish genome
QC, AST-genome linkage, isolate usability, deduplication, or lineage
feasibility. Model development remains gated on those checks and outstanding
scientific approvals.

### Stage 2: fixed 12-accession retrieval probe

The probe is limited in code to the 12 unique accessions listed in the Stage 2
assessment. It checks DNS once per endpoint, then tries NCBI Datasets v2 and
ENA sequentially as needed. It writes accession-level results,
endpoint-attempt details, and a run manifest; successful FASTA responses are
parsed in memory and sequence files are not retained. Each response is capped
at 100 MiB. The script uses only the Python standard library and does not run
QC or infer genome usability.

The Copilot workspace currently cannot resolve the NCBI or ENA hosts. To test
the **independent Colab network path**, use a fresh Colab runtime. The
repository is public, so clone `main` without embedding credentials in the
notebook. In a Colab cell:

```python
from google.colab import drive
drive.mount("/content/drive")
```

```python
%cd /content
!git clone --depth 1 --branch main https://github.com/sumaiyaamin/maskedabstain-amr.git
%cd /content/maskedabstain-amr
!git rev-parse HEAD
!python scripts/03_probe_assembly_retrieval.py \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab
```

The output directory contains `accession_results.csv`,
`endpoint_attempts.csv`, and `run_manifest.json`. Inspect all 12 accessions,
endpoint results, downloaded-byte counts, hashes, parse results, and
descriptive assembly statistics. If DNS fails at preflight, the script
records the error for all 12 and makes no HTTP requests; it does not retry
DNS per accession. No genome QC thresholds are defined.

For a durable handoff from Colab, copy those three files into a new
`results/stage2_assembly_probe_<run-id>_colab/` directory in the repository
after reviewing the run manifest and accession count. Keep the raw genome
responses out of git. For the example run above:

```python
!mkdir -p results/stage2_assembly_probe_2026-12-26_colab
!cp /content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab/accession_results.csv results/stage2_assembly_probe_2026-12-26_colab/
!cp /content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab/endpoint_attempts.csv results/stage2_assembly_probe_2026-12-26_colab/
!cp /content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab/run_manifest.json results/stage2_assembly_probe_2026-12-26_colab/
!git status --short
```

To transfer the persistent Drive results to the local repository for review,
download a zip containing only the three probe records:

```python
!cd /content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab && zip -q -j probe-results.zip accession_results.csv endpoint_attempts.csv run_manifest.json
from google.colab import files
files.download("/content/drive/MyDrive/maskedabstain-amr/stage2_assembly_probe_2026-12-26_colab/probe-results.zip")
```

The current workspace-only result is in
`results/stage2_assembly_probe_2026-12-26_workspace/`; Colab network status
remains unknown until that runtime runs the probe.

Next, run the input-only preflight command above against the actual Drive
FASTAs and logs with the updated script. Confirm 25 Batch 1 rows are
`compressed_mismatch_sequence_verified`, their expected/observed sequence
hashes match, and all other expected accessions have an independently checked
status. Confirm `retrieval_complete_and_reconciled` still reflects successful
retrieval records, duplicate/unlisted checks, and byte accounting; a matching
sequence hash alone is insufficient. Preserve the accepted baseline and
original FASTAs. Genome QC, taxonomy review, AST-genome linkage, isolate
deduplication, D-010, and lineage/held-out support remain separate later
gates. **Human approval is still required for the final pair/view decision.**

## Genome QC status (28 December 2026)

The handover archive confirms 4,093 retrieved, integrity-verified assembly
inputs: 4,068 `integrity_verified` and 25
`compressed_mismatch_sequence_verified`. QUAST completed for all 4,093 in the
old full run.

The first patched run used `.fna` staging and `-x fna`, but CheckM2 was killed
with exit 137 during DIAMOND annotation in chunk 1. A smoke run and full run
manifest with `status=running` do not establish successful completion.
The 4,093-row prior full-run evidence remains in
`qc_evidence/results/genome_qc/full/`: CheckM2 is
`tool_execution_fail` and taxonomy is `failed` for every accession.

The runner now records `-x fna` in the run manifest and tests stage inputs.
Stage handling is being kept independent so FastANI can run even if CheckM2
fails; no genome should be labeled QC-passed until a successful run is
verified against persistent chunk and master outputs.

## Dependency and validation status (28 December 2026)

The project Python environment should be created in a repository-local
virtualenv to avoid modifying system Python:

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt pytest
PYTHONPATH=src .venv/bin/python -m pytest -q
```

Verified in `.venv`: Python 3.12.3, pytest 9.2.0, requests 2.34.2, NumPy
2.5.5, pandas 3.1.2, PyArrow 27.0.0, DuckDB 2.0.1, scikit-learn 1.10.0,
XGBoost 3.5.0, SciPy 1.18.1, Matplotlib 3.11.2, PyYAML 6.0.5, and tqdm
4.70.2. The complete suite passes with 80 tests. Python compilation and
`git diff --check` also pass.

System package installation succeeded for FastANI 1.33 and DIAMOND 2.1.9.
QUAST, CheckM2, AMRFinderPlus, and micromamba are not available in this
runtime, and this runtime has no working outbound DNS resolution. No Google
Drive mount, rclone/gcloud credentials, or verified Drive read access exists.
The public project-folder link therefore remains unverified; no genome FASTA,
CheckM2 database, taxonomy FASTA, or QC payload was downloaded.

Available compute resources are 1 CPU, 2.9 GiB RAM, no configured swap, and
19 GiB disk with approximately 7.9 GiB free. CheckM2 chunk 1's exit 137 after
DIAMOND annotation is consistent with resource exhaustion or OOM in this
small-memory environment. Full or smoke execution must not proceed until
the required payloads and a micromamba/Conda environment are accessible.

## Integration reproducibility (Candidate A)

```bash
PYTHONPATH=src python scripts/11_integrate_candidate_a.py --out results/integration_candidate_a_rerun
# with a feature table, explicit key (never guessed):
#   --gene-table <file.csv> --gene-key-column <col> --gene-key-type assembly
PYTHONPATH=src python -m pytest -q tests/test_integration_candidate_a.py
```
Output is byte-identical across runs; the manifest records input hashes, script hash and git commit.
The script stops without writing if the manifest and the independent re-derivation disagree.
