# Candidate A controlled retrieval workflow

This workflow retrieves assemblies for the Candidate A accession manifest
only. It does not recode phenotypes, mix standards, apply QC thresholds,
validate AST-genome linkage, deduplicate isolates, or start model work.

## Input

Use the checksum-matched external phenotype parquet to regenerate:

`results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv`

The file contains 4,093 unique assembly accessions. The same `assembly_accession`
column is the script input.

## Pilot evidence

The attached Colab pilot archive contains 12/12 successful NCBI Datasets v2
retrievals:

- 19,235,302 total downloaded bytes
- mean: 1,602,941.8 bytes per accession
- minimum: 1,451,635 bytes
- maximum: 1,766,860 bytes
- all 12 HTTP status 200
- all 12 valid parsed FASTA records
- no QC and no AST-genome linkage validation

Stored records:

- `results/stage2_assembly_probe_2026-12-26_colab/accession_results.csv`
- `results/stage2_assembly_probe_2026-12-26_colab/endpoint_attempts.csv`
- `results/stage2_assembly_probe_2026-12-26_colab/run_manifest.json`

Mean-based extrapolation is approximately 6.11 GiB of compressed ZIP payload
for 4,093 accessions:
`1,602,941.833 * 4093 = 6,560,840,923.83 bytes`. This is only an indicative mean
payload estimate; it does not reserve storage for retained FASTA files,
temporary files, annotations, indexes, or download retries.

## Batch 1 evidence and next batch

Batch 1 (the first 25 accessions in the manifest) completed in Colab. Its
accession, attempt, and inventory records are preserved in
`results/candidate_a_retrieval/batch-01/`:

- 25/25 accessions retrieved; HTTP 200 and valid FASTA parse in each result;
- 25 endpoint-attempt rows, zero failed result rows, and zero logged errors;
- 37,810,774 downloaded response-payload bytes;
- 25 inventory entries totalling 38,921,337 compressed FASTA bytes, mean
  1,556,853.48 bytes/file, range 1,453,912–1,682,774;
- 25 distinct inventory SHA-256 values.

The Colab operator reported that all 25 retained files passed gzip validation,
had valid FASTA headers and nonempty sequence content, and had zero parsing
errors. The audit bundle transferred to this repository contains no FASTA
payloads. Consequently, the repository audit can reconcile accessions and
reported sizes/checksums but cannot independently recalculate the compressed
file hashes or rerun gzip validation. The detailed audit records its
`retained_fasta_payloads_present_and_verified` status as false.

The manifest's `retried_accessions` field equals the configured retry limit
(5), not an observed retry count. The endpoint log has one request row per
accession, so the evidence shows no retries or endpoint fallback in this run.
Do not interpret that manifest field as actual retry activity.

Run the record reconciliation from the repository root:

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

If the retained FASTAs are accessible, add
`--retained-fasta-dir /path/to/batch-01`; this checks each actual compressed
file against its inventory size and SHA-256, validates gzip and FASTA parsing,
and checks the decompressed FASTA checksum against the accession log.

Batch 2 remains 25 accessions. The zero logged failures and approximately
38.9 MB measured retained Batch 1 footprint support another same-sized
controlled batch, but not a larger batch or a full-run storage guarantee.
Before starting, confirm at least the observed Batch 1 footprint plus working
headroom is available in Drive. Use a new output and retention directory:

```bash
python scripts/05_retrieve_candidate_a_batches.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --accession-column assembly_accession \
  --batch-size 25 \
  --batch-index 2 \
  --retry-count 5 \
  --backoff-seconds 1 \
  --throttle-seconds 1 \
  --timeout-seconds 30 \
  --resume \
  --retain-fasta-dir /content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas/batch-02 \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/candidate_a_retrieval/batch-02
```

The script:

- validates accession format;
- retries retryable HTTP 429/5xx and network/timeout failures;
- uses exponential backoff;
- throttles endpoint requests;
- falls back from NCBI Datasets v2 to ENA;
- writes accession and endpoint CSV logs;
- writes a run manifest;
- atomically replaces a retained `.fasta.gz` file;
- does not overwrite a previously retrieved accession in resume mode.

## Resume

The retriever atomically writes each FASTA, but writes CSV logs only after the
whole batch loop. If a runtime is interrupted mid-batch, successful files
created before interruption may not have corresponding log rows; the next run
can retrieve and atomically replace those files. After a completed run,
successful accessions already recorded in `accession_results.csv` are skipped
in resume mode; failed accessions remain retriable. Preserve existing logs
and use the same batch output directory when resuming that batch.

## Estimate and batch planning

```bash
python scripts/05_retrieve_candidate_a_batches.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --batch-size 25 \
  --estimate-only \
  --pilot-csv results/stage2_assembly_probe_2026-12-26_colab/accession_results.csv
```

For each batch, calculate:

- actual bytes per successful accession;
- retained FASTA gzip size;
- fail/timeout/HTTP 429/5xx counts;
- rescue via ENA;
- duplicate or missing assembly resolution;
- class counts from phenotype manifest;
- actual storage margin.

Set a later batch size from measured median/p95 payload and available Drive
capacity. Batch 1 supports repeating the 25-accession size for Batch 2, but
does not support a larger batch. Do not extrapolate the 12-accession pilot or
Batch 1 as a guaranteed 4,093-genome storage estimate. No larger batch should
run until its failure and storage implications are recorded.

## Required handoff

Copy these small records to the repository:

- `run_manifest.json`
- `accession_results.csv`
- `endpoint_attempts.csv`
- `fasta_inventory.csv` (produce this from the retained files after validating
  them; record filename, byte size, and SHA-256)
- `audit_summary.json` (generated by the repository audit script)

Keep FASTA payloads outside Git, in Drive or another external data location.
Raw FASTA files are not model-ready until basic FASTA parsing and the future
QC/linkage gates are satisfied.
