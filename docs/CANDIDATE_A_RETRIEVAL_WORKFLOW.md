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

## Controlled pilot

Use a 25-accession first batch only:

```bash
python scripts/05_retrieve_candidate_a_batches.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --accession-column assembly_accession \
  --batch-size 25 \
  --batch-index 1 \
  --retry-count 5 \
  --backoff-seconds 1 \
  --throttle-seconds 1 \
  --timeout-seconds 30 \
  --resume \
  --retain-fasta-dir /content/drive/MyDrive/maskedabstain-amr/candidate_a_fastas/batch-01 \
  --output-dir /content/drive/MyDrive/maskedabstain-amr/candidate_a_retrieval/batch-01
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

Repeat the same command after a partial failure. Successful rows in
`accession_results.csv` are skipped. Failed accessions remain retriable.
Never delete or edit existing successful rows.

## Estimate and batch planning

```bash
python scripts/05_retrieve_candidate_a_batches.py \
  --accessions-file results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv \
  --batch-size 25 \
  --estimate-only \
  --pilot-csv results/stage2_assembly_probe_2026-12-26_colab/accession_results.csv
```

The 25-accession pilot is the first controlled expansion. After it completes,
calculate:

- actual bytes per successful accession;
- retained FASTA gzip size;
- fail/timeout/HTTP 429/5xx counts;
- rescue via ENA;
- duplicate or missing assembly resolution;
- class counts from phenotype manifest;
- actual storage margin.

Set the next batch size from measured median/p95 payload and available Drive
capacity. Do not extrapolate the 12 pilot as a guaranteed 4,093 storage
estimate. No larger batch is run until its failure and storage implications
are recorded.

## Required handoff

Copy only these small records to the repository:

- `run_manifest.json`
- `accession_results.csv`
- `endpoint_attempts.csv`

Keep FASTA payloads outside Git, in Drive or another external data location.
Raw FASTA files are not model-ready until basic FASTA parsing and the future
QC/linkage gates are satisfied.
