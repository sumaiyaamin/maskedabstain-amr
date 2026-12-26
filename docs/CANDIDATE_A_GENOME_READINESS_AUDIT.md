# Candidate A genome-readiness audit

**Audit scope:** *Escherichia coli*–ciprofloxacin, phenotype view A.
Candidate A uses `resistance_phenotype` on exact, trimmed, lowercase
`CLSI`-labelled rows only. This is a provisional working candidate, not a
selected or scientifically cleared analysis dataset.

No phenotype label was recoded or inferred. CLSI and EUCAST records were not
pooled, and no updated phenotype field entered this audit.

## 1. Verified source and Candidate A counts

The source is the AMR Portal `2026-07` phenotype parquet:
1,714,486 rows, 34 columns, 8,666,443 bytes, SHA-256
`ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`.
The file was independently verified and is external to the repository.

For the exact pair filter, there are 20,279 exact-pair rows and 20,232
distinct BioSample IDs. The direct rerun found no near-match antibiotic
variant: the only exact antibiotic value is `ciprofloxacin`.

| Quantity | Count |
|---|---:|
| Exact-pair eligible BioSamples | 4,364 |
| Resistant | 987 |
| Susceptible | 3,377 |
| Assembly-listed eligible BioSamples | 4,093 |
| Assembly-listed resistant | 891 |
| Assembly-listed susceptible | 3,202 |
| Missing assembly accession | 271 |
| Unique assembly accessions | 4,093 |
| Pair BioSamples with multiple rows | 47 |
| Eligible A BioSamples with multiple rows | 38 |
| Eligible A BioSamples with multiple assemblies | 0 |
| Assembly accessions linked to multiple BioSamples | 0 |
| Ambiguous/incomplete isolate metadata among assembly-linked eligible BioSamples | 585 |

The assembly denominator is 93.8% of the 4,364 eligible set
(4,093/4,364). It is an upper bound, not a usable-genome count.

## 2. Assembly, BioSample and isolate linkage

In this exact pair:

- 4,093 eligible BioSamples have one assembly accession.
- No eligible BioSample has more than one assembly accession.
- No assembly accession is associated with more than one eligible
  BioSample.
- No SRA accession is associated with multiple BioSample IDs.
- 585 assembly-linked eligible BioSamples have missing or ambiguous
  `isolate` metadata.
- 162 distinct nonempty `isolate` strings occur for multiple BioSamples
  across the pair, affecting 334 pair-level BioSamples. This is a
  duplicate-candidate signal, not proof that those records are the same
  physical isolate.

The candidate outputs preserve:

- all exact pair rows;
- only the raw `resistance_phenotype` value and an added normalized key;
- the exact MIC sign, measurement and unit fields;
- assembly, SRA, isolate, country, publication, platform, laboratory,
  database and collection fields where available.

Supporting outputs:

- `results/candidate_a_genome_readiness/candidate_a_biosample_manifest.csv`
- `results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv`
- `results/candidate_a_genome_readiness/candidate_a_all_pair_rows.csv`
- `results/candidate_a_genome_readiness/candidate_a_view_a_binary_rows.csv`
- `results/candidate_a_genome_readiness/candidate_a_12_probe_overlap.csv`
- `results/candidate_a_genome_readiness/summary.json`

## 3. Duplicate and duplicate-candidate resolution

Verified mapping facts:

- No exact repeated assembly-to-BioSample or BioSample-to-assembly pattern
  was found within the Candidate A manifest.
- There are 47 pair-level repeated-BioSample records, 38 of them among
  eligible A BioSamples.
- Repeated `isolate` strings require external record reconciliation.

No automatic deduplication was performed. A BioSample and assembly
association is not evidence that the exact genome and AST result came from
the same physical inoculum. The current manifest must not be treated as an
isolate-level analysis table until BioSample/assembly/SRA/isolate/source
records are reconciled.

## 4. 12-genome probe overlap

Two environment-specific observations must remain separate:

- **Workspace result:** the Copilot workspace DNS-preflight failed for both
  NCBI Datasets and ENA. Zero genomes were downloaded.
- **Verified Colab artifact:** the attached Colab archive records 12/12
  accessions retrieved with HTTP 200 and all 12 parsed as valid FASTA.
  The provenance and accession tables are preserved in
  `results/stage2_assembly_probe_2026-12-26_colab/`; the FASTA payloads are
  not committed.

The 12/12 Colab result establishes preliminary retrieval feasibility only.
It does not establish QC status, assembly quality, taxonomic consistency,
or AST-genome isolate linkage.

The workspace 12-accession probe was a DNS-only failure:

- 12/12 accessions: `dns_unavailable`
- 24 endpoint attempts
- zero HTTP requests
- zero downloaded bytes
- no FASTA payload or SHA-256
- no FASTA parsing
- no QC

The attached Colab archive is independently verifiable:

- 12/12 accession rows retrieved
- 12/12 endpoint rows attempted through NCBI Datasets v2
- 12/12 HTTP status 200
- 19,235,302 downloaded bytes in total
- 12/12 valid FASTA parses
- 12 unique payload SHA-256 values
- 12 unique parsed-FASTA SHA-256 values
- archive SHA-256:
  `0cccbda6afd2b567c93daa82f40e2e0f88d99859f9dd94d9280ebf8e927118ad`
- run manifest commit:
  `1943c8b2da5ffea81459810dcf3178ab2c977bf4`
- run manifest `qc_performed`: false

The accession-level payload and FASTA hashes are in
`results/stage2_assembly_probe_2026-12-26_colab/accession_results.csv`.
The three Candidate A overlaps are verified against
`results/candidate_a_genome_readiness/candidate_a_unique_assemblies.csv`.

Three of the 12 accessions overlap assembly-linked Candidate A:

| BioSample | Phenotype | Assembly |
|---|---|---|
| SAMN07291521 | resistant | GCA_003075555.1 |
| SAMN26305165 | susceptible | GCA_023882925.1 |
| SAMN26308665 | susceptible | GCA_023869885.1 |

The overlap establishes that these three accessions are present in the
Candidate A assembly manifest and were retrieved in the Colab run. It does
not establish FASTA taxonomic consistency, genome QC, or AST-genome linkage.
No FASTA payload files are persisted in this repository.

The candidate script can export the complete 4,093-accession unique
assembly list. The existing `scripts/03_probe_assembly_retrieval.py`
remains fixed to the 12-accession sample and is not a full-candidate
retriever. Controlled batch extension would require adding accession-list
input, retry/resume state, endpoint throttling, and explicit accession
logging; this was not implemented or run.

## 5. Proposed genome QC criteria

The following criteria are proposals for human review, not approved or
applied project thresholds.

1. **Basic FASTA validity**
   - Successful parse of nucleotide FASTA.
   - Nonempty headers and sequences.
   - Nucleotide/ambiguity characters documented.
   - Payload and decompressed FASTA SHA-256 recorded.

2. **Assembly quality**
   - QUAST-derived contig count and N50.
   - Assembly length and GC content.
   - CheckM/CheckM2 completeness and contamination.

3. **Contamination and completeness**
   - Published draft-assembly exclusion practice commonly uses
     completeness >=95% and contamination <=5%, but these values are
     operational choices for this project, not clinical standards.
   - GUNC can identify intergenomic/contamination patterns and is a
     complementary screen, not a sole definition of quality.

4. **Taxonomic consistency**
   - GTDB-Tk or FastANI-style species verification against a reference
     database, with the *E. coli* result and ANI/coverage recorded.
   - Taxonomic disagreement or mixed-taxa signals remain excluded pending
     adjudication.

5. **Genome-AST linkage**
   - Verify that the assembly/BioSample/SRA/isolate/source relationship
     resolves to the same physical isolate.
   - Assembly/BioSample listing alone remains insufficient.
   - Ambiguous or conflicting identifiers require review and an exclusion
     or a justified resolution record.

References:

- Parks DH et al. CheckM: assessing the quality of microbial genomes.
  *Genome Research* 2015;25:1043-1055. doi:
  [10.1101/gr.186072.114](https://doi.org/10.1101/gr.186072.114).
- Chklovski A et al. CheckM2: a rapidly scalable and accurate
  genome quality assessment tool. *Nature Methods* 2023;20:1203-1212.
  doi: [10.1038/s41592-023-01940-w](https://doi.org/10.1038/s41592-023-01940-w).
- Gurevich A et al. QUAST. *Bioinformatics* 2013;29:1072-1075. doi:
  [10.1093/bioinformatics/btt086](https://doi.org/10.1093/bioinformatics/btt086).
- Orakov A et al. GUNC: detection of chimerism and contamination in
  prokaryotic genomes. *Genome Biology* 2021;22:178. doi:
  [10.1186/s13059-021-02393-0](https://doi.org/10.1186/s13059-021-02393-0).
- Chaumeil PA et al. GTDB-Tk. *Bioinformatics* 2020;36:1925-1927. doi:
  [10.1093/bioinformatics/btz848](https://doi.org/10.1093/bioinformatics/btz848).
- Jain C et al. FastANI. *Nature Communications* 2018;9:5114. doi:
  [10.1038/s41467-018-07641-9](https://doi.org/10.1038/s41467-018-07641-9).
- Ondov BD et al. Mash. *Genome Biology* 2016;17:132. doi:
  [10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x).

## 6. Retrieval feasibility

The complete candidate accession list is reproducibly available:
4,093 unique assembly accessions. The workspace environment did not
demonstrate technical availability of any endpoint. The attached Colab
archive now provides independently checkable 12/12 retrieval evidence, but
only for the 12-sample set. Full Candidate A retrieval remains unverified.

When Colab artifacts are available, the minimum handoff needed for this
audit is:

- `accession_results.csv` and `endpoint_attempts.csv` for the 12-accession
  run;
- `run_manifest.json` with repository commit, script hash, endpoint results
  and execution timestamp;
- downloaded-byte counts, payload SHA-256 and parsed-FASTA SHA-256 for each
  accession;
- FASTA parse status and basic contig/length/N50/GC statistics;
- confirmation that no FASTA payload or genome QC files are being committed.

Raw FASTA payloads should remain outside Git; only the small, machine-readable
records and checksums need to be committed after human verification.

Full retrieval is technically possible only as a future controlled operation,
not as a verified result. The remaining evidence package is:

1. run a network-enabled 12-accession probe;
2. verify the three Candidate A overlap accessions and other sample slots;
3. approve QC thresholds and link-deduplication rules;
4. only then estimate full-candidate retrieval in controlled batches;
5. expand only after measured batch success and storage constraints.

## 7. Lineage readiness

Candidate A currently has adequate assembly-listed class counts for further
verification but does not satisfy a demonstrated genomic-usability gate:

- no retrieved and checked genome set;
- no genome-level QC-passed count;
- no validated BioSample/AST/genome mapping;
- no duplicate-free isolate table;
- no lineage assignments;
- no cluster sizes or held-out class support;
- no leakage-safe split.

The provisional D-008 threshold of at least 10 lineages is **not
satisfied by evidence**. No lineage clustering or model work was performed.

## 8. Outstanding blockers and exact next actions

1. Run the documented 12-accession probe in a network-enabled runtime.
2. Verify that the Candidate A overlaps are retrievable and preserve
   accession-level checksums and FASTA parse results.
3. Human-review and document QC thresholds before applying them.
4. Resolve the `isolate`/SRA/BioSample/assembly linkage policy. Do not
   automatically deduplicate.
5. Apply QC and linkage rules only after their scope and thresholds are
   frozen.
6. Build the isolate-level denominator and report R/S after QC.
7. Establish lineage clusters and held-out R/S support.
8. Only after these gates may Stage 3 model work begin.

No D-010 entry was changed and no phenotype label was selected or modified.
