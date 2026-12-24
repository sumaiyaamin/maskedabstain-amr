# Data inspection log

Two kinds of evidence are kept apart. Nothing in section A comes from code in this repository.

## Terminology
- **assembly-listed**: the portal lists an assembly accession for the BioSample (what the script counts).
- **genomic-usable**: reserved for BioSamples whose assembly is verified retrievable, passes QC, and has a validated AST-genome link (not yet checked; DECISIONS D-014 F5).

## A. Preliminary manual findings (user-run in Colab, user-reported, NOT script output, not independently reproduced by me)
Procedure reported by the user: range request to the EBI endpoint returned HTTP 206; `phenotype.parquet` downloaded with Python `requests`; opened locally with DuckDB; schema inspected with `DESCRIBE`; manual SQL on organism variants, antibiotic variants, phenotype distributions for the E. coli-ciprofloxacin subset, missingness, unique BioSample and assembly counts. Release used: not stated (record it; expected 2026-07).

E. coli-ciprofloxacin (as reported; the exact SQL filters were not shown to me):
| Quantity | Value |
|---|---|
| rows | 20,279 |
| unique BioSample_ID | 20,232 |
| unique assembly_ID | 12,803 |
| rows missing assembly_ID | 7,438 |
| rows missing CLSI updated phenotype | 8,270 |
| rows missing EUCAST updated phenotype | 6,367 |
| rows missing resistance_phenotype | 3,553 |
| CLSI "resistant" while resistance_phenotype "susceptible" | 145 rows |
| EUCAST "susceptible" while resistance_phenotype "resistant" | 127 rows |

Reading of the numbers (arithmetic only): 20,279 rows vs 20,232 BioSamples means about 47 rows are repeats of a BioSample. 7,438 of 20,279 rows (36.7%) have no assembly, so at most 12,841 rows can have a genome (assembly count 12,803 distinct). These are not yet counts of usable isolates.
Not yet inspected: K. pneumoniae-meropenem; AST-standard distribution, duplicates, lineage count (user is running further diagnostics).

## B. Script output and test status
No output from the real EBI file has been produced by this repository's script. Test status, kept apart:
| Kind | What | Status |
|---|---|---|
| Helper tests | `tests/test_download_helpers.py`: HEAD ok, HEAD refused (405) with Range fallback, no Content-Length, resume, truncated stream, `is_parquet`, four incorrect-Content-Range cases (wrong start/total/length, missing header) and a validator unit test (11 tests, local HTTP server, authoring sandbox) | **passed** (12 passed together with the metrics test); with the range validation disabled, 5 of them fail. Says nothing about the EBI server |
| Synthetic-data test | `tests/test_inspect_smoke.py` (hand-made parquet incl. an assembly-on-another-row case, a case/whitespace spelling case, a value+NULL label case and a CLSI+NULL standard case; expected counts re-derived by hand in plain Python) | written, **not run** (needs duckdb). Must pass in Colab |
| EBI server behaviour | HEAD support, Accept-Ranges, Content-Length | **unverified** (host blocked in the sandbox; user saw HTTP 206 for a Range request) |
| Real inspection | script SQL on the downloaded EBI `phenotype.parquet` | **not run** |
The SQL in the script has therefore never been executed anywhere (the SQL was also rewritten after D-014 corrections, so any earlier hand-check no longer applies). Syntax or column-name errors are possible.

## C. Field semantics and provenance (checked against official EMBL-EBI pages, 2026-12-22)
Verified from https://www.ebi.ac.uk/amr/developers/ (schema) and https://www.ebi.ac.uk/amr/about/ :
- `resistance_phenotype`: "The final result of the interpretation (e.g. susceptible, non-susceptible, resistant)". Values include non-susceptible, so it is not strictly binary.
- `Updated_phenotype_CLSI` / `Updated_phenotype_EUCAST`: "updated AST phenotype based on CLSI / EUCAST standards". About page: "Additional SIR phenotype inferences were performed using the latest CLSI and EUCAST breakpoint values through the AMR R package (v3.0.0)."
- `ast_standard`: "standard or guideline used for AST (e.g. CLSI, EUCAST)"; `measurement`: raw MIC or zone diameter; `laboratory_typing_method`: test method.
- Database construction (About page): sources include PATRIC, NCBI antibiograms, NARMS, NDARO, CDC, COMPARE, PathogenWatch, Microreact, PubMLST and literature datasets; each entry is a BioSample + antibiotic with a measurement, an SIR phenotype, or both; "a de-duplication process was finally implemented to merge duplicate entries and remove unresolved phenotype conflicts"; only clearly inconsistent entries were manually curated. Preprint: Dickens et al. 2025, doi:10.1101/2025.11.12.688105 (not yet read).
- Assemblies come from AllTheBacteria (Shovill), annotation from mettannotator/AMRFinderPlus.

**Plausible, NOT verified (hypotheses to test, not facts):**
1. Updated_* values are re-interpretations of the stored measurement with current breakpoints, so they would be missing when there is no measurement, and could differ from the original submitted call because breakpoints changed over time (ciprofloxacin breakpoints for Enterobacterales were revised by both CLSI and EUCAST). If true, disagreements would concentrate in particular MIC values/years. This can be checked on the data by cross-tabulating the disagreements against `measurement`, `collection_year` and `ast_standard`.
2. `resistance_phenotype` may be the originally reported/reconciled call; the official text does not say whether it is source-reported or derived, nor which breakpoint version it used. UNVERIFIED.
3. No breakpoint-version field exists in the documented schema, so the breakpoint edition behind any label cannot be read from the file.
Open questions for the maintainers or the preprint: how `resistance_phenotype` is set when both a source call and a measurement exist; whether it is ever overwritten by the Updated_* fields; what `used_ECOFF` records.
Consequence for the design: the choice of label field is a methodological decision (D-010). No field is chosen yet.

### C2. Evidence on the breakpoint hypothesis (status: PARTIAL, hypothesis remains unverified for this dataset)
- Supported in general: Humphries, Hindler, Shaffer, Campeau, "Evaluation of Ciprofloxacin and Levofloxacin Disk Diffusion and Etest Using the 2019 Enterobacteriaceae CLSI Breakpoints", J Clin Microbiol, doi:10.1128/jcm.01797-18 (page read via scrape). It states that some MICs are "susceptible by the 2018 breakpoints and not susceptible by the 2019 breakpoints", i.e. CLSI changed ciprofloxacin breakpoints for Enterobacteriaceae between 2018 and 2019. The numeric 2018/2019 values were not extracted by me; do not quote them from this log.
- EUCAST history for ciprofloxacin: NOT verified.
- NOT established: that breakpoint revisions explain the 145 and 127 disagreements in this file. The portal does not record which breakpoint edition produced `resistance_phenotype`, so the test is empirical: the script's `disagreement_by_year_*`, `disagreement_by_measurement_*` and `disagreement_by_standard_method_*` tables show where disagreement concentrates. If the disagreements sit at MIC values between the old and new breakpoints and at earlier collection years, that would be consistent with the hypothesis; if not, another explanation (source calls, unit or method issues, curation) is needed. No target label is selected.

## D. First real run of the repository script (user-run in Colab, user-supplied output; not reproduced by me)
Run with commit aff7a6e, release 2026-07, local parquet: 8,666,443 bytes, sha256 `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`, 1,714,486 rows, 34 columns. The script ran to completion on the real file and printed every section for both pairs. The output file contains no pytest result, so the synthetic-test status is still unknown to me.

**Defect found in this run (D-019): the K. pneumoniae-meropenem pair included combination rows.** From the printed `antibiotic_name_variants`:
| Quantity (as printed) | Value |
|---|---|
| `meropenem` rows / BioSamples | 8,073 / 8,057 |
| `meropenem-vaborbactam` rows / BioSamples | 57 / 57 |
| `totals` under the old filter | 8,130 rows, 8,063 BioSamples, 6,904 assemblies listed |
Derived by arithmetic only (not a rerun): the union is 8,063 BioSamples, so 8,057 + 57 - 8,063 = 51 BioSamples have both names and 6 BioSamples have only the vaborbactam name. Under the exact filter the pair has 8,073 rows and 8,057 BioSamples. Any other BioSample-level K. pneumoniae count can move by at most 57 (one BioSample per removed row); the assembly-listed counts, label counts, conflicts and every usability row need the rerun. The printed K. pneumoniae tables are **superseded and must not be used**.

E. coli-ciprofloxacin: the only antibiotic variant was `ciprofloxacin` (20,279 rows, 20,232 BioSamples), so the E. coli tables are unaffected by this defect and match the earlier manual counts (rows, BioSamples, 12,803 assemblies, 7,438 rows without assembly). The `Campylobacter coli` / `Streptococcus pneumoniae` lines are diagnostic substring matches only.
