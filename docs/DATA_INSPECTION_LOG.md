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
| Synthetic-data test | `tests/test_inspect_smoke.py` (hand-made parquet incl. an assembly-on-another-row case, a case/whitespace spelling case, a value+NULL label case, a CLSI+NULL standard case, an empty-string assembly and near-miss species/antibiotic rows) | **passed** in the user's Colab on commit 27088b3: `12 passed in 11.76s` (11 helper tests + this test, no skips), user-reported |
| EBI server behaviour | HEAD support, Accept-Ranges, Content-Length | **unverified** (host blocked in the sandbox; user saw HTTP 206 for a Range request) |
| Real inspection | script on the downloaded EBI `phenotype.parquet` (2026-07) | **ran to completion** (user-run, output supplied). First run exposed the pair-filter defect (D-019); rerun with the exact filter on commit 27088b3 matched expectations |
History: the SQL first ran on the real file on 2026-12-24 (commit aff7a6e), which exposed D-019; the corrected script (27088b3) then passed the synthetic test and re-ran on the real file. The EBI server's HEAD/Range behaviour was not tested by these runs (the file was already cached locally; `download` was null). Syntax or column-name errors are possible.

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

## E. Corrected K. pneumoniae-meropenem counts (exact pair filter, release 2026-07; user-run rerun on commit 27088b3, not reproduced by me)
Pair filter reconciliation (both pairs): K. pneumoniae exact species + exact antibiotic (used) 8,073 rows / 8,057 BioSamples; exact species + antibiotic LIKE (diagnostic only) 8,130 / 8,063 (reproduces the old contaminated counts); species LIKE epithet + exact antibiotic (diagnostic only) 10,416 / 10,400. E. coli: used 20,279 / 20,232; exact species + LIKE antibiotic 20,279 / 20,232; species LIKE epithet + exact antibiotic 22,144 / 22,070. `meropenem-vaborbactam` is flagged `in_pair_filter = False` and printed as excluded. E. coli sections other than the three filter diagnostics are identical to the previous run (order-insensitive comparison).

| K. pneumoniae-meropenem | Old filter (superseded) | Exact filter |
|---|---|---|
| rows / BioSamples | 8,130 / 8,063 | 8,073 / 8,057 |
| distinct assembly accessions listed (`n_assemblies`) | 6,904 | 6,898 |
| rows without assembly | 1,191 | 1,159 |
| `resistance_phenotype` rows: susceptible / resistant / intermediate / NULL / susceptible-dose dependent | 3,091 / 1,842 / 175 / 3,021 / 1 | 3,050 / 1,826 / 175 / 3,021 / 1 |
| BioSamples (susceptible / resistant) | 3,076 / 1,821 | 3,048 / 1,821 |
| BioSamples with a resistant or susceptible row; with multiple rows; with both resistant and susceptible | 4,876; 56; 21 | 4,869; 6; 0 |
| BioSamples with multiple rows (all pair rows) | 65 | 14 |
| BioSamples with multiple non-missing normalized resistance_phenotype values | 23 | 1 |
The label rows removed (41 susceptible + 16 resistant) add up to the 57 `meropenem-vaborbactam` rows. **The 21 resistant-and-susceptible conflicts in the first run were an artifact of mixing meropenem and meropenem-vaborbactam rows.**

Corrected `usability_summary` (assembly-listed = upper bound, not verified genomic usability; lineage criterion not evaluated; target label still open):
| View | interpretable | conflicting | non-binary consistent | binary-eligible (R / S) | assembly-listed binary (R / S) |
|---|---|---|---|---|---|
| A resistance_phenotype, CLSI rows | 2,671 | 0 | 63 | 2,608 (870 / 1,738) | 2,231 (709 / 1,522) |
| B resistance_phenotype, EUCAST rows | 1,348 | 1 | 99 | 1,248 (419 / 829) | 1,069 (330 / 739) |
| C Updated_phenotype_CLSI | 6,253 | 1 | 242 | 6,010 (2,665 / 3,345) | 5,304 (2,107 / 3,197) |
| D Updated_phenotype_EUCAST | 6,254 | 4 | 513 | 5,737 (2,150 / 3,587) | 5,041 (1,619 / 3,422) |
The D-008 count flags are True in all four views on these assembly-listed counts. That is not a feasibility decision (lineages not evaluated, label field open, assembly listing unverified). These are descriptive counts only: no label was selected, no deduplication or filtering of study data was done.

## F. Diagnostics added after the Step 3 report (branch review/inspection-diagnostics; STATUS: validated on synthetic data and run on the real release 2026-07, see F2; branch NOT merged)
Diagnostic only; no label selection, deduplication, filtering or training; `configs/study.yaml` unchanged. New per-pair CSV sections:
- `usability_by_country`: for each of the four views (separate rows, never pooled) and each country. **Country assignment rule (per BioSample, over its pair rows):** a missing country is the value `<NULL>` (SQL NULL is mapped before comparing, so it is never dropped); one distinct stored value (including `<NULL>`) is assigned as is; **more than one distinct value (missing on one row and a country on another, or two countries) is assigned the explicit bucket `<MULTIPLE>`**, not an arbitrary minimum; an empty-string country stays `` (exact stored value). `n_country_values_gt1` counts the BioSamples in the row that had more than one value. Columns: interpretable, conflicting, non-binary-consistent, resistant, susceptible, and assembly-listed resistant/susceptible BioSamples. Sums over countries reconcile with `usability_summary` (checked in the synthetic test).
- `assembly_accession_prefixes`: pair rows with a non-empty `assembly_ID`, grouped by the text before the first digit of the trimmed accession (GCA_, GCF_, ERZ, ...): rows, BioSamples, distinct accessions (raw and trimmed), rows matching the NCBI assembly format by regex (not an existence check), rows with surrounding whitespace.
- `assembly_sharing_summary`, `assembly_sharing_distribution`, `assembly_sharing_examples`: accessions listed for more than one BioSample, within the pair rows only (sharing through other antibiotics is not checked); examples capped at 100 and show how many distinct non-missing `resistance_phenotype` values the sharing BioSamples carry.
Test status: the synthetic test is extended (third pair for accession cases, country-table reconciliation). It has **not been run** (duckdb unavailable in the authoring sandbox). The expected values were re-derived independently in plain pandas from the same synthetic rows and matched the hand-derived values for the country tables and the accession counts; that checks the expectations, not the SQL. The SQL has never been executed.

### F2. Real-data validation of the section F diagnostics (user-run in Colab, 2026-12-25; recorded by Claude from the pasted output)
Provenance (user-pasted command output): commit `32eeda05208a487c8b0aa2198b961571c95fcbe7` on branch `review/inspection-diagnostics`; `git status` showed only untracked paths (`maskedabstain-amr/`, `results/tables_diag_32eeda0/`), i.e. no tracked file modified; config comparison with origin/main: PASS (`configs/study.yaml` unchanged); SHA-256 of `scripts/01_inspect_amr_portal.py` = `4ef99332fc58ab4432c95e732f0ba97e6fcb82d1e2c148cbfbc2e8047abfce13` (equals the hash of that file at 32eeda0, checked by Claude with `git show`); parquet SHA-256 `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`. Tests in Colab with DuckDB: `13 passed` (includes the synthetic SQL test). Outputs in `results/tables_diag_32eeda0/` (not versioned). The manifest does not yet carry provenance fields (change held on `review/manifest-provenance`), so this paragraph is the provenance record for this run.
Checks done by Claude on the pasted output (parsed programmatically, not by eye):
- All 54 sections that existed before are identical to the previous real run (order-insensitive comparison).
- `usability_by_country`, summed over countries, reconciles exactly with `usability_summary` for all four views of both pairs on interpretable, conflicting, non-binary, resistant, susceptible, assembly-listed resistant and assembly-listed susceptible BioSamples; `n_country_values_gt1` = 0 everywhere.
- Real data contain the country values `<NULL>` only (no `<MULTIPLE>`, no empty string); those two branches are exercised by the synthetic test only.
- Accessions: E. coli 12,841 rows / 12,803 BioSamples / 12,803 distinct accessions; K. pneumoniae 6,914 / 6,898 / 6,898. All prefix `GCA_`, all match the NCBI assembly-format regex (format only, not existence), no surrounding whitespace, no accession shared by more than one BioSample (within the pair rows). Row counts equal rows minus missing-assembly rows in `totals`.
No implementation defect was found. Observations for follow-up are in the review thread, not decisions: assembly listing is strongly country/study dependent (e.g. E. coli view B Norway 1,890 binary-eligible BioSamples, 4 assembly-listed), and the EUCAST-updated E. coli label shows censored-MIC disagreements (`<=0.5`, `<=1`) that are under investigation; no conclusion about view D is drawn.
