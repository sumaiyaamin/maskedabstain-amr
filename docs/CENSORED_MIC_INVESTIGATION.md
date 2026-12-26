# Censored ciprofloxacin MIC and EUCAST phenotype investigation

**Status: real-data inspection executed against a checksum-matched 2026-07 file.** The original dataset was provided through the workspace upload after the official-host download attempt failed on DNS. The uploaded file matches the historically recorded size and SHA-256 exactly, was left unchanged, and was successfully read and analyzed. No phenotype field was selected, no label was changed, no pair or view was selected, and the main model experiment remains unstarted. Recovery and execution provenance are in [`CENSORED_MIC_EXECUTION_LOG.md`](CENSORED_MIC_EXECUTION_LOG.md).

## Executive summary

The versioned AMR R package source provides a concrete explanation to test, but does not establish how the AMR Portal generated its labels. For *E. coli* ciprofloxacin in the EUCAST 2025 table, the Enterobacterales MIC row is **S ≤0.25 mg/L, R >0.5 mg/L, ATU 0.5 mg/L**. Thus `<=0.5` cannot represent an R result under those cutoffs; it can include susceptible and ATU-range values. `<=1` spans both non-resistant and resistant values, so the reported bound alone cannot determine S/I/R. Exact 0.5 is the table's ATU, while exact 1 is above the R breakpoint. Earlier EUCAST breakpoint data in AMR v3.0.0 record different ciprofloxacin limits in 2013–2016 (S ≤0.5, R >1) than in 2017–2025 (S ≤0.25, R >0.5).

The AMR v3.0.0 code has an explicit default for capped MICs. Under its default `"standard"` setting, a `<=` value at the R breakpoint is returned as non-interpretable (`NI`); values above the R breakpoint are returned as R. That source behavior would not produce the reported 1,768 R calls at `<=0.5` if the operator, value, organism, antibiotic, and EUCAST breakpoint row were passed as expected. This mismatch is material, but it is **not proof of a Portal error**: the Portal's public documentation does not provide the historical invocation, options, input construction, or preprocessing code.

The historical Colab CSV/JSON outputs remain unavailable, but the uploaded parquet is byte-for-byte consistent with the recorded reference checksum. The four-category results and historical all-unit raw-versus-updated counts were reproduced; final review found that the historical exact/censored subgroups also included non-mg/L rows. Corrected exact/censored comparisons now use mg/L only and are recorded separately. Independent DuckDB queries confirmed the key denominators. The run also quantifies BioSample-level duplicates, all four phenotype views, metadata strata, progressive matched comparisons, and assembly listing. Assembly listing is not genome retrieval or QC.

## Evidence inventory

| Artifact | Source/version | SHA-256 | Execution/reproducibility status |
|---|---|---|---|
| Uploaded `phenotype.parquet` | User-provided workspace artifact, claimed as AMR Portal release 2026-07 | `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62` | **Verified:** 8,666,443 bytes; Parquet-readable; 1,714,486 rows and 34 columns. SHA-256 exactly matches the historical reference. Used in place without copying or modifying. |
| Censored-MIC script | `review/censored-mic-inspection`, commit `18fb9b1f58fef4dfde6dc8a58e8c11571cced851`, `scripts/02_inspect_censored_mic.py` | `05c25f792e09abd343720bd7f32704065958e88cebdc7887d153c11d0138b496` | Recovered from the remote branch and inspected. Original code is a row-summary script; it combines `<=0.5` and `<=1` in its exposure flag and its view table covers only updated-label views C/D. |
| Historical synthetic test | Same branch, `tests/test_censored_mic.py` | `81d82baa21bcb8f8f55baa1b26a11c7b024dcee1e617b0c07f49f49ca4673101` | Recovered and reviewed. The prompt reports `13 passed` on Colab, but no run log is present; that result is not independently verifiable here. |
| Historical Colab real-data output | User-reported directory `results/tables_censored_mic_18fb9b1` | Not available | Historical files were not recovered and cannot be distinguished from the new first-pass run now stored at that same path. No original Colab CSV/JSON or run manifest was available. |
| Inspection-diagnostics branch | `review/inspection-diagnostics`, tip `e9301b376f2659c887d5ea2fa9225bea14ee672c`; feature commit `033caa8` | Prior real run log records script hash `4ef99332fc58ab4432c95e732f0ba97e6fcb82d1e2c148cbfbc2e8047abfce13` | Branch was recovered. The log records a user-run Colab validation on `32eeda0`, 13 tests passed, and outputs at `results/tables_diag_32eeda0`; those outputs are not versioned or present here. |
| AMR Portal release-prep source | `EBI-Metagenomics/amr-portal`, `2026_07_release_prep`, commit `41addfd856238188bb6a2c4938e5397c9d6bfe83` | Source commit recorded; no source artifact copied into this repository | Retrieved and inspected. The public CABBAGE preparation script is a CSV column-name converter; the public portal ETL configuration formats a display measurement. Neither exposes the phenotype-inference call. |
| EUCAST v15.0 workbook copy | AMR R package tag `v3.0.0`, `data-raw/v_15.0_Breakpoint_Tables.xlsx` | `a84b3e2c27d2eea0bc5f3d8e187deea0841f762c8aa9c1956eb62d5302c99a22` | Retrieved from the version-pinned AMR source. The workbook's Enterobacterales sheet and table row were read. The official EUCAST host could not be fetched from this environment, so the original hosting page was not independently checked. |
| AMR v3.0.0 breakpoint data | AMR tag `v3.0.0`, `data-raw/datasets/clinical_breakpoints.txt` | `0df7871effc372e8b828aa8faada197be621ccdcfe2be4ab2f9b027a01c97aeb` | Retrieved and parsed. Confirms the year-labelled values stored in that release; this is package data, not a substitute for each original annual EUCAST workbook. |
| AMR 2026 package comparison | AMR tag `v3.1.1`, same dataset path; tag commit `92f8386f772995c6950dbc222b7f963152a6017a` | `1c887683893bbd45a404f4d5c88e7996803be3b257211668cabeb85f40c85031` | Retrieved and parsed as a comparison only; not evidence of what the Portal release used. Its EUCAST 2026 row cites table v16.1 and retains 0.25/0.5. |
| New reproducible inspection code | Current work branch `investigation/censored-mic-evidence` | Recorded in the run manifest | `scripts/02_inspect_censored_mic.py` and `tests/test_censored_mic.py` are new/updated. Synthetic tests and the real-data run completed. |

The local repository is a shallow checkout at `698b0cb`; remote review branches were recovered for source inspection. Searches found no cached original or historical Colab result files. An authorized download from the official 2026-07 endpoint failed because this runtime could not resolve `ftp.ebi.ac.uk`; the subsequently provided file matched the historical SHA-256 and size exactly. No alternative release was used. The definitive unit-corrected real-data outputs are in `results/censored_mic_final_2026-12-26_mg_l_final/`; earlier runs are preserved in distinct output directories.

## EUCAST breakpoint evidence

The relevant official source is the **EUCAST Clinical Breakpoint Tables for interpretation of MICs and zone diameters, version 15.0 (2025; valid from 1 January 2025)**, Enterobacterales sheet, ciprofloxacin row for indications other than meningitis. The EUCAST archive landing page is [Clinical breakpoints](https://www.eucast.org/clinical_breakpoints/). A copy of the v15.0 workbook is archived in the version-pinned [AMR v3.0.0 source tree](https://github.com/msberends/AMR/blob/v3.0.0/data-raw/v_15.0_Breakpoint_Tables.xlsx).

The workbook columns are “S ≤”, “R >”, and “ATU”. The Enterobacterales ciprofloxacin row gives **S ≤0.25 mg/L, R >0.5 mg/L, ATU 0.5 mg/L**. The meningitis row is different (S ≤0.125, R >0.125); the dataset does not identify meningitis as the indication, so this report uses the non-meningitis row and flags indication provenance as unresolved.

| Reported measurement | What the 2025 table permits | Distinction from an exact value |
|---|---|---|
| `<=0.5 mg/L` | The underlying value is no greater than 0.5, so it does not cross the strict `>0.5` R threshold. It may be S or at the 0.5 ATU; the interval cannot imply R. | Not equivalent to exact 0.5; it includes values below the ATU. |
| Exact `0.5 mg/L` | Exactly at the 0.5 ATU; the EUCAST table does not simply call this R. | AMR v3's two-threshold data model maps the gap to I; that is package behavior, not the table's ATU notation. |
| `<=1 mg/L` | The interval spans values at or below the 0.5 R boundary and values above it. It cannot be assigned a unique S/I/R class from the reported interval alone. | Not equivalent to exact 1. |
| Exact `1 mg/L` | Above the 0.5 R breakpoint and therefore R under the 2017-and-later limits. | Under the older 2013–2016 limits, exact 1 is not above the R breakpoint. |

The AMR v3.0.0 `clinical_breakpoints` data record these non-meningitis MIC cutoffs for Enterobacteriaceae/Enterobacterales as:

| Guideline year in AMR v3.0.0 data | S breakpoint | R breakpoint (EUCAST uses `>`) |
|---|---:|---:|
| 2013–2016 | 0.5 | 1 |
| 2017–2025 | 0.25 | 0.5 |

The historical change means that the interpretation of exact 0.5 and exact 1 depends on the edition. The dataset has `collection_year`, not a verified AST test date or the breakpoint edition applied by the originating laboratory. Collection year is not a substitute for test date. AMR v3.0.0 (package metadata dated 2025-06-01) includes `EUCAST 2025`; the Portal's published description says AMR v3.0.0 was used for additional phenotype inference. The 2026-07 Portal edition therefore cannot be assumed to have used EUCAST 2026 tables. The later AMR v3.1.1 reference data labels its current Enterobacterales row `EUCAST 2026` / table v16.1, with the same 0.25 and 0.5 cutoffs; this later package was checked only as a comparison.

## AMR Portal implementation findings

**Confirmed from public documentation and version-pinned code**

- The Portal's [about page at the release-prep commit](https://github.com/EBI-Metagenomics/amr-portal/blob/41addfd856238188bb6a2c4938e5397c9d6bfe83/portal-static/src/content/about.md#L14) says additional SIR inferences used the latest CLSI/EUCAST breakpoints through the AMR R package **v3.0.0**. It does not specify function arguments, package options, or the exact selected annual edition.
- AMR v3.0.0 `DESCRIPTION` is version 3.0.0, dated 2025-06-01. Its stored breakpoint data includes `EUCAST 2025`.
- AMR [`as.mic()`](https://github.com/msberends/AMR/blob/v3.0.0/R/mic.R#L160-L230) recognizes and retains `<=`/`>=` operators in a MIC object, including the Unicode `≤` normalization.
- AMR [`as.sir.mic()`](https://github.com/msberends/AMR/blob/v3.0.0/R/sir.R#L602-L640) defaults to guideline EUCAST and `capped_mic_handling = "standard"` unless overridden by an argument or package option.
- In that default mode, the [`as.sir` documentation and implementation](https://github.com/msberends/AMR/blob/v3.0.0/R/sir.R#L42-L60) state that capped values within the breakpoint range, and `<=` at the R breakpoint, return `NI`. The MIC implementation special-cases `<=` equal to the R breakpoint as `NI`, then calls EUCAST R only when the numeric value is **greater than** the R breakpoint ([source logic](https://github.com/msberends/AMR/blob/v3.0.0/R/sir.R#L1739-L1780)). Thus, given the v3.0.0 0.5 R breakpoint, `<=0.5` is expected to be NI under default settings; `<=1` is classified R by the package's numeric-limit rule even though the interval itself spans lower values. This behavior is a software rule, not an independent validation that the interval is clinically unambiguous.
- The Portal's public [CABBAGE preparation script](https://github.com/EBI-Metagenomics/amr-portal/blob/41addfd856238188bb6a2c4938e5397c9d6bfe83/scripts/cabbage_data_prep/main.py) converts column names. The release ETL's `gen_measurement` expression formats sign/value/units for display; it does not expose the inference call. No public source in the checked release branch reproduces `Updated_phenotype_EUCAST`.

**Not recovered:** the exact AMR R call used by the CABBAGE build, R/package lockfile for the label-generation job, selected guideline version, `capped_mic_handling` and other options, conversion of `measurement_sign` plus `measurement`, specimen/indication handling, handling of missing units, or any post-inference transformations. The public record therefore does not establish whether the Portal passed a signed MIC object, stripped the operator, supplied a different breakpoint reference, or overrode defaults. The reported `<=0.5` R labels do not match the default v3.0.0 interpretation path under the 2025 Enterobacterales cutoffs, but the unavailable pipeline prevents attributing the discrepancy to a specific implementation defect.

## Four measurement categories: reproduced real-data results

Pair filter: exact trimmed, case-insensitive `species = Escherichia coli` and `antibiotic_name = ciprofloxacin`. A category requires `measurement_units` normalized to `mg/L`, the listed operator (`<=`/`≤` or `=`/`==`), and the exact decimal bound. Rows are observations; BioSample counts are distinct non-null `BioSample_ID`. Raw and updated label disagreement denominators include rows where both compared labels are non-empty after trim/case normalization. Assembly-listed means at least one non-empty `assembly_ID` on a pair row for that BioSample; it does not imply retrieval, QC, or validated AST-genome linkage.

| Category | Rows / BioSamples | Assembly-listed BioSamples | Raw R / I / S / missing | Updated EUCAST R / I / S | Updated CLSI R / I / S / missing | Raw-to-EUCAST compared / disagreement |
|---|---:|---:|---|---|---|---:|
| `<=0.5 mg/L` | 1,768 / 1,768 | 1,765 | 0 / 0 / 1,620 / 148 | 1,768 / 0 / 0 | 0 / 0 / 0 / 1,768 | 1,620 / 1,620 (100%) |
| Exact `0.5 mg/L` | 186 / 186 | 153 | 92 / 43 / 33 / 18 | 0 / 186 / 0 | 0 / 186 / 0 / 0 | 168 / 125 (74.40%) |
| `<=1 mg/L` | 135 / 135 | 100 | 0 / 0 / 134 / 1 | 135 / 0 / 0 | 0 / 0 / 0 / 135 | 134 / 134 (100%) |
| Exact `1 mg/L` | 460 / 460 | 442 | 43 / 15 / 140 / 262 | 460 / 0 / 0 | 460 / 0 / 0 / 0 | 198 / 155 (78.28%) |

The row counts and updated-EUCAST class counts reproduce the handover values. All four groups have one row per BioSample and **zero BioSample overlap across the four categories**. In the full E. coli–ciprofloxacin subset there are 20,279 rows and 20,232 BioSamples; 20,185 have one row and 47 have exactly two. Category-specific counts are therefore not inflated by repeated rows. The per-category CSV also gives CLSI-updated labels, distinct assembly accessions, and separate raw/updated compared denominators.

The updated CLSI field is missing on every `<=0.5` and `<=1` row; it is intermediate for all exact 0.5 rows and resistant for all exact 1 rows. Its raw-versus-updated comparisons are therefore limited to exact categories here: 125/168 disagreements at exact 0.5 and 155/198 at exact 1.

The historical aggregate raw-versus-updated comparisons were reproduced directly from the uploaded parquet. All-row comparisons cover all reported measurement units. The historical exact/censored operator groups were not filtered to MIC units; they combine mg/L, zone-diameter (`mm`), and missing-unit records. Those historical subgroups are retained for traceability but must not be interpreted as MIC-only results. “Exact” means `measurement_sign` is `=` or `==`; “censored” means `<`, `<=`, `≤`, `>`, `>=`, or `≥`. Comparisons require both labels to be nonmissing and are calculated per row; distinct BioSamples are shown separately.

| Updated field | Scope | Compared rows / BioSamples | Disagreements rows / BioSamples | Row rate |
|---|---|---:|---:|---:|
| EUCAST | All rows | 10,359 / 10,355 | 2,356 / 2,356 | 22.74% |
| EUCAST | Exact operator, all units | 1,478 / 1,477 | 598 / 598 | 40.46% |
| EUCAST | Censored operator, all units | 8,881 / 8,880 | 1,758 / 1,758 | 19.80% |
| CLSI | All rows | 8,605 / 8,601 | 612 / 612 | 7.11% |
| CLSI | Exact operator, all units | 1,478 / 1,477 | 608 / 608 | 41.14% |
| CLSI | Censored operator, all units | 7,127 / 7,126 | 4 / 4 | 0.06% |

The all-unit historical operator groups include 829 exact-operator `mm` rows and 7 exact-operator rows with missing units; they also include 7 censored-operator `mm` rows and 75 censored-operator rows with missing units. This explains why those historical exact/censored results differ from MIC-only comparisons. The historical combined `<=0.5`/`<=1` EUCAST disagreement group remains 1,754/1,754; excluding those bounds from the all-unit EUCAST comparison leaves 8,605/602 (7.00%). Those are all-unit aggregates; the MIC categories remain separate.

The corrected MIC-only comparison below filters to normalized `measurement_units = mg/L`. It is the relevant operator comparison for MICs; complete row and BioSample denominators are in `disagreement_by_mic_operator.csv`.

| Updated field | MIC operator scope | Compared rows / BioSamples | Disagreements rows / BioSamples | Row rate |
|---|---|---:|---:|---:|
| EUCAST | All mg/L rows | 10,005 / 10,002 | 2,294 / 2,294 | 22.93% |
| EUCAST | Exact mg/L | 1,131 / 1,130 | 537 / 537 | 47.48% |
| EUCAST | Censored mg/L | 8,874 / 8,873 | 1,757 / 1,757 | 19.80% |
| CLSI | All mg/L rows | 8,251 / 8,248 | 540 / 540 | 6.54% |
| CLSI | Exact mg/L | 1,131 / 1,130 | 537 / 537 | 47.48% |
| CLSI | Censored mg/L | 7,120 / 7,119 | 3 / 3 | 0.04% |

Row and BioSample denominators differ because some BioSamples have repeated compared rows. In the MIC-only groups, one BioSample has repeated exact rows for each updated standard; disagreement BioSample counts equal disagreement rows. Missing labels are excluded, not counted as agreements. The corresponding all-unit and MIC-only tables are respectively `disagreement_by_operator.csv` and `disagreement_by_mic_operator.csv` in `results/censored_mic_final_2026-12-26_mg_l_final/`; the previous `results/censored_mic_final_2026-12-26/` operator table preserves the historical all-unit grouping.

Source metadata strata are in `metadata_stratification.csv` and `metadata_missingness.csv`, separately for each MIC category and each of AST standard, method, platform, database, collection year, and publication. For `<=0.5`, all 1,768 observations are broth dilution; among comparable raw/EUCAST rows, CLSI-standard records are 1,597/1,597 disagreements and EUCAST-standard records 18/18. For `<=1`, 102 CLSI broth-dilution observations with both labels are 102/102 disagreements. These rows are descriptive, not independent samples or causal evidence; publication/year/source are confounded, and missingness is substantial.

Matched comparisons use exact metadata strata with missing fields excluded and counted. For `<=0.5` versus exact 0.5, matching on AST standard + method yields two common strata (1,615 censored and 132 exact observations); updated EUCAST is R for all `<=0.5` and I for all exact 0.5 in these matched groups. Adding platform leaves only a CLSI broth-dilution/Vitek stratum (2 vs 30 rows); adding database retains that same stratum. For `<=1` versus exact 1, AST standard + method yields one common CLSI broth-dilution stratum (102 vs 146 rows); updated EUCAST is R for both. Adding platform leaves CLSI broth-dilution/Sensititre (99 vs 5 rows), and adding database leaves 99 vs 3. The full standard+method+platform+database+publication scheme has no common group for either comparison; publication-only matching is also sparse/unavailable. Relaxed comparisons change the target populations and do not establish causality. Details and unmatched counts are in `matched_group_details.csv` and `matched_group_summary.csv`.

## BioSample-level impact across views A–D

The view definitions follow the study: A/B are raw `resistance_phenotype` on CLSI-/EUCAST-standard rows; C/D use the updated CLSI/EUCAST fields on all exact-filtered pair rows. A BioSample is binary-eligible only when it has one consistent non-missing label and that label is resistant or susceptible. Intermediate, conflicts, and missing labels are not binary-eligible.

| View | Rows / BioSamples in view | Labelled BioSamples | Binary eligible R / S | Assembly-listed binary |
|---|---:|---:|---:|---:|
| A: raw phenotype, CLSI rows | 4,522 / 4,521 | 4,521 | 987 / 3,377 | 4,093 |
| B: raw phenotype, EUCAST rows | 4,884 / 4,883 | 4,883 | 1,441 / 3,352 | 1,306 |
| C: Updated_phenotype_CLSI | 20,279 / 20,232 | 12,005 | 4,133 / 7,601 | 9,792 |
| D: Updated_phenotype_EUCAST | 20,279 / 20,232 | 13,908 | 6,036 / 7,620 | 11,665 |

Category-specific view labels (BioSample counts, R / I / S):

| View | `<=0.5` | Exact 0.5 | `<=1` | Exact 1 |
|---|---:|---:|---:|---:|
| A: raw phenotype, CLSI rows | 0 / 0 / 1,597 | 0 / 36 / 7 | 0 / 0 / 103 | 18 / 0 / 131 |
| B: raw phenotype, EUCAST rows | 0 / 0 / 18 | 79 / 6 / 18 | 0 / 0 / 0 | 25 / 15 / 1 |
| C: Updated_phenotype_CLSI | 0 / 0 / 0 | 0 / 186 / 0 | 0 / 0 / 0 | 460 / 0 / 0 |
| D: Updated_phenotype_EUCAST | 1,768 / 0 / 0 | 0 / 186 / 0 | 135 / 0 / 0 | 460 / 0 / 0 |

No view had conflicting BioSample labels in this pair subset. Each view's category-specific eligible/R/S/assembly counts and mixed-category/multiple-row indicators are in `views_by_category.csv` and `view_biosample_detail.csv`; all-view totals are in `views_overall.csv`. The totals reproduce the earlier feasibility figures, but assembly-listed remains an accession association only. D labels all `<=0.5` and `<=1` BioSamples resistant, while exact 0.5 is intermediate and exact 1 resistant. The four categories are disjoint at BioSample level.

The first `views_by_operator.csv` implementation classified exact/censored exposure from all reported units, including non-MIC observations. The corrected `results/censored_mic_final_2026-12-26_mg_l_final/views_by_operator.csv` classifies operator exposure using mg/L rows only and explicitly separates BioSamples without any mg/L measurement. For view D, 1,903 censored-only resistant BioSamples have all labelled rows in the combined `<=0.5`/`<=1` exposure group (1,865 assembly-listed); this target group is unchanged and equals the disjoint 1,768 `<=0.5` plus 135 `<=1` BioSamples. The corrected mg/L-only groups contain 784 exact-only resistant BioSamples (755 listed) and 6,698 censored-only susceptible BioSamples (5,960 listed), rather than the historical all-unit counts of 1,220 / 866 and 6,702 / 5,964. The corrected table also identifies BioSamples without any mg/L row. The remaining censored-only D resistant group outside the target intervals has 2,910 BioSamples (2,320 listed). These groupings are descriptive and the two MIC categories remain separate in category-specific results.

## Reproducibility, confirmed facts, hypotheses, and limitations

### Confirmed facts

- The local AMR v3.0.0 source stores EUCAST Enterobacterales ciprofloxacin MIC cutoffs S 0.25/R 0.5 for 2017–2025 and S 0.5/R 1 for 2013–2016.
- The v15.0 table's non-meningitis row marks 0.5 as the ATU and uses strict R `>0.5`.
- AMR v3.0.0 preserves MIC operators and its documented default handles `<=` at its R breakpoint as `NI`.
- The Portal's public description names AMR v3.0.0, but the checked public release-prep repository does not include the historical inference invocation.
- The uploaded parquet is 8,666,443 bytes, 1,714,486 rows, 34 columns, and its SHA-256 exactly matches the historical 2026-07 reference.
- The four-category results, all-unit and mg/L-only discrepancy counts, and A–D view totals were reproduced. Independent DuckDB aggregates confirm the key row-level counts; BioSample-level checks find no distinct outcome pairs for repeated comparisons.
- The historical Colab result files remain unavailable; this investigation's generated results are new outputs.

### Plausible explanations, not established

- The reported R labels for `<=0.5` could reflect a pipeline option or preprocessing path different from AMR v3.0.0 defaults, a mismatch in the reported operator/value, or a source/ETL issue. The missing historical call and rows prevent distinguishing these.
- The reported R labels for `<=1` are consistent with AMR's default numeric-cap rule when the supplied upper limit is above the R threshold, but this does not resolve whether the interval itself justifies a single category.
- Source, AST standard, method, collection year, and publication were examined in descriptive strata and matched subsets. Sparse/missing metadata, overlapping sources, and absent test-date/breakpoint provenance preclude causal attribution.

### Unresolved questions / limitations

1. What exact AMR Portal/CABBAGE `as.sir()` invocation, package-option state, selected guideline, preprocessing, and R environment generated the updated EUCAST field? The public release-prep source inspected does not contain that provenance.
2. Which AST test date, breakpoint edition, and indication apply to each source record? `collection_year` does not establish AST date or the interpretation applied by the originating lab.
3. Why does the released updated EUCAST field label all 1,768 `<=0.5 mg/L` records resistant despite the 2025 non-meningitis threshold S ≤0.25, ATU 0.5, R >0.5? The observation is reproduced; a Portal implementation defect is not established without the historical inference path.
4. Physical-isolate duplication represented by different BioSample IDs has not been evaluated. Within this pair, the 47 repeated BioSamples have two rows each, but the four target measurement categories have no repeated rows or BioSample overlap.
5. The first-party official EUCAST archive page could not be fetched in this runtime; the version-pinned v15.0 workbook copy in AMR v3.0.0 source was inspected.
6. The historic Colab outputs and their execution logs were not recovered. Their aggregate claims were independently reproduced from the checksum-matched dataset, but per-file historical output provenance remains unavailable.

## Implications for D-010 and next decision

The evidence increases the need to resolve the reliability of view D before it is considered as a candidate target: the observed `<=0.5` resistant count conflicts with the EUCAST v15 cutoff and with AMR v3.0.0's default capped-MIC handling. The four views have now been tabulated separately at observation and BioSample levels; this does **not** establish that view D is invalid, nor that another view is preferable. **D-010 remains open; this report makes no phenotype-view or pair selection.**

The actual release data confirm the reported label pattern: all 1,768 `<=0.5` BioSamples are updated-EUCAST resistant, 1,620 with comparable raw labels are raw-susceptible, while exact 0.5 is updated intermediate. The dataset also confirms all 135 `<=1` observations are updated resistant, although the upper-censored interval crosses the R threshold. This is a material provenance/reliability concern, not a final phenotype-view decision. D-010 remains open; no pair or view was selected and no labels were changed. Recovering the actual CABBAGE inference call and its historical configuration remains the priority before deciding how view D may be used.

## New files and reproduction

Created on branch `investigation/censored-mic-evidence`:

- `scripts/02_inspect_censored_mic.py` — inspection-only exact-category analysis; writes per-category and operator-level comparison tables, source metadata strata, missingness, overlap, matched-group details/summaries, all-view and per-category BioSample summaries, two SVG figures, `summary.json`, and an input/output checksum manifest. It refuses to overwrite an existing output directory.
- `tests/test_censored_mic.py` — synthetic Parquet tests for four categories, exact-vs-censored separation, overlap/deduplication, source strata, all four views, overall and category view tables, operator summaries, SVG output, original-value preservation, and output non-overwrite.
- `docs/CENSORED_MIC_INVESTIGATION.md` — this evidence report.
- `docs/CENSORED_MIC_EXECUTION_LOG.md` — dataset recovery, download failure, successful analysis command, environment, timestamps, and validation status.

The definitive audited real-data output set is in `results/censored_mic_final_2026-12-26_mg_l_final/`; it contains 14 CSV tables, 2 JSON files, and 2 SVG figures. It includes `disagreement_by_mic_operator.csv`, which restricts operator comparisons to mg/L, as well as `measurement_exclusion_summary.csv`, which accounts for missing measurements/units, non-mg/L units, and valid mg/L observations outside the four target categories. Earlier output directories are preserved as historical run artifacts. The run manifest records the input hash, script hash, portable CLI, versions, and timestamp; `summary.json` records output checksums using standards-compliant JSON. The source upload path is omitted from committed manifests. The ciprofloxacin-specific script fixes the species and antibiotic to prevent applying these thresholds to other pairs. To reproduce with a local copy of the checksum-matched file:

```bash
PYTHONPATH=src <venv>/bin/python -m pytest -q tests -rs
PYTHONPATH=src <venv>/bin/python \
  scripts/02_inspect_censored_mic.py \
  --parquet <local-path-to-phenotype.parquet> \
  --out results/censored_mic_final_2026-12-26_mg_l_final
```

The output path must not already exist. The full repository suite passed **16 tests** after the script changes. Real-data category, all-unit and mg/L-only aggregate metrics were independently checked with direct DuckDB queries. This reproduces the portal's stored labels; it does not validate the unknown historical label-generation implementation.

## Final audit evidence classification

- **Historical observations:** prior counts and the older Colab run were
  documented but the Colab output files were not recovered.
- **Independently reproduced:** the four category counts, all-unit and
  corrected mg/L-only raw/update disagreement aggregates, all E. coli A–D
  totals, and historical plus corrected mg/L-only D grouped counts were
  reproduced from the checksum-matched parquet. The
  exact-filter two-pair run also reproduces both species/antibiotic totals and
  the previously reported K. pneumoniae view counts.
- **Newly made explicit:** the final audit output reports row and BioSample
  denominators, separates all-unit from mg/L-only exact/censored operator
  groups, records measurement exclusions, and preserves the four categories
  separately rather than combining `<=0.5` and `<=1`.
  Synthetic cases now cover missing/malformed MIC input and multiple
  assemblies across rows.
- **Unverified historical claims:** original Colab CSVs, their run logs, and
  the exact Portal inference invocation remain unavailable. The current
  outputs are not represented as recovered historical artifacts.
- **Confirmed versus plausible:** the observed updated-EUCAST assignments and
  the versioned breakpoint/package behavior are confirmed from the checked
  data and source. A Portal bug is only a plausible explanation and is not
  established.
- **Still unresolved:** historical label generation, per-view country and
  publication robustness, full K. pneumoniae MIC-exposure aggregation,
  assembly retrieval/QC/linkage, lineage structure, and D-010.

See `docs/STAGE_1_FINAL_AUDIT.md` for the complete final audit and
`docs/STAGE_2_FEASIBILITY_PREPARATION.md` for the non-selective preparation.
