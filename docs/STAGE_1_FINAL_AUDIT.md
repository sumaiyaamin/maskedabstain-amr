# Stage 1 final scientific and reproducibility audit

Audit date: 2026-12-26. This is an inspection-only audit. No phenotype label, study
configuration, decision-log entry, pair/view selection, or prediction/abstention
experiment was changed or run.

## 1. Executive summary

The real-data censored-MIC inspection is reproducible from the user-provided
AMR Portal `2026-07` phenotype parquet, whose bytes match the previously recorded
SHA-256. The four MIC categories, raw-versus-updated counts, and E. coli view
totals were rechecked against the generated tables. The exact-filter two-pair
inspection was also rerun and its E. coli and K. pneumoniae totals match
`docs/PAIR_FEASIBILITY_REPORT.md`.

The strongest finding is a material provenance question, not a confirmed Portal
bug: the updated EUCAST field calls all 1,768 `<=0.5 mg/L` E. coli-ciprofloxacin
observations resistant, although the cited EUCAST 2025 Enterobacterales row is
S `<=0.25`, ATU `0.5`, R `>0.5`. The public, version-pinned AMR v3.0.0 sources
describe default handling that does not explain this field pattern, but the
Portal's historical inference invocation and preprocessing are unavailable.
D-010 remains open.

**Completion assessment:** Stage 1's authorized real-data inspection and final
audit are complete. The research is not cleared to begin the main experiment:
target-label choice, historical label-generation provenance, assembly retrieval
and QC, AST-genome linkage, and lineage feasibility remain unresolved. No pair
or phenotype view is selected.

## 2. Dataset provenance

| Item | Verified evidence |
|---|---|
| Release attribution | User-provided file stated to be AMR Portal release `2026-07`; its exact bytes match the historical reference. The live EBI source was not independently re-downloaded because `ftp.ebi.ac.uk` DNS resolution failed. |
| File identity | 8,666,443 bytes; SHA-256 `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`. |
| Readability/shape | Parquet-readable; 1,714,486 rows and 34 columns. The schema includes the BioSample and assembly IDs, AST measurement/sign/units, raw and updated phenotypes, AST standard/method, platform, database, year, and publication fields used here. |
| Historical-output status | Previous Colab CSVs and logs were not recovered. Counts transcribed in the earlier feasibility report were historical user-run evidence; the current outputs are newly reproduced, not recovered historical files. |
| Handling | Source remained external and unchanged; it was not copied into or committed with the repository. The machine-readable artifact manifest records its digest and size while marking it as external. |

The official download failure and successful supplied-file recovery are
documented in `docs/CENSORED_MIC_EXECUTION_LOG.md`.

## 3. MIC category verification

The E. coli-ciprofloxacin filter is exact after trimming and case-folding:
`species = Escherichia coli` and `antibiotic_name = ciprofloxacin`. Categories
use `measurement_units` normalized to `mg/L`, `Decimal` numeric parsing, and
the stored operator/value pair. `<=` and Unicode `≤` are retained as censored;
`=` and `==` are exact. The four categories are mutually exclusive as *reported
operator/value records*. The underlying intervals are not disjoint: the
`<=0.5` interval is contained within `<=1`. The analysis does not replace either
interval with an exact MIC.

| Stored category | Rows | Distinct BioSamples | Raw R / I / S / missing | Updated EUCAST R / I / S | Assembly-listed BioSamples | Raw/updated EUCAST comparable rows | D-view binary eligible |
|---|---:|---:|---|---|---:|---:|---:|
| `<=0.5 mg/L` | 1,768 | 1,768 | 0 / 0 / 1,620 / 148 | 1,768 / 0 / 0 | 1,765 | 1,620 / 1,768 | 1,768 resistant |
| Exact `0.5 mg/L` | 186 | 186 | 92 / 43 / 33 / 18 | 0 / 186 / 0 | 153 | 168 / 186 | 0; all 186 intermediate |
| `<=1 mg/L` | 135 | 135 | 0 / 0 / 134 / 1 | 135 / 0 / 0 | 100 | 134 / 135 | 135 resistant |
| Exact `1 mg/L` | 460 | 460 | 43 / 15 / 140 / 262 | 460 / 0 / 0 | 442 | 198 / 460 | 460 resistant |

“Comparable rows” is the denominator where both raw and updated EUCAST labels
are nonempty; it is not the category row count. Counts and all label-field
denominators are in `results/censored_mic_final_2026-12-26_mg_l_final/category_counts.csv`.
The four category sets have zero BioSample overlap in the real data
(`biosample_overlap.csv`). Across the full pair there are 20,279 rows,
20,232 BioSamples, 20,185 single-row BioSamples, and 47 BioSamples with two
rows; each target category contains one row per BioSample.

Missing values are excluded from category membership, not imputed. The audited
`measurement_exclusion_summary.csv` accounts for every non-category pair row:
6,285 missing measurements; 82 missing units; 836 non-mg/L units; and 10,527
valid mg/L observations outside the four target operator/value pairs. No
malformed numeric value or unsupported/missing operator occurred in the
real-data pair. Synthetic tests exercise missing and malformed values,
non-mg/L units, unsupported operators, and valid out-of-category measurements.
Assembly-listed means a nonempty assembly accession on a pair row for that
BioSample; it is not retrieval, QC, or AST-genome validation.

## 4. Raw-versus-updated phenotype verification

Comparisons normalize case and surrounding whitespace. A row is comparable
only when both labels are non-null and nonempty; all nonempty values, including
intermediate and non-susceptible, are compared literally after normalization.
Disagreement is calculated per observation row; distinct BioSamples with both
labels are reported separately.

| Updated field | Operator group | Comparable rows / BioSamples | Disagreeing rows / BioSamples | Row disagreement |
|---|---|---:|---:|---:|
| EUCAST | All | 10,359 / 10,355 | 2,356 / 2,356 | 22.74% |
| EUCAST | Exact operator, all units | 1,478 / 1,477 | 598 / 598 | 40.46% |
| EUCAST | Censored operator, all units | 8,881 / 8,880 | 1,758 / 1,758 | 19.80% |
| CLSI | All | 8,605 / 8,601 | 612 / 612 | 7.11% |
| CLSI | Exact operator, all units | 1,478 / 1,477 | 608 / 608 | 41.14% |
| CLSI | Censored operator, all units | 7,127 / 7,126 | 4 / 4 | 0.06% |

The historical exact/censored operator groups above include non-MIC units:
829 exact `mm` rows and 7 exact rows with missing units; 7 censored `mm` rows
and 75 censored rows with missing units. They reproduce the earlier reported
figures, but are not MIC-specific. The all-row totals also include all reported
units. A corrected comparison restricted to normalized `measurement_units =
mg/L` is:

| Updated field | MIC operator group | Compared rows / BioSamples | Disagreeing rows / BioSamples | Row disagreement |
|---|---|---:|---:|---:|
| EUCAST | All mg/L | 10,005 / 10,002 | 2,294 / 2,294 | 22.93% |
| EUCAST | Exact mg/L | 1,131 / 1,130 | 537 / 537 | 47.48% |
| EUCAST | Censored mg/L | 8,874 / 8,873 | 1,757 / 1,757 | 19.80% |
| CLSI | All mg/L | 8,251 / 8,248 | 540 / 540 | 6.54% |
| CLSI | Exact mg/L | 1,131 / 1,130 | 537 / 537 | 47.48% |
| CLSI | Censored mg/L | 7,120 / 7,119 | 3 / 3 | 0.04% |

Comparability requires both labels to be non-null/nonempty; values including
intermediate are compared literally after case/whitespace normalization.
Disagreement is row-level, with distinct comparable and disagreeing BioSamples
reported separately. Repeated rows account for the row/BioSample denominator
difference. Missing labels are excluded, not counted as agreements. The
combined `<=0.5` plus `<=1` historical all-unit subset is 1,754/1,754 and
remains separate by category in the MIC tables.

Evidence: `results/censored_mic_final_2026-12-26_mg_l_final/disagreement_by_operator.csv`,
`disagreement_by_mic_operator.csv`, and `category_counts.csv`.

## 5. Four phenotype-view feasibility audit

The view definitions are unchanged: A/B are raw `resistance_phenotype` on
CLSI-/EUCAST-labelled rows; C/D are `Updated_phenotype_CLSI` /
`Updated_phenotype_EUCAST` on all exact-filtered pair rows. Binary eligibility
requires one consistent BioSample label exactly equal to resistant or
susceptible. Conflicts and nonbinary labels are not resolved or recoded.

| Pair | View | Binary eligible | Resistant | Susceptible | Resistant share | Assembly-listed binary |
|---|---|---:|---:|---:|---:|---:|
| E. coli–ciprofloxacin | A | 4,364 | 987 | 3,377 | 22.6% | 4,093 |
| E. coli–ciprofloxacin | B | 4,793 | 1,441 | 3,352 | 30.1% | 1,306 |
| E. coli–ciprofloxacin | C | 11,734 | 4,133 | 7,601 | 35.2% | 9,792 |
| E. coli–ciprofloxacin | D | 13,656 | 6,036 | 7,620 | 44.2% | 11,665 |
| K. pneumoniae–meropenem | A | 2,608 | 870 | 1,738 | 33.4% | 2,231 |
| K. pneumoniae–meropenem | B | 1,248 | 419 | 829 | 33.6% | 1,069 |
| K. pneumoniae–meropenem | C | 6,010 | 2,665 | 3,345 | 44.3% | 5,304 |
| K. pneumoniae–meropenem | D | 5,737 | 2,150 | 3,587 | 37.5% | 5,041 |

All figures reproduce from the exact-filter source inspection and the
BioSample-level censored-MIC tables. K. pneumoniae has within-view conflicts:
B one, C one, D four; A none. These are excluded from binary eligibility.
E. coli has none. Assembly-listed counts are upper bounds. The reproducible
two-pair tables are in `results/stage2_pair_inspection_2026-07/`; E. coli
category-specific impacts are in `results/censored_mic_final_2026-12-26_mg_l_final/views_by_category.csv`.

For E. coli, D classifies all four target categories separately: the two
censored groups are resistant (1,768 and 135 BioSamples), exact 0.5 is
intermediate (186), and exact 1 is resistant (460). The historical D grouping
of the two censored resistant categories is 1,903 BioSamples, 1,865
assembly-listed; after the final mg/L-only grouping, exact-only resistant is
784 / 755 listed and censored-only susceptible is 6,698 / 5,960 listed.
Historical all-unit grouping had 1,220 / 866 exact-only resistant and 6,702 /
5,964 censored-only susceptible. The corrected `views_by_operator.csv`
separates BioSamples with no mg/L measurements. These groupings are descriptive
and do not merge category definitions. Category counts for A–D are in
`views_by_category.csv`; all-view denominators are in `views_overall.csv`.

## 6. EUCAST breakpoint analysis

The cited source is EUCAST Clinical Breakpoint Tables for interpretation of
MICs and zone diameters, **version 15.0 (2025; valid from 1 January 2025)**,
Enterobacterales sheet, ciprofloxacin non-meningitis row, archived in the
version-pinned AMR R package v3.0.0 source tree. The row gives S `<=0.25 mg/L`,
ATU `0.5 mg/L`, and R `>0.5 mg/L`. This is an Enterobacterales row, not a
claim that the source file records the clinical indication; meningitis has a
different row. The workbook copy was inspected, but the live EUCAST download
was not independently fetched in this environment.

Consequently, `<=0.5` is an interval that cannot cross the strict R threshold;
it is not equal to 0.5 and cannot be treated as an exact ATU result. Exact
0.5 is in the ATU. `<=1` spans the R boundary and does not imply a unique S/I/R
class. Exact 1 is R under the 2017–2025 limits. The AMR v3.0.0 breakpoint
history records different 2013–2016 cutoffs (S `<=0.5`, R `>1`). Collection
year is not a verified AST test date or applied breakpoint edition.

## 7. Portal implementation evidence and limitations

The release-pinned Portal about-page source states that additional SIR
inferences used AMR R package v3.0.0. The package source retains MIC operators
and documents `capped_mic_handling = "standard"` as the default; in that mode,
`<=` at the R breakpoint is non-interpretable, while values above the
breakpoint follow a different rule. The inspected public release preparation
and ETL code does not expose the historical `Updated_phenotype_EUCAST`
inference call.

The exact call, options, selected guideline year, input construction,
preprocessing of sign/value/units, and post-inference transformations could
not be recovered. The observed `<=0.5` resistant field values therefore do
not match the expected default path for the cited breakpoint row, but do not
establish which path the Portal actually used. **No Portal bug is confirmed.**
Confirmed facts, plausible explanations, and unresolved implementation
questions are separated in `docs/CENSORED_MIC_INVESTIGATION.md`.

## 8. Metadata-stratified findings

For the censored E. coli categories, the output stratifies AST standard,
laboratory method, platform, database/source string, collection year, and
publication. Examples include 1,597 `<=0.5` CLSI observations and 18 EUCAST
observations with comparable raw labels; both groups are 100% raw/update
disagreement, but the latter is small. For `<=1`, the comparable CLSI
broth-dilution stratum is 102/102 disagreements. Exact-MIC matched comparisons
are sparse: adding platform can leave only a two-versus-30-row stratum.
These are descriptive strata, not independent replications or causal
evidence; source, publication, year, method, and standard are confounded.

The two-pair inspection contains country, year, publication, method, platform,
database, standard, and raw/update cross-tab tables. The largest groups show
strong source/country concentration, missing labels, and substantial
between-group class imbalance. These tables do not establish within-view
country/publication robustness for every updated view; view-specific
country/publication and a fully matched K. pneumoniae MIC-censoring analysis
remain outstanding. Small strata and missing metadata prevent reliable
inference from the descriptive comparisons.

## 9. Reproducibility and testing

The real-data run is distinct from the synthetic suite. The latest output is
`results/censored_mic_final_2026-12-26_mg_l_final/`: 14 CSV tables, two JSON
manifests/summaries, and two SVG figures. The JSON summary contains SHA-256
values for every CSV and SVG. The added exclusion table makes missing,
malformed, non-mg/L, unsupported-operator, and valid-but-outside-category
handling auditable; zero counts are absent from its grouped rows.

Synthetic tests cover numeric category boundaries, Unicode `<=`, exact versus
censored records, missing and malformed measurements, non-mg/L units,
unsupported operators, outside-category values, category overlaps,
BioSample-level counts, multiple assembly accessions across rows, assembly
listing, CLSI/EUCAST view separation, and no-overwrite behavior. They test
logic only, not the correctness of the Portal's real labels. The full test
suite result and output checksum checks are recorded in
`docs/CENSORED_MIC_EXECUTION_LOG.md`.

The final per-pair inspection command and all generated tables are preserved
under `results/stage2_pair_inspection_2026-07/`. The original parquet is not
included. Output manifests omit the environment-specific local upload path;
dataset size and SHA-256 remain recorded.

## 10. Scientific limitations

- The checksum establishes byte identity with the historical reference, not
  a fresh authenticated download from EBI.
- The previous Colab outputs were not recovered; historical claims were
  reproduced from the provided file, not from those historical files.
- Portal inference implementation is incomplete; the discrepancy is not
  attributable to a confirmed software defect.
- `BioSample_ID` is the counting unit, not proof of distinct physical isolates.
- Assembly-listed is not a retrievable, QC-passed, correctly linked genome.
- Lineages, isolate duplicates across BioSamples, and held-out lineage counts
  are not available from this phenotype inspection.
- Country holdout is only a geographic proxy; it is not an independent cohort.
- Per-view country/publication robustness and detailed K. pneumoniae censored
  MIC effects are not fully tabulated.
- Synthetic test success does not validate real data or scientific
  interpretation.

## 11. Outstanding issues

1. Recover the historical AMR Portal inference call/configuration or obtain
   an authoritative release-specific explanation for `Updated_*`.
2. Resolve D-010 through the existing human decision process; keep the
   conflicting-BioSample and multi-assembly rules open until then.
3. Before any pair/view decision, quantify per-view country/publication and
   source balance, and provide a K. pneumoniae censored-MIC exposure analysis.
4. Verify assembly accessions, retrieval, QC, and AST-genome linkage; determine
   whether physical isolates are duplicated across BioSample IDs.
5. Evaluate lineage counts, split feasibility, and distance distributions
   only after the user approves the relevant next stage.
6. Decide whether and how to establish an independent external cohort; a
   country holdout remains a proxy.

## 12. Stage 1 completion assessment

**Complete for the authorized inspection, reproduction, and audit scope. Not
complete as a gate to the main experiment.** The evidence is now auditable and
the principal historical counts are reproduced. D-010, Portal inference
provenance, genome linkage/QC, lineage feasibility, and the per-view metadata
gaps remain critical blockers. No pair, phenotype view, or scientific
interpretation rule has been selected, and the main prediction/abstention
experiment has not been run.
