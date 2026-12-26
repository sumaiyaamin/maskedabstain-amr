# Pair-feasibility and data-quality report (D-005 Step 3)

**Status.** Reviewed and approved for merge by the user on 2026-12-25 as a **descriptive feasibility assessment, not a final pair-selection decision**. **No pair is locked, accepted or excluded, and this report makes no final feasibility decision.** Lineage feasibility is **not evaluated** (no genomic evidence yet). The target label (D-010), the conflicting-BioSample rule and the assembly-retrievability verification method remain **open**; section 9 gives evidence and recommendations only, nothing is implemented. Scope is inspection only: no training, study-data filtering, deduplication or label selection. `configs/study.yaml` is unchanged.

## 0. Provenance of every number here
- Data: EMBL-EBI AMR Portal release 2026-07, `phenotype.parquet` (1,714,486 rows, 34 columns, sha256 `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`, 8,666,443 bytes).
- Code: `scripts/01_inspect_amr_portal.py` with the exact pair filter (D-019). The run was made on commit 27088b3; the script, tests and config on `main` (4cd3b61) are byte-identical to 27088b3 (checked with `git diff`).
- The run was executed **by the user in Colab**; I did not run it. Numbers were transcribed from the user's pasted output (the corrected rerun), and this report was generated from that output by a script and then cross-checked against it. The run's CSV/JSON outputs are not in the repository (`results/` and data are not versioned), so the manifest provenance change (separate branch) matters for future runs.
- Terminology (D-014): unit = distinct `BioSample_ID` (not assumed to be one independent isolate). **Assembly-listed** = the portal lists a non-empty `assembly_ID` for the BioSample; it is an **upper bound**, not "genomic-usable". Genomic-usable (assembly retrievable, QC-passed, AST-genome link validated) has **not been checked for any BioSample**.
- The four phenotype views are never pooled: A = `resistance_phenotype` on rows with `ast_standard` = CLSI; B = same for EUCAST; C = `Updated_phenotype_CLSI`; D = `Updated_phenotype_EUCAST`. Binary-eligible = one consistent value, exactly resistant or susceptible.

**Final audit provenance update (2026-12-26):** the report's original counts were
transcribed from the user's corrected Colab output as described above. For the
final audit, `scripts/01_inspect_amr_portal.py` was independently rerun against
the checksum-matched user-provided file with the exact pair filter. The output
tables are now preserved in `results/stage2_pair_inspection_2026-07/`, and the
view totals reproduce the report. The new run does not recover the historical
Colab outputs; its environment-specific source path is intentionally omitted
from the committed manifests.

## 1. Pair overview (exact filter on `species` and `antibiotic_name`)
| Quantity | E. coli - ciprofloxacin | K. pneumoniae - meropenem |
|---|---|---|
| Rows | 20,279 | 8,073 |
| Distinct BioSample_ID | 20,232 | 8,057 |
| Distinct assembly accessions | 12,803 | 6,898 |
| Rows without assembly_ID | 7,438 (36.7%) | 1,159 (14.4%) |
| BioSamples with more than one row | 47 | 14 |

Filter check: only `ciprofloxacin` and `meropenem` antibiotic names are in the pairs; 57 `meropenem-vaborbactam` rows (K. pneumoniae) are excluded by design. Substring species matches (e.g. Campylobacter coli, Streptococcus pneumoniae) appear only in diagnostics.

## 2. Phenotype counts and class balance, four views
Counts are distinct BioSamples. "Assembly-listed" counts are upper bounds. Percent columns are arithmetic on the counts shown.

### 2a. E. coli - ciprofloxacin
| View | Interpretable BS | Within-view conflicting | Non-binary (consistent) | Binary-eligible BS | R / S | %R | Assembly-listed binary BS | R / S | %R | Assembly-listed share of binary |
|---|---|---|---|---|---|---|---|---|---|---|
| A  resistance_phenotype, CLSI-labelled rows | 4,521 | 0 | 157 | 4,364 | 987 / 3,377 | 22.6% | 4,093 | 891 / 3,202 | 21.8% | 93.8% |
| B  resistance_phenotype, EUCAST-labelled rows | 4,883 | 0 | 90 | 4,793 | 1,441 / 3,352 | 30.1% | 1,306 | 581 / 725 | 44.5% | 27.2% |
| C  Updated_phenotype_CLSI | 12,005 | 0 | 271 | 11,734 | 4,133 / 7,601 | 35.2% | 9,792 | 3,189 / 6,603 | 32.6% | 83.4% |
| D  Updated_phenotype_EUCAST | 13,908 | 0 | 252 | 13,656 | 6,036 / 7,620 | 44.2% | 11,665 | 5,054 / 6,611 | 43.3% | 85.4% |

- View A: non-binary consistent: intermediate 140, non-susceptible 17; conflicting: none
- View B: non-binary consistent: intermediate 90; conflicting: none
- View C: non-binary consistent: intermediate 271; conflicting: none
- View D: non-binary consistent: intermediate 252; conflicting: none

### 2b. K. pneumoniae - meropenem
| View | Interpretable BS | Within-view conflicting | Non-binary (consistent) | Binary-eligible BS | R / S | %R | Assembly-listed binary BS | R / S | %R | Assembly-listed share of binary |
|---|---|---|---|---|---|---|---|---|---|---|
| A  resistance_phenotype, CLSI-labelled rows | 2,671 | 0 | 63 | 2,608 | 870 / 1,738 | 33.4% | 2,231 | 709 / 1,522 | 31.8% | 85.5% |
| B  resistance_phenotype, EUCAST-labelled rows | 1,348 | 1 | 99 | 1,248 | 419 / 829 | 33.6% | 1,069 | 330 / 739 | 30.9% | 85.7% |
| C  Updated_phenotype_CLSI | 6,253 | 1 | 242 | 6,010 | 2,665 / 3,345 | 44.3% | 5,304 | 2,107 / 3,197 | 39.7% | 88.3% |
| D  Updated_phenotype_EUCAST | 6,254 | 4 | 513 | 5,737 | 2,150 / 3,587 | 37.5% | 5,041 | 1,619 / 3,422 | 32.1% | 87.9% |

- View A: non-binary consistent: intermediate 63; conflicting: none
- View B: non-binary consistent: intermediate 98, susceptible-dose dependent 1; conflicting: intermediate|susceptible (1 BS)
- View C: non-binary consistent: intermediate 242; conflicting: resistant|susceptible (1 BS)
- View D: non-binary consistent: intermediate 513; conflicting: intermediate|resistant (3 BS), resistant|susceptible (1 BS)

Reading (descriptive only):
- Resistant is the minority class in every view of both pairs except E. coli view B restricted to assembly-listed BioSamples (44.5% R, still below 50%). The resistant share is not stable across views: E. coli ranges from 21.8% (A, assembly-listed) to 44.5% (B, assembly-listed); K. pneumoniae from 30.9% (B) to 39.7% (C). Within a pair, the %R of the binary-eligible set and of its assembly-listed subset differ (largest gap: E. coli view B, 30.1% vs 44.5%), so assembly-listing is not independent of the label.
- Views are different label sources, not nested subsets. Views A and B are restricted to rows carrying a CLSI or EUCAST standard label; rows with NULL `ast_standard` enter neither (they are visible in `label_by_standard`).
- Assembly-listing is far from uniform across views: for E. coli view B only 27.2% of binary-eligible BioSamples are assembly-listed, versus 83-85% in views C and D. Because assembly-listing differs by view, a view chosen for label size may not be the one with the most usable genomes.

## 3. Missing assembly information
- E. coli: 7,438 (36.7%) of rows have no `assembly_ID`; K. pneumoniae: 1,159 (14.4%).
- The assembly side is computed over all pair rows of a BioSample and joined by BioSample, so a BioSample whose assembly is listed on only one of several rows is still counted. In every view, no BioSample is listed on only some of its pair rows (`n_assembly_in_only_some_pair_rows` = 0), so this join did not change any count.
- `n_with_assembly_any_row_in_file` equals `n_with_assembly_pair_rows` in every view, i.e. no extra assemblies are found via the BioSample's other antibiotics.
- Not inspected: assembly accession types/prefixes (GCA/GCF/ERZ/other), whether any assembly accession is shared by more than one BioSample, and whether listed assemblies still exist. See sections 8-9.

## 4. Within-view phenotype conflicts
- E. coli: **0** conflicting BioSamples in all four views.
- K. pneumoniae: A 0; B 1 (intermediate|susceptible); C 1 (resistant|susceptible); D 4 (3 intermediate|resistant, 1 resistant|susceptible).
- Row-level overview on `resistance_phenotype` (not view-specific): E. coli 16,422 BioSamples have a resistant/susceptible row, 25 of them with more than one row, and 3 have both a resistant and a susceptible row. Those 3 are not within-view conflicts (all four views report 0); this is consistent with their resistant and susceptible rows carrying different or NULL `ast_standard` values, but I did not inspect those 3 BioSamples directly. K. pneumoniae: 4,869 / 6 / 0. (The earlier figure of 21 conflicts was an artifact of the vaborbactam rows, D-019.)
- Conflicts are kept and counted, not resolved, in every table.

## 5. Multiple rows and multiple assemblies
| Quantity (distinct BioSamples) | E. coli | K. pneumoniae |
|---|---|---|
| With more than one row | 47 | 14 |
| With more than one assembly | 0 | 0 |
| Multiple non-missing normalized `resistance_phenotype` values | 13 | 1 |
| Some rows missing and some non-missing `resistance_phenotype` | 12 | 7 |
| Multiple non-missing `ast_standard` values | 25 | 2 |
| Some rows missing and some non-missing `ast_standard` | 13 | 3 |

- Repeated rows are rare (about 0.2% of BioSamples) and no BioSample has two assemblies, so a one-BioSample-one-assembly mapping holds in this release for both pairs.
- The portal merged duplicates and removed unresolved conflicts before release (portal documentation; not independently verified by us). That is consistent with the small numbers above, but it does not tell us whether the **same physical isolate** appears under different BioSample IDs. That check (`isolate`, `SRA_accession`, shared assembly accessions) has not been done, so "unique isolates" in D-008 is currently "distinct BioSamples".

## 6. D-008 threshold assessment (provisional planning thresholds, not analysis filters)
Thresholds: at least 500 usable unique isolates, 200 resistant, 200 susceptible, 10 distinct genomic lineages/clusters. Counts below are **assembly-listed upper bounds**; none is a verified usable genome.

### E. coli - ciprofloxacin
| View | Assembly-listed binary BS (>=500) | Resistant (>=200) | Susceptible (>=200) | Tolerable loss before the binding threshold fails* | Lineages (>=10) |
|---|---|---|---|---|---|
| A | 4,093 | 891 | 3,202 | 78% | not evaluated |
| B | 1,306 | 581 | 725 | 62% | not evaluated |
| C | 9,792 | 3,189 | 6,603 | 94% | not evaluated |
| D | 11,665 | 5,054 | 6,611 | 96% | not evaluated |

### K. pneumoniae - meropenem
| View | Assembly-listed binary BS (>=500) | Resistant (>=200) | Susceptible (>=200) | Tolerable loss before the binding threshold fails* | Lineages (>=10) |
|---|---|---|---|---|---|
| A | 2,231 | 709 | 1,522 | 72% | not evaluated |
| B | 1,069 | 330 | 739 | 39% | not evaluated |
| C | 5,304 | 2,107 | 3,197 | 91% | not evaluated |
| D | 5,041 | 1,619 | 3,422 | 88% | not evaluated |

\* Arithmetic only: the largest uniform loss of assembly-listed BioSamples (same fraction lost in both classes) before the first of the 500 / 200 / 200 thresholds would fail. Class-specific loss could be worse. It is a sensitivity aid, not a prediction of the loss rate, which is unknown.

- The three count thresholds are met on the upper bound in every view of both pairs. This says only that verification has room to lose genomes; it does not show the pairs are usable. The least headroom is in K. pneumoniae view B (39% tolerable loss; 330 resistant) and E. coli view B (62%, bound by the 500 total).
- **Lineage criterion: not evaluated.** The `phenotype.parquet` columns inspected contain no lineage or sequence-type field (the genotype table was not examined); lineage needs Mash/MLST on retrieved assemblies. Country, year and publication are not lineage proxies for this purpose; geography stays a separate proxy analysis.
- Resistant-class sample size matters beyond the 200 floor (note, not a decision). VME is estimated on resistant isolates only. As a rough rule of three, zero observed errors in n independent resistant isolates gives an upper 95% bound of about 3/n, so about 200 resistant isolates are needed for an upper bound near 1.5%; the 200 total in D-008 would all have to be in the test set, and cluster bootstrap bounds are wider. Hence 200 resistant is a minimum for the pair, not for a test fold. docs/ERROR_BUDGET.md already says a budget is not claimed when the CI is too wide.

## 7. Distribution and confounding observations (resistance_phenotype counts only)
These tables count BioSamples by the raw `resistance_phenotype`; BioSamples labelled only in views C/D can show zero here.

| Country (E. coli) | BioSamples | any-R | any-S |
|---|---|---|---|
| United States of America | 6,900 | 1,040 | 5,704 |
| Norway | 3,219 | 313 | 2,844 |
| United Kingdom | 2,909 | 790 | 1,995 |
| Japan | 2,464 | 0 | 0 |
| Canada | 1,313 | 3 | 1,122 |
| NULL | 1,262 | 553 | 700 |
| Switzerland | 482 | 0 | 0 |

| Country (K. pneumoniae) | BioSamples | any-R | any-S |
|---|---|---|---|
| United States of America | 2,660 | 819 | 1,411 |
| Japan | 801 | 0 | 0 |
| Norway | 645 | 1 | 638 |
| Italy | 588 | 213 | 6 |
| Viet Nam | 357 | 322 | 31 |
| Ireland | 266 | 121 | 67 |
| NULL | 258 | 104 | 140 |
| Pakistan | 215 | 70 | 142 |

- The resistant share varies enormously by country. E. coli: Norway 313 R / 2,844 S (9.9% R) versus the United States 1,040 / 5,704 (15.4% R) and Viet Nam 101 R / 11 S (90.2% R; Viet Nam is not in the table above). K. pneumoniae: Italy 213 R / 6 S and Viet Nam 322 R / 31 S versus Norway 1 R / 638 S. Large blocks (Japan, Switzerland) have no raw label. Label prevalence is therefore strongly confounded with country and, through it, with submitting study. A country holdout would change class balance as well as population, which is one more reason it stays a provisional proxy only.
- Publication/batch concentration: E. coli 11,529 BioSamples have no publication (NULL); publication 38052776 holds 2,429 BioSamples with zero raw R/S; K. pneumoniae 38052776 holds 801, also with zero raw R/S. `collection_year` is missing for 21.8% of E. coli rows and 5.4% of K. pneumoniae rows; E. coli `isolation_source_category` is missing for 55.0%.
- Country x standard groups with at least 30 resistant and 30 susceptible BioSamples among BioSamples with R/S `resistance_phenotype` rows (reporting only; not restricted to assembly-listed): E. coli US (NULL standard 275/3,622; CLSI 672/1,900), UK (NULL standard 64/133), Thailand (EUCAST 89/46), Germany (EUCAST 44/79); K. pneumoniae US (NULL 119/125; CLSI 532/1,177), Pakistan (CLSI 70/136). Few candidate holdout countries exist, and they are mostly in a single standard.

## 8. Data-quality limitations and what remains unknown
Observed:
- `ast_standard` is NULL for 10,830 (53.4%) of E. coli rows and 4,050 (50.2%) of K. pneumoniae rows; `resistance_phenotype` is NULL for 3,553 (17.5%) and 3,021 (37.4%); `measurement` NULL for 6,285 (31.0%) and 1,652 (20.5%).
- `Updated_phenotype_EUCAST` is missing for the same number of E. coli rows as `measurement_units` and `used_ECOFF` (6,367). This is consistent with updated labels existing only where a measurement is present, but that is an inference from matching counts, not verified.
- `Updated_phenotype_CLSI` missing: E. coli 8,270 (40.8%), K. pneumoniae 1,805 (22.4%).
- Raw vs updated labels disagree in a pair- and standard-dependent way. E. coli: CLSI-updated vs `resistance_phenotype` disagree on 234 of 2,244 (10.4%) CLSI-labelled broth-dilution rows, 27.1% of CLSI disk-diffusion rows and 38.4% of EUCAST E-test rows; EUCAST-updated vs the raw label disagree on 1,933 of 3,943 (49.0%) CLSI-labelled broth-dilution rows (expected when a CLSI label is compared with EUCAST breakpoints; not an error by itself). K. pneumoniae: CLSI-updated vs CLSI-labelled broth dilution disagree on 2 of 2,274 (0.09%); EUCAST-updated vs CLSI-labelled broth dilution on 220 of 2,275 (9.7%).
- Likely explanations (not verified for this dataset): CLSI changed Enterobacteriaceae ciprofloxacin breakpoints in 2019 (Humphries et al., J Clin Microbiol, doi 10.1128/jcm.01797-18), and `resistance_phenotype` may have been interpreted with the edition current at submission. The breakpoint edition behind `resistance_phenotype` is not recorded in the file.
Unknown / not yet checked:
1. Whether assembly accessions are retrievable, their format/prefix mix, assembly level and QC, and whether the AST-genome pairing is correct (tiers T1-T3 of D-014).
2. Whether the same isolate appears under several BioSample IDs, or one assembly under several BioSamples.
3. Lineage/population structure (clonal groups and outbreak sampling can reduce the effective number of independent isolates).
4. Per-view country, year and publication distributions (section 7 uses the raw field only).
5. How the portal derives `species` and `resistance_phenotype`, and the EBI server's HEAD/Range behaviour (the file was cached in the run, so download code against the live server is untested).
6. Whether the portal's measurement fields allow a version-pinned re-interpretation independent of the portal's labels.

## 9. Open decisions: evidence and recommendations (nothing implemented)
**D-010 target label.** Evidence: section 2 and section 8. Views C/D are largest, apply one breakpoint set uniformly, but are portal re-inferences (AMR R package v3.0.0, latest CLSI/EUCAST) and not the lab's original call; view A/B are original calls but are restricted to rows with a standard label, are smaller, and carry unrecorded breakpoint editions; assembly-listed share differs by view. Recommendation: keep D-010 open until two inspection-only items exist: (i) a per-view country/publication class table, (ii) the portal's documented derivation of the `Updated_*` fields. A provisional direction worth discussing: one pre-specified primary view with the others reported as sensitivity analyses (never pooled), chosen before any test evaluation. The choice between CLSI and EUCAST is also a population choice and should be justified, not defaulted.

**Conflicting-BioSample rule.** Evidence: section 4. Within-view conflicts are 0 for E. coli and at most 4 BioSamples (0.06% of the view's interpretable BioSamples) for K. pneumoniae. Recommendation: whichever rule is chosen cannot change conclusions at this scale, so prefer the one that invents no label: keep such BioSamples out of the binary label set and list them in an exclusion table. Rules that adjudicate (resistant-wins, majority, most recent) rely on provenance we cannot verify. This would be a filter, so it needs your approval and is not applied.

**Assembly-retrievability verification method.** Evidence: section 3 and unknown items 1-2. Recommendation (staged, nothing run): (1) an inspection-only addition reporting `assembly_ID` prefix counts and accessions shared across BioSamples; (2) a metadata-only check of all assembly-listed accessions for the chosen view(s) against NCBI/ENA (existence, assembly level, size, contigs), since this is cheap; (3) a stratified random sample of about a few hundred assemblies per pair downloaded and QC'd to estimate the retrieval/QC pass rate before committing storage for full downloads; (4) full retrieval and QC only for the final analysis set, with the AST-genome link checked. Counts called "verified usable" only after step 4. Colab and Drive storage limits make step 3 before step 4 prudent. The EBI host is blocked from my sandbox, so any of these runs happen in your Colab.

## 10. What this report does not conclude
- It does not say either pair is feasible or infeasible. It says only that the phenotype-side and assembly-listed counts clear the three count thresholds on the upper bound, that lineage is unevaluated, and that the verification chain has not started.
- It does not say any view is the right label.
- The synthetic and helper tests validate the script's logic on constructed data and the real run completed, but they do not validate the portal data's correctness.
