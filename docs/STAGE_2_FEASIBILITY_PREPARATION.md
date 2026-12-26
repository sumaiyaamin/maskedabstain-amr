# Stage 2 feasibility preparation

Prepared 2026-12-26 from the checksum-matched AMR Portal `2026-07`
phenotype file. This is a preparation document only: neither candidate pair
nor any phenotype view is selected, no feasibility decision is made, and no
prediction or abstention experiment is run. D-010 and other decision-log
entries are unchanged.

## Evidence classes and definitions

- **Reproduced:** independently regenerated from the supplied file with
  `scripts/01_inspect_amr_portal.py` and/or the censored-MIC inspection;
  outputs are in `results/stage2_pair_inspection_2026-07/` and
  `results/censored_mic_final_2026-12-26_mg_l_final/`.
- **Historical:** previously documented from the user's Colab output and
  independently matched by the present rerun.
- **Unknown:** not established by the phenotype parquet or current generated
  tables; no assumption is substituted.

Unit is distinct `BioSample_ID`. Binary eligible means one consistent,
non-missing value exactly `resistant` or `susceptible`; intermediate,
susceptible-dose-dependent, other, and conflicting BioSamples remain
nonbinary. Assembly-listed means a nonempty `assembly_ID` is associated with
the BioSample in the pair rows. It is an upper bound, not a retrieved,
QC-passed, correctly linked genome. A/B are raw phenotype on rows whose
`ast_standard` is CLSI/EUCAST; C/D are the updated CLSI/EUCAST fields over all
exact-filtered pair rows.

The exact filters are trimmed, case-insensitive equality for both species and
antibiotic. In particular, the 57 *K. pneumoniae* `meropenem-vaborbactam`
rows are excluded from meropenem.

## View-level phenotype and assembly evidence

All figures below are **reproduced**. Class balance is resistant / total
binary-eligible BioSamples. The four views are separate candidate label
definitions and are not pooled.

| Candidate pair | View | Binary eligible | Resistant | Susceptible | Resistant share | Within-view conflicts | Assembly-listed binary |
|---|---|---:|---:|---:|---:|---:|---:|
| E. coli–ciprofloxacin | A | 4,364 | 987 | 3,377 | 22.6% | 0 | 4,093 |
| E. coli–ciprofloxacin | B | 4,793 | 1,441 | 3,352 | 30.1% | 0 | 1,306 |
| E. coli–ciprofloxacin | C | 11,734 | 4,133 | 7,601 | 35.2% | 0 | 9,792 |
| E. coli–ciprofloxacin | D | 13,656 | 6,036 | 7,620 | 44.2% | 0 | 11,665 |
| K. pneumoniae–meropenem | A | 2,608 | 870 | 1,738 | 33.4% | 0 | 2,231 |
| K. pneumoniae–meropenem | B | 1,248 | 419 | 829 | 33.6% | 1 | 1,069 |
| K. pneumoniae–meropenem | C | 6,010 | 2,665 | 3,345 | 44.3% | 1 | 5,304 |
| K. pneumoniae–meropenem | D | 5,737 | 2,150 | 3,587 | 37.5% | 4 | 5,041 |

The D-008 count floors (500 total, 200 resistant, 200 susceptible) are met
even on the assembly-listed upper bound in every view. This does **not**
establish usable genomes or lineages. K. pneumoniae view B and E. coli view B
have the least assembly-listed class headroom. Assembly listing is notably
view-dependent: E. coli B has 1,306 listed of 4,793 binary BioSamples,
whereas C and D have 9,792/11,734 and 11,665/13,656.

Evidence: `results/stage2_pair_inspection_2026-07/inspect_2026-07_*_usability_summary.csv`
and `docs/PAIR_FEASIBILITY_REPORT.md` sections 2–6.

## Censored-MIC exposure and raw/update differences

For E. coli–ciprofloxacin, the reproduced four-category output keeps each
operator/value pair separate:

| View | `<=0.5` | Exact `0.5` | `<=1` | Exact `1` |
|---|---|---|---|---|
| A raw CLSI | 1,597 S | 36 I, 7 S | 103 S | 18 R, 131 S |
| B raw EUCAST | 18 S | 79 R, 6 I, 18 S | 0 | 25 R, 15 I, 1 S |
| C updated CLSI | 0 | 186 I | 0 | 460 R |
| D updated EUCAST | 1,768 R | 186 I | 135 R | 460 R |

Counts are BioSamples; the exact categories and assembly-listing counts are in
`results/censored_mic_final_2026-12-26_mg_l_final/views_by_category.csv`.
The intervals are not collapsed or interpreted as exact measurements.
E. coli all-unit raw-versus-updated aggregate comparisons are reproduced as
EUCAST 2,356/10,359 disagreements (22.74%) and CLSI 612/8,605 (7.11%).
The historical exact/censored subgroups also included `mm` and missing-unit
rows and are not MIC-specific. The corrected mg/L-only comparisons are EUCAST
2,294/10,005 (22.93%) and CLSI 540/8,251 (6.54%); exact/censored subsets and
row/BioSample denominators are in the Stage 1 audit and
`results/censored_mic_final_2026-12-26_mg_l_final/disagreement_by_mic_operator.csv`.
The strongest discrepancies remain concentrated in exact MICs and updated
EUCAST assignments to censored categories; this is not evidence of a
confirmed implementation bug.

For K. pneumoniae–meropenem, available files preserve measurement sign/value
and raw/update combinations by measurement, standard, and method. The pair
has 1,652/8,073 rows with missing measurement (20.46%), 1,652 with missing
measurement sign (20.46%), and 1,728 with missing units (21.40%). The
per-measurement tables include censored values such as `<=1 mg/L`; no
ciprofloxacin-specific `0.5`/`1` breakpoint interpretation is applied to
meropenem. A normalized per-view exact/censored/mixed BioSample exposure
summary for meropenem is **not available** and remains an analysis gap.

Within the K. pneumoniae CLSI broth-dilution stratum, raw CLSI versus updated
CLSI disagreement is 2/2,274 (0.09%). In the EUCAST broth-dilution stratum,
raw EUCAST versus updated EUCAST disagreement is 3/301 (1.00%). By contrast,
comparing CLSI-labelled broth-dilution raw calls with updated EUCAST gives
220/2,275 (9.67%); a cross-standard difference is not itself an error.
Detailed standard/method and measurement tables are under
`results/stage2_pair_inspection_2026-07/inspect_2026-07_Klebsiella_pneumoniae__meropenem_disagreement_by_*`.

## Source composition and metadata

The following pair-level distributions are **reproduced**, but they are not
per-view country/publication summaries. Raw-label counts are not interchangeable
with the updated-field counts.

| Pair | Country / BioSample pattern | Publication pattern |
|---|---|---|
| E. coli–ciprofloxacin | US 6,900; Norway 3,219; UK 2,909; Japan 2,464 (no raw R/S labels); country missing 1,262. Raw R/S prevalence varies markedly, e.g. Viet Nam 101 R / 11 S, versus Norway 313 / 2,844. | Publication missing 11,529/20,232; publication `38052776` has 2,429 BioSamples and no raw R/S label. Other large groups include `28720578;30550564;33659219` (1,353) and `34485958` (1,092). |
| K. pneumoniae–meropenem | US 2,660; Japan 801 (no raw R/S labels); Norway 645 (1 R / 638 S); Italy 588 (213 / 6); Viet Nam 357 (322 / 31); country missing 258. | Publication missing 690/8,057; `29323230;33075053;33659219` has 1,597 BioSamples, `31358985;34162904` 873, and `38052776` 801. |

Raw-label class distribution is therefore strongly source- and geography-skewed.
For A/B, the source tables also break country and standard/method down; for
updated C/D, a full per-view country/publication class table is not present.
Accordingly, no claim that the patterns persist within comparable source
groups is made for every view. Collection year, AST standard, method, platform,
database and publication tables are available in the two-pair output folder,
but sparse strata, missingness and publication-level clustering limit
inference. These are descriptive associations, not causal effects.

Source references:

- `inspect_2026-07_*_by_country.csv`
- `inspect_2026-07_*_countries_with_any_class_rows.csv`
- `inspect_2026-07_*_by_publication_top.csv`
- `inspect_2026-07_*_by_year.csv`
- `inspect_2026-07_*_disagreement_by_standard_method_*.csv`
- `inspect_2026-07_*_disagreement_by_measurement_*.csv`
- `inspect_2026-07_*_missingness.csv`

The per-view coverage of source-composition evidence is:

| Pair / views | Country distribution by view | Publication concentration by view |
|---|---|---|
| E. coli–ciprofloxacin A/B | Raw country and AST-standard class tables provide descriptive evidence for the original-label strata; sparse groups and missing labels remain. | Not fully cross-tabulated by A/B; only pair-level publication concentration and MIC-category publication strata are available. |
| E. coli–ciprofloxacin C/D | Updated-label country distribution is not fully tabulated per view. | Updated-label publication concentration is not fully tabulated per view. |
| K. pneumoniae–meropenem A/B | Raw country/standard/method tables provide limited descriptive evidence; many groups are small or label-empty. | Not fully cross-tabulated by A/B; pair-level top-publication counts only. |
| K. pneumoniae–meropenem C/D | Updated-label country distribution is not tabulated per view. | Updated-label publication concentration is not tabulated per view. |

Thus, the pair-level tables do not substitute for the missing per-view source
analysis, and no source-comparability conclusion is generalized across A–D.

## Genome, lineage, and linkage readiness

**Unknown for both pairs and every view:**

- Whether an assembly accession can be retrieved, passes agreed QC, and
  represents the AST-tested isolate.
- Whether one assembly accession is shared across distinct BioSamples or
  whether one physical isolate appears under multiple BioSample IDs.
- Number and structure of genomic lineages/clusters; lineage count and
  distance-to-training distributions.
- Whether enough resistant isolates remain in each lineage-aware test fold
  for useful VME precision.
- Independent external-cohort availability. A country holdout is only the
  provisional geographic proxy described in D-002.

The pair inspection found no BioSample with multiple assembly IDs among these
pair rows; that does not establish uniqueness of assembly-to-BioSample
mapping globally or a valid AST-genome link. Do not treat assembly-listed
counts as retrieved or QC-passed genomes.

## Preparation assessment, not selection

The phenotype-side totals clear the provisional numeric count floors, but
neither pair nor any view is ready for a defensible lineage-aware experiment.
The dominant blockers are unresolved D-010, absent historical Portal
inference details, view-specific source composition, genome retrieval/QC/link
verification, lineage feasibility, and the operational split design. The
meropenem censored-exposure summary is also not yet standardized per view.

No pair is preferred or ranked here. The next evidence-producing work—if
approved—should close the per-view metadata and MIC-exposure gaps and verify
assembly retrieval/linkage before any human selection decision. D-010 and
D-014 remain open; no configuration or decision-log entry was changed.
