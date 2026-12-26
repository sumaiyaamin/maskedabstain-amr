# Stage 2 final candidate assessment

**Preparation only — no pair or phenotype view is selected.** This assessment
reuses the verified Stage 1 artifacts and makes targeted checks of per-view
source composition, meropenem MIC exposure, BioSample/assembly mappings, and a
small deterministic assembly sample. It does not change D-010, labels,
configuration, or the protocol, and it does not begin model development or
Stage 3.

## 1. Executive assessment

All eight candidate views exceed the provisional D-008 total and
class-count floors even on their **assembly-listed upper bounds**. Those are
not D-008 feasibility passes: genome retrieval, QC, AST-genome linkage,
deduplication, and the minimum of 10 genomic lineages or clusters have not
been established. An attempt to probe both NCBI Datasets and ENA retrieval
endpoints failed at DNS resolution before genome bytes were transferred.
Thus **zero of the 12 sampled unique accessions are confirmed retrievable**;
this is an environmental limitation, not evidence that the assemblies are
unavailable.

**Recommendation: defer final pair/view selection.** Preserve the two
provisional pairs and all four views for human review. The unresolved D-010
label decision is material, particularly for *E. coli*–ciprofloxacin view D:
the updated EUCAST field calls all 1,768 `<=0.5 mg/L` BioSamples resistant,
which does not follow from the EUCAST 2025 Enterobacterales MIC row. The
historical Portal inference invocation remains unavailable, so this is not a
confirmed Portal bug. Source composition is concentrated and uneven across
views; actual retrieval, QC, isolate linkage, and lineage feasibility are
unverified for every candidate.

This is a **readiness recommendation, not a candidate ranking or selection**.
The current evidence does not justify treating any view as the target. Raw
views A/B are source-reported labels; updated views C/D have unresolved
inference provenance. CLSI and EUCAST remain separate.

## 2. Evidence, source, and counting method

The source is the workspace-provided AMR Portal `2026-07` phenotype parquet:
8,666,443 bytes, 1,714,486 rows, 34 columns, SHA-256
`ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`.
The file still matches the recorded size and digest. Its external-source
record is in `docs/ARTIFACT_MANIFEST.json`; the parquet is not in the
repository.

Exact pair filters use trimmed, case-insensitive equality for `species` and
`antibiotic_name`. A/B count the raw `resistance_phenotype` only on rows with
the named `ast_standard`; C/D count the corresponding updated field across
all exact-filtered pair rows. A BioSample is binary-eligible only when all
nonempty labels in that view agree and equal exactly `resistant` or
`susceptible`. Conflicts, intermediate, other, and missing labels are not
recoded. Assembly-listed counts are joined by BioSample across all pair rows,
as in D-014; they do not establish retrieval or AST-genome identity.

Evidence labels in this document mean:

- **Verified:** checked against the source parquet or an existing generated
  artifact in this checkout.
- **Descriptive:** a measured distribution; it is not causal evidence.
- **Unverified:** absent from the available source/artifacts or not tested.
- **Plausible risk:** a concern supported by observed data but not proven to
  be a defect or duplicate.

Per-view metadata summaries below use binary-eligible BioSamples. For each
metadata field, row values were collapsed per BioSample to its sole distinct
nonempty value, `(missing)`, or `(multiple values)`. Counts therefore refer
to BioSamples, not rows. Publication strings can contain multiple
semicolon-separated identifiers and are not necessarily a single independent
publication. `collection_year` is not a verified AST testing year; the source
has no verified AST test-date field.

## 3. Human-review decision table

All class and assembly counts below are **verified descriptive counts**.
`R/S` means resistant/susceptible distinct binary-eligible BioSamples;
assembly-listed is a subset of that binary denominator, not retrieved
genomes. The table presents alternatives without ranking or selection.

| Candidate | Binary eligible (R/S; R%) | Assembly-listed R/S (total / eligible) | Main candidate-specific evidence or concern | Current assessment |
|---|---:|---:|---|---|
| *E. coli*–ciprofloxacin A | 4,364 (987/3,377; 22.6%) | 891 / 3,202 (4,093 / 4,364) | Raw CLSI view; within-view raw/updated CLSI disagreement 299/2,550 rows. | Upper-bound class counts pass; source and linkage unresolved. |
| *E. coli*–ciprofloxacin B | 4,793 (1,441/3,352; 30.1%) | 581 / 725 (1,306 / 4,793) | Raw EUCAST view; 270/2,359 comparable rows disagree with updated EUCAST. Lowest assembly-listed headroom among the *E. coli* views; platform, publication, and collection-year metadata are often missing. | Upper-bound class counts pass; weaker assembly-listed headroom and source gaps. |
| *E. coli*–ciprofloxacin C | 11,734 (4,133/7,601; 35.2%) | 3,189 / 6,603 (9,792 / 11,734) | Updated CLSI view; 6,990/11,734 eligible BioSamples have missing AST standard metadata. Updated inference provenance is not recovered. | Larger descriptive pool; label provenance and linkage unresolved. |
| *E. coli*–ciprofloxacin D | 13,656 (6,036/7,620; 44.2%) | 5,054 / 6,611 (11,665 / 13,656) | Updated EUCAST view; 1,768 `<=0.5 mg/L` and 135 `<=1 mg/L` BioSamples are labelled resistant. D-010 and historical inference path remain open. | Largest nominal pool, but has the strongest phenotype-validity blocker. |
| *K. pneumoniae*–meropenem A | 2,608 (870/1,738; 33.4%) | 709 / 1,522 (2,231 / 2,608) | Raw CLSI view; within-view raw/updated CLSI disagreement 2/2,339 comparable rows. | Upper-bound class counts pass; linkage and lineage evidence absent. |
| *K. pneumoniae*–meropenem B | 1,248 (419/829; 33.6%) | 330 / 739 (1,069 / 1,248) | Raw EUCAST view; 1 within-view conflict; 6/443 comparable rows disagree with updated EUCAST. One publication group has 639 BioSamples, 1 R / 638 S. | Smallest *K. pneumoniae* pool; substantial source and metadata concentration. |
| *K. pneumoniae*–meropenem C | 6,010 (2,665/3,345; 44.3%) | 2,107 / 3,197 (5,304 / 6,010) | Updated CLSI view; 1 conflict; AST standard missing for 3,305/6,010 eligible BioSamples. Per-view MIC exposure is descriptive, not a breakpoint validation. | Upper-bound class counts pass; updated label provenance and lineage unknown. |
| *K. pneumoniae*–meropenem D | 5,737 (2,150/3,587; 37.5%) | 1,619 / 3,422 (5,041 / 5,737) | Updated EUCAST view; 4 conflicts; AST standard missing for 3,166/5,737 eligible BioSamples. Per-view MIC exposure is descriptive, not a breakpoint validation. | Upper-bound class counts pass; updated label provenance and lineage unknown. |

References for the counts and conflicts:
`results/stage2_pair_inspection_2026-07/inspect_2026-07_Escherichia_coli__ciprofloxacin_usability_summary.csv`,
`..._usability_views.csv`,
`results/stage2_pair_inspection_2026-07/inspect_2026-07_Klebsiella_pneumoniae__meropenem_usability_summary.csv`,
and `..._usability_views.csv`. The complete path stems and all related tables
are under `results/stage2_pair_inspection_2026-07/`. Class shares are
resistant divided by binary-eligible BioSamples.

## 4. Per-view MIC exposure and raw/update comparison

The following **targeted BioSample-level exposure summary** was calculated
from the verified parquet. A/B use the rows in their standard-specific view;
C/D use all exact-filtered pair rows. Among each view's binary-eligible
BioSamples, measurement rows with normalized units `mg/L` were grouped as
exact-only (`=`/`==`), censored-only (`<`, `<=`, `≤`, `>`, `>=`, `≥`),
mixed exact-and-censored, or no `mg/L` measurement. The table reports
BioSamples as `R/S`. “No mg/L measurement” includes no qualifying mg/L row;
it does not imply the source BioSample had no AST record. These categories do
not interpret MIC intervals against breakpoints.

| Candidate view | Exact-only (R/S) | Censored-only (R/S) | Mixed (R/S) | No mg/L measurement (R/S) |
|---|---:|---:|---:|---:|
| *E. coli* A | 213 (26/187) | 3,686 (700/2,986) | 0 | 465 (261/204) |
| *E. coli* B | 605 (418/187) | 1,597 (556/1,041) | 0 | 2,591 (467/2,124) |
| *E. coli* C | 1,369 (784/585) | 9,608 (2,910/6,698) | 1 (0/1) | 756 (439/317) |
| *E. coli* D | 1,369 (784/585) | 11,511 (4,813/6,698) | 1 (0/1) | 775 (439/336) |
| *K. pneumoniae* A | 208 (172/36) | 2,060 (646/1,414) | 0 | 340 (52/288) |
| *K. pneumoniae* B | 246 (206/40) | 164 (94/70) | 1 (1/0) | 837 (118/719) |
| *K. pneumoniae* C | 1,314 (919/395) | 4,686 (1,742/2,944) | 5 (4/1) | 5 (0/5) |
| *K. pneumoniae* D | 1,049 (413/636) | 4,680 (1,735/2,945) | 3 (2/1) | 5 (0/5) |

For A/B, a separate within-view raw-versus-updated comparison is possible.
Rows are compared only when both normalized labels are nonempty; denominator
is comparable observation rows, percentages are row-level, and BioSample
counts are shown separately. These figures include all units and are not a
MIC-only disagreement analysis.

| Raw view | Matching updated field | Disagreeing / comparable rows | Row rate | Disagreeing / comparable BioSamples |
|---|---|---:|---:|---:|
| *E. coli* A | `Updated_phenotype_CLSI` | 299 / 2,550 | 11.73% | 299 / 2,549 |
| *E. coli* B | `Updated_phenotype_EUCAST` | 270 / 2,359 | 11.45% | 270 / 2,358 |
| *K. pneumoniae* A | `Updated_phenotype_CLSI` | 2 / 2,339 | 0.09% | 2 / 2,339 |
| *K. pneumoniae* B | `Updated_phenotype_EUCAST` | 6 / 443 | 1.35% | 6 / 439 |

No equivalent raw-versus-updated comparison is reported for C/D: those views
are the updated fields themselves. Missing labels are excluded, not counted
as agreements. These targeted results are reproducible from the external
source hash above using the exact pair/view definitions and denominator rules
in this section; the existing full-pair disagreement outputs remain in
`results/stage2_pair_inspection_2026-07/`.

### Phenotype validity and EUCAST provenance

The Stage 1 audit verified the EUCAST 2025 Enterobacterales ciprofloxacin
row: S `<=0.25 mg/L`, ATU `0.5 mg/L`, R `>0.5 mg/L`, using the archived
version-pinned workbook and AMR v3.0.0 source. The updated EUCAST D field
assigns resistant to all 1,768 `<=0.5 mg/L` BioSamples and all 135 `<=1
mg/L` BioSamples. `<=0.5` is an interval, not an exact value at the ATU;
`<=1` spans the R boundary. Neither can be interpreted as an exact
measurement.

The available release-pinned Portal/AMR source does not recover the exact
historical inference invocation, preprocessing, breakpoint-year selection,
or options. The observed pattern differs from the documented default AMR v3
path under the cited breakpoint, but **does not establish a Portal bug**.
D-010 remains open and is not changed here. The historical evidence and
limitations are detailed in `docs/CENSORED_MIC_INVESTIGATION.md` and
`docs/STAGE_1_FINAL_AUDIT.md`, including the corrected MIC-only
raw/update tables in
`results/censored_mic_final_2026-12-26_mg_l_final/`.

For *K. pneumoniae*–meropenem, the MIC exposure counts above do not establish
the correctness of either raw or updated phenotype. This targeted assessment
does not re-audit meropenem breakpoint editions or reconstruct its inference
pipeline. The CLSI/EUCAST views are kept separate throughout.

## 5. Source composition and heterogeneity

This table gives the most common metadata value among binary-eligible
BioSamples in each view. Class counts are resistant/susceptible within that
metadata group. `Publication` values may be semicolon-joined and are not
independent-study counts. `Year` is **collection year**, not AST testing year.
The distributions are descriptive and demonstrate meaningful source
concentration or missingness; they do not show that source caused phenotype
or disagreement.

| View | Largest country group (R/S) | Largest AST method group (R/S) | Largest platform group (R/S) | Largest publication value (R/S) | Largest collection-year group (R/S) | Main source caveat |
|---|---|---|---|---|---|---|
| *E. coli* A | USA 2,640 (720/1,920) | Broth dilution 3,891 (675/3,216) | BD Phoenix 2,068 (348/1,720) | Missing 3,836 (692/3,144) | 2020: 1,508 (251/1,257) | USA is 60.5% of the view; Canada contributes 1,125 (3/1,122). |
| *E. coli* B | Norway 1,890 (243/1,647) | Broth dilution 2,475 (1,022/1,453) | Missing 2,946 (655/2,291) | Missing 2,436 (504/1,932) | Missing 2,546 (520/2,026) | Norway and UK together contribute 2,970; source metadata missingness is high. |
| *E. coli* C | USA 4,693 (978/3,715) | Broth dilution 9,823 (3,511/6,312) | Sensititre 4,487 (138/4,349) | Missing 6,377 (1,164/5,213) | 2019: 3,429 (1,478/1,951) | Japan contributes 2,464 (1,695/769); AST standard missing for 6,990. |
| *E. coli* D | USA 6,331 (2,616/3,715) | Broth dilution 11,677 (5,365/6,312) | Sensititre 4,735 (386/4,349) | Missing 8,127 (2,902/5,225) | 2019: 3,863 (1,912/1,951) | Japan contributes 2,464 (1,695/769); AST standard missing for 7,180. |
| *K. pneumoniae* A | USA 1,959 (692/1,267) | Broth dilution 2,410 (791/1,619) | BD Phoenix 1,616 (482/1,134) | `29323230;33075053;33659219`: 1,552 (465/1,087) | 2014: 715 (250/465) | USA is 75.1%; the top publication string is 59.5% of the view. |
| *K. pneumoniae* B | Norway 639 (1/638) | Missing 744 (77/667) | Missing 982 (299/683) | `34935048`: 639 (1/638) | 2015: 306 (25/281) | One Norway/publication group is 51.2% and almost entirely susceptible; Italy contributes 202 (200/2). |
| *K. pneumoniae* C | USA 2,363 (986/1,377) | Broth dilution 5,662 (2,396/3,266) | Missing 2,448 (1,421/1,027) | `29323230;33075053;33659219`: 1,552 (465/1,087) | 2014: 1,482 (546/936) | Japan contributes 771 (87/684); AST standard missing for 3,305. |
| *K. pneumoniae* D | USA 2,199 (731/1,468) | Broth dilution 5,464 (1,992/3,472) | Missing 2,321 (1,135/1,186) | `29323230;33075053;33659219`: 1,485 (353/1,132) | 2014: 1,415 (405/1,010) | Japan contributes 742 (28/714); AST standard missing for 3,166. |

The per-view metadata query also found substantial publication/platform
missingness in *E. coli* B–D; collection year is missing for 2,546 BioSamples
in B and 606/723 in C/D, respectively. Country is missing for 845 BioSamples
in B.
*K. pneumoniae* B has 744/1,248 missing methods and 982/1,248 missing
platforms. Updated views C/D contain many BioSamples whose AST standard is
missing, so they cannot be assumed to represent a single testing-standard
stratum. Database/source strings also vary; e.g. the most common values are
`NCBI_antibiogram` for E. coli A/D, `PATRIC` for E. coli B/C and K.
pneumoniae B, and `PATRIC;CABBAGE_PubMed_data` for K. pneumoniae A/C/D.

The repository's pair-level `*_by_country.csv`, `*_by_publication_top.csv`,
`*_by_year.csv`, `*_lab_method.csv`, and standard/method disagreement files
provide supporting distributions, but are not substitutes for this
BioSample-level per-view summary. Strata are clustered by source/publication
and metadata can be missing or multi-valued. No causal interpretation or
reliable within-source generalization is warranted from these descriptive
counts.

## 6. Genome retrieval and sample feasibility check

Assembly-listed binary counts in the decision table are verified only as
nonempty `assembly_ID` associations in the parquet. A reproducible small
probe sample was selected by candidate view and class: among assembly-listed
binary BioSamples, choose the BioSample with minimum SHA-256 of
`"stage2-v1:" + BioSample_ID`; use its lexicographically first linked
accession. This yields 16 view/class slots and 12 unique accessions, with
four accessions reused across views:

| Pair | View/class slot(s) | BioSample | Assembly accession |
|---|---|---|---|
| *E. coli*–ciprofloxacin | A-R | SAMN07291521 | GCA_003075555.1 |
| *E. coli*–ciprofloxacin | A-S; D-R | SAMN26308665 | GCA_023869885.1 |
| *E. coli*–ciprofloxacin | B-R | SAMN47623301 | GCA_049208285.1 |
| *E. coli*–ciprofloxacin | B-S | SAMN31087217 | GCA_025831175.1 |
| *E. coli*–ciprofloxacin | C-R | SAMN26305165 | GCA_023882925.1 |
| *E. coli*–ciprofloxacin | C-S; D-S | SAMN27524964 | GCA_025528455.1 |
| *K. pneumoniae*–meropenem | A-R | SAMN06438248 | GCA_022064425.1 |
| *K. pneumoniae*–meropenem | A-S | SAMN06438379 | GCA_022067585.1 |
| *K. pneumoniae*–meropenem | B-R | SAMN43765577 | GCA_043905385.1 |
| *K. pneumoniae*–meropenem | B-S | SAMEA8948573 | GCA_021918485.1 |
| *K. pneumoniae*–meropenem | C-R; D-R | SAMEA3729873 | GCA_900509165.1 |
| *K. pneumoniae*–meropenem | C-S; D-S | SAMEA3538659 | GCA_900515755.1 |

**Retrieval result in this workspace: unavailable.** The fixed-sample
retrieval script made one DNS preflight per host. Both `api.ncbi.nlm.nih.gov`
and `www.ebi.ac.uk` failed to resolve, so it made no HTTP requests. The
accession table records 12/12 DNS-unavailable, 24 endpoint-attempt rows, zero
downloaded bytes, no payload hashes, and FASTA parsing not attempted.
Supporting records are
`results/stage2_assembly_probe_2026-12-26_workspace/accession_results.csv`,
`endpoint_attempts.csv`, and `run_manifest.json`.

This workspace could not resolve `colab.research.google.com` either, and no
authenticated Colab runtime was available to this session. Separately, a
Colab execution was reported to retrieve 12/12 accessions and parse all as
valid FASTA. That result is historical/external evidence: the FASTA payloads,
download checksums, run manifest and parse records are not present in this
checkout, so it cannot yet be independently reproduced here. It is not a
conflict with the workspace DNS result; network and runtime environments
differ. The Colab result does not perform QC or establish AST-genome linkage.
Exact instructions for rerunning or handing back the fixed 12-accession probe
are in `README.md`. No workspace genome bytes were downloaded, no workspace
QC was performed, and no QC threshold was applied or invented.

## 7. Isolate duplication, BioSample mapping, and phenotype linkage

Targeted pair-wide source checks (not limited to binary views) found:

| Pair | Distinct listed assemblies | BioSamples with >1 assembly | Assemblies mapped to >1 BioSample | SRA accessions mapped to >1 BioSample | Repeated nonempty `isolate` strings |
|---|---:|---:|---:|---:|---:|
| *E. coli*–ciprofloxacin | 12,803 | 0 | 0 | 0 | 162 distinct strings; 334 BioSamples affected |
| *K. pneumoniae*–meropenem | 6,898 | 0 | 0 | 0 | 10 distinct strings; 20 BioSamples affected |

Within each pair, each nonempty assembly accession mapped to one BioSample,
and no BioSample had multiple distinct assembly accessions in the pair rows.
No nonempty SRA accession mapped to multiple BioSamples within either pair.
By contrast, repeated `isolate` values include generic numeric identifiers
(e.g. `205` maps to four E. coli BioSamples; `12` maps to two K.
pneumoniae BioSamples). These are **duplicate-candidate signals**, not proof
of repeated physical isolates: isolate identifiers may be reused across
studies or source databases. They require publication/source reconciliation.

The shared BioSample ID is a portal association, not proof that the exact AST
inoculum and genome assembly represent the same physical isolate. No external
sample records or accession metadata could be retrieved here to validate that
link. The open same-isolate and linkage questions in D-014 therefore remain
critical for all eight views.

## 8. Lineage feasibility and Stage 2 blockers

No genome was retrieved or QC-passed, and no lineage/cluster assignments,
pairwise distances, or nearest-training distance distributions exist for
these candidates in the verified artifacts. There is no evidence yet that a
candidate has at least 10 distinct genomic lineages/clusters, or that
resistant examples are distributed across enough held-out groups to support
meaningful VME estimation. The **10-cluster floor is the existing provisional
D-008 criterion**, not a new threshold; its result is `not evaluable here`.
No alternative lineage threshold is proposed.

Critical blockers before any final selection:

1. **Label validity (D-010):** human resolution of the candidate label field
   and conflicting-BioSample policy; for E. coli D, resolve the EUCAST
   censored-MIC provenance question without treating intervals as exact or
   asserting an unproven Portal bug.
2. **Usable-genome denominator (D-014 F5):** establish retrieval for a
   representative set, specify/approve QC criteria, then measure
   retrieval/QC-passed counts by candidate and class.
3. **AST-genome linkage and deduplication:** reconcile BioSample/assembly and
   repeated `isolate` strings with source records; establish whether multiple
   BioSamples can represent one physical isolate and which assembly belongs
   to the AST record.
4. **Lineage feasibility:** after a permitted genome set exists, apply a
   pre-specified, label-blind lineage method and the protocol's fixed-before-
   label distance threshold; report cluster counts and class composition.
   Confirm the held-out folds can support VME estimation before model work.
5. **Source robustness:** inspect per-view source/country/publication
   distributions at the chosen target definition; collection year must not
   be substituted for AST testing year. Address missing and clustered source
   metadata before claiming generalizability.
6. **K. pneumoniae phenotype interpretation:** verify meropenem-specific
   breakpoint and inference provenance if any updated view remains under
   consideration; current exposure counts are not an interpretation audit.

## 9. Recommendation, alternatives, and minimum review checks

**Recommendation:** do not select a pair or view on the present evidence.
All eight have adequate nominal BioSample counts for continued feasibility
work, but none has demonstrated the genomic usability or leakage-safe lineage
feasibility required by D-008/D-014. The bottleneck is evidence quality and
linkage, not the current assembly-listed totals.

Alternatives remain genuinely distinct rather than interchangeable:

- A/B use raw resistance calls attached to CLSI/EUCAST rows, but are not
  validated truth labels; their source composition and raw/update
  disagreements differ.
- C/D provide larger updated-label pools for E. coli but depend on unresolved
  inference provenance. E. coli D additionally carries the censored-MIC
  concern; this is unresolved, not proof of an implementation defect.
- K. pneumoniae C/D have larger class counts than A/B and do not share this
  ciprofloxacin-specific breakpoint concern, but updated label provenance,
  source heterogeneity, linkage, and lineage counts remain unverified.
- The smaller raw K. pneumoniae B view has a highly concentrated
  Norway/publication group and less metadata completeness; its nominal count
  alone does not resolve that risk.

Minimum evidence package before asking for final selection:

1. Resolve D-010 and document the exact target label and conflict rule without
   pooling standards.
2. Repeat the 12-accession retrieval probe from a network-enabled environment;
   record accession resolution, BioSample linkage, download source, bytes,
   checksums, and FASTA assembly statistics. Expand only if the sample
   succeeds and the user-approved scope requires it.
3. Agree on and document genome QC and same-isolate/deduplication rules
   before applying them; report retained R/S denominators by view.
4. Establish per-view lineage counts and held-out class support using the
   protocol's predeclared lineage process, without tuning thresholds to labels.
5. Review per-view source concentration and missingness, especially the
   E. coli D censored-EUCAST assignments and K. pneumoniae B
   publication/country concentration.

No pair or view is recommended for selection pending these checks. No genome
retrieval, label modification, model development, abstention experiment, or
Stage 3 work was performed.

## 10. Reproducibility, artifacts, and limitations

Candidate feasibility and metadata references:

- `scripts/03_probe_assembly_retrieval.py` and
  `tests/test_assembly_retrieval_probe.py` — fixed 12-accession, standard-library
  retrieval/FASTA probe and synthetic tests; no QC
- `results/stage2_assembly_probe_2026-12-26_workspace/` — 12 accession-level
  DNS results and 24 endpoint-attempt records from this workspace
- `README.md` — exact Colab invocation and result handoff instructions
- `docs/STAGE_1_FINAL_AUDIT.md`, `docs/CENSORED_MIC_INVESTIGATION.md`,
  `docs/STAGE_2_FEASIBILITY_PREPARATION.md`
- `results/stage2_pair_inspection_2026-07/inspect_2026-07_*_usability_summary.csv`
  and `*_usability_views.csv`
- `results/stage2_pair_inspection_2026-07/inspect_2026-07_*_by_country.csv`,
  `*_by_publication_top.csv`, `*_by_year.csv`, `*_lab_method.csv`,
  `*_disagreement_by_standard_method_*.csv`, and
  `*_duplicate_biosamples.csv`
- `results/censored_mic_final_2026-12-26_mg_l_final/` for the E. coli
  MIC-only categories and corrected raw/update comparisons
- `docs/DECISIONS.md` D-008–D-014 and `docs/PROTOCOL.md` for approved
  provisional thresholds, label requirements, and evaluation gates

The newly summarized meropenem per-view MIC exposure and all-view
source-stratified summaries were computed directly from the checksum-verified
external parquet using the filters and aggregation rules stated above; these
targeted values are transcribed here and are not a new repository CSV. The
retrieval-probe tests cover synthetic network responses and FASTA parsing, not
real assembly availability or QC. The full test suite likewise does not
validate the scientific correctness of these real-data outputs. No analysis
suite or model was rerun.

No credit-usage meter was available in this environment. No agents were used;
the work was limited to targeted local parquet queries, one fixed-sample
retrieval run with DNS preflight only, and a failed attempt to open Colab from
the workspace browser. Neither integrated secret scanning nor coordinated
parallel validation was available. The current Python environment lacks
`pytest`; the full test suite could not be rerun. Probe CLI help, Python
compilation, artifact-shape checks, and diff checks were available; none
substitutes for running the suite.
