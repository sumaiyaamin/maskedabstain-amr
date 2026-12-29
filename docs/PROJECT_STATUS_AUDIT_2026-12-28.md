# Project status audit (Phases 1-4 execution decision, 28 December 2026)

Scope: repository audit, integration preparation, label reliability and final-experiment
readiness. Nothing here selects a pair or view, changes labels, `configs/study.yaml` or D-010,
or starts a model run. Evidence labels: **Verified** (checked in this checkout or by running the
code below), **Reported** (from a committed document or user-run output I did not re-execute),
**Unverified**.

Audited ref: `origin/main` = `fe49ba2` (merge of PR #2). Work branch for this task:
`review/integration-prep-candidate-a` (unmerged).

## 1. What is completed (Reported unless marked)

| Item | Evidence |
|---|---|
| Release 2026-07 `phenotype.parquet` inspected (1,714,486 rows, sha256 `ee029e95...cd75d62`) | `docs/DATA_INSPECTION_LOG.md`, `docs/ARTIFACT_MANIFEST.json` |
| Pair feasibility, country diagnostics, accession diagnostics (user-run, real data) | `docs/PAIR_FEASIBILITY_REPORT.md`, log sections F/F2 |
| Censored-MIC audit of EUCAST-updated *E. coli*-ciprofloxacin labels | `docs/CENSORED_MIC_INVESTIGATION.md`, `docs/STAGE_1_FINAL_AUDIT.md` |
| Stage 2 assessment of all eight pair/view candidates | `docs/STAGE_2_FINAL_CANDIDATE_ASSESSMENT.md` (recommends deferring selection) |
| Candidate A (*E. coli*-ciprofloxacin, view A) BioSample/assembly manifest | `results/candidate_a_genome_readiness/` (**Verified**: counts reproduced below) |
| Candidate A retrieval: 4,093 accessions, 4,093 retrieved, 0 failed (4,068 `integrity_verified`, 25 `compressed_mismatch_sequence_verified`) | `results/candidate_a_retrieval/retrieval_evidence_summary.json`; only Batch 1 (25 rows) is row-level in the repo; FASTA payloads are on the user's Drive, not here |
| QC pipeline implemented; real run did **not** complete (CheckM2 exit 137; taxonomy failed for all 4,093) | README "Genome QC status"; now superseded as a gate (section 5) |
| Test suite | **Verified** here: 72 passed, 2 skipped (DuckDB absent in this sandbox) before my additions; 80 on the user's environment per README |

## 2. Partially completed

- Genome QC: QUAST finished in the old run; CheckM2/taxonomy failed; FastANI not run. **Not required any more.**
- Retrieval evidence: summary-level only for 4,068 of 4,093 accessions.
- Label reliability: the EUCAST `<=0.5` anomaly is documented but the portal's historical inference call is unrecoverable.

## 3. Not started (**Verified**: no code or outputs exist)

`src/maskedabstain/` held only a 12-line `metrics.py` (`error_rates`) before this task. There is no feature
extraction, lineage assignment or distance code, no grouped/lineage split, no model, calibration, abstention rule,
cluster bootstrap or label-only sanity-check code, and no results of any such run. The README and Stage 2 documents
say the same ("No prediction, abstention, or Stage 3 experiment has begun").

## 4. Authoritative data and decisions

- Phenotype source: portal release 2026-07 parquet (external, hash recorded). Views A-D stay separate (D-009).
- Provisional pairs (D-001): *E. coli*-ciprofloxacin; *K. pneumoniae*-meropenem. **No pair or view is selected**; D-010 (target label), the conflicting-BioSample rule and the assembly-verification method are open.
- `configs/study.yaml` still has placeholders: `release: null`, `phenotype.standard: CLSI` (placeholder per D-010), `lineage_distance_threshold: null`. I left it unchanged.
- `amr_merged_export.csv`: **not found** in the working tree, in any branch's history (`git log --all -S`), or elsewhere on this sandbox. It cannot be audited until you supply it or its path/schema. A plausible but **Unverified** guess is an export of the portal's `phenotype_genotype_merged.parquet` (listed in `docs/DATA.md`).

## 5. Explicit decision recorded: no mandatory genome-QC gate

Per your 28 December instruction (D-021): integration and the final experiment do not wait for QC; no genome is
claimed QC-passed; the absence of QC filtering is a stated limitation; QC outputs are not deleted; a QC sensitivity
analysis stays possible. The integration table carries `qc_status = NOT_RUN`.

## 6. Integration results (**Verified**: produced by `scripts/11_integrate_candidate_a.py`, committed outputs in `results/integration_candidate_a/`)

| Quantity | Value |
|---|---|
| Candidate A BioSamples (view A, binary-eligible) | 4,364 (987 resistant, 3,377 susceptible) |
| Re-derived independently from the all-pair-rows extract | identical set and labels (0 only-in-manifest, 0 only-in-rederived, 0 label mismatches) |
| Assembly-listed | 4,093 (891 R, 3,202 S); 271 BioSamples without an assembly accession |
| Assembly accessions shared across BioSamples | 0; unique-assembly manifest is 4,093 one-to-one |
| Measurement type (all 4,364) | censored 3,706; exact 421; no measurement 236; mixed 1 |
| Among assembly-listed resistant (891) | censored 657; exact 118; no measurement 115; mixed 1 |
| BioSamples with a non-CLSI row whose raw label differs | 6 (flagged, kept) |
| BioSamples whose isolate string is shared with another BioSample | 15 (leakage-risk flag, nothing merged); 585 have no isolate string |
| Rows with row-level retrieval evidence | 25 (Batch 1 only) |
| Gene/feature table matched | 0: none supplied |

Candidate A composition (assembly-listed, R/S): USA 672/1,900; Canada 3/1,051; missing country 93/197; Pakistan 68/18;
2020 alone holds 251 R and 1,257 S. These are descriptive, not suitability tests.

Determinism: two runs gave byte-identical output (sha256 `a009ed8b...a7a94`). Tests: 7 new, all pass; one fails on a
reconciliation mismatch by design (nothing written).

## 7. Phase 3: unresolved label concerns carried forward

All concerns in `docs/CENSORED_MIC_INVESTIGATION.md` stand: updated EUCAST labels call all 1,768 `<=0.5 mg/L` BioSamples
resistant although EUCAST v15 and the AMR v3.0.0 default capped handling do not support that, and `used_ECOFF` is
"yes" for every such row; the historical inference call is not recoverable, so this is not a confirmed Portal bug.
Candidate A uses the **raw** CLSI-row label, so it does not inherit the view D anomaly, but raw labels are submitter
calls of unknown breakpoint vintage, and 115 of 891 assembly-listed resistant BioSamples have no MIC at all. See
`docs/LABEL_HANDLING_POLICY_PROPOSAL.md` (proposal only, D-010 stays open).

## 8. Phase 4: can the final experiment run? **No, not yet.** Blockers and recommended resolutions

| # | Blocker | Recommended resolution (needs your approval) |
|---|---|---|
| 1 | No pair/view approved; D-010 open | Approve Candidate A view A as the primary analysis target, with the label policy proposal; other views as separately reported sensitivity analyses. |
| 2 | No genome features. This sandbox has no FASTAs, no AMRFinderPlus, no network | Either supply `amr_merged_export.csv` (state its schema and key), or use the portal's per-assembly AMRFinderPlus outputs / `genotype.parquet` keyed by assembly accession, or run AMRFinderPlus on the 4,093 Drive FASTAs in Colab. Then run `scripts/11` with `--gene-table ... --gene-key-column ... --gene-key-type assembly` and review the match audit. |
| 3 | No lineage clusters; `lineage_distance_threshold: null` | Mash sketches of the Drive FASTAs, single-linkage clusters, threshold chosen from the distance distribution before looking at labels (D-002, protocol). FastANI is not needed. |
| 4 | Geographic holdout infeasible for view A: only the USA has at least 30 R and 30 S assembly-listed (Canada has 3 R) | Report lineage-aware evaluation as primary; declare the geographic proxy not evaluable for Candidate A rather than forcing a split. This changes `geography_holdout: true`, so it needs an explicit dated decision. |
| 5 | Protocol leaves "exact uncertainty score", "distance measure", "combination function" and "number of random-abstention draws" to be fixed before test evaluation; none is fixed | Propose and approve before any test evaluation: Rc score = predicted probability of the predicted class (1 - max(p, 1-p) as uncertainty); Rd = nearest-neighbour Mash distance to training; Rcd = logistic combination fitted on validation only; 1,000 random draws. |
| 6 | No split, model, calibration, abstention, bootstrap or sanity-check code | Implement after items 1-5 are approved, with synthetic-data tests; I have not started this, to avoid making experimental design choices for you. |
| 7 | Same-isolate/deduplication rule and conflicting-BioSample rule open (D-010, D-014) | Use `isolate_string_n_biosamples > 1` BioSamples as a single leakage group in splits; keep 6 cross-standard-disagreement BioSamples but flag them. |

Final experiment command: **none exists**. It has not started or completed, and nothing in this report is a result.

## 9. Housekeeping

My earlier review branches (`review/inspection-diagnostics`, `review/manifest-provenance`, `review/censored-mic-inspection`,
from a stale `main` at `698b0cb`) overlap files now rewritten on `main` (notably `scripts/01_*` and `scripts/02_*`);
recommend not merging them. `docs/DECISIONS.md` D-018 still says "not yet run" (stale).
