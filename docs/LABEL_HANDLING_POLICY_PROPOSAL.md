# Label-handling policy: PROPOSAL (not approved; D-010 stays open)

Status: proposed on 2026-12-28 for your approval. Until approved it is applied only as **flags** in the integration table;
no label is changed, dropped or chosen.

## Evidence basis
- Updated EUCAST labels (view D) contain 1,768 BioSamples with `<=0.5 mg/L` labelled resistant, which is not supported by the
  EUCAST v15 Enterobacterales row (S<=0.25, R>0.5) or the AMR v3.0.0 default capped-MIC logic; `used_ECOFF` is "yes" for all of them.
  The portal's historical inference call and breakpoint edition are unrecoverable. Not a confirmed Portal bug.
- Raw labels (views A/B) are submitter calls with unknown breakpoint vintage; 115 of 891 assembly-listed resistant Candidate A
  BioSamples have no MIC.

## Proposed rules
1. **Preserve everything.** Raw `resistance_phenotype`, `Updated_phenotype_CLSI`, `Updated_phenotype_EUCAST`, `ast_standard`,
   measurement value, sign, units and `used_ECOFF` are carried unchanged. Nothing is overwritten.
2. **One declared analysis label per run**, named in the run manifest (not mixed across fields or standards, D-009).
3. **Primary candidate:** raw label on CLSI-labelled rows (view A), because it does not depend on the unresolved updated-label inference.
   This is a recommendation for D-010, not a decision.
4. **Updated views (C, D)** are sensitivity analyses only until provenance is resolved. View D results must be reported with and without
   BioSamples whose only measurements are `<=0.5` or `<=1` (1,903 in view D; 1,865 assembly-listed), as separate analyses, never by silent exclusion.
5. **Censored vs exact MIC stay distinguishable** (`measurement_type`). No censored value is converted to an exact number.
6. **Conflicts** (BioSamples with disagreeing labels within the analysis view) are excluded from binary counts, listed, and never resolved by majority.
   Cross-standard disagreements (6 in Candidate A) are flagged and kept.
7. **Missing MIC** is not a reason to drop a BioSample, but a no-MIC sensitivity analysis is reported.
8. **No QC filter** (D-021); retained denominators are reported with and without any later QC sensitivity filter.
