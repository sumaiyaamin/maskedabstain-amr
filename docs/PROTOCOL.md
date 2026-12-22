# Protocol (draft v0 – not yet approved by supervisor)

## Hypotheses (from the literature-review plan)
- H1: under lineage-held-out evaluation, abstaining on the x% of isolates furthest from training reaches VME < 1.5% at coverage
  materially above random abstention.
- H2: genomic distance to training predicts error better than the model's own probability.
- H3: post-hoc recalibration alone does not bring VME within budget; abstention adds something.
- Sanity check: a lineage-label-only model must be near chance under lineage holdout, else the split leaked.
A null result for any hypothesis is reported.

## Pipeline
00 setup → 01 download/inspect → 02 label harmonisation → 03 features (AMRFinderPlus presence/absence) →
04 lineage distance & clusters → 05 splits (lineage k-fold, geography holdout) → 06 baselines (LR, RF, XGBoost; rule-only) →
07 calibration → 08 abstention (probability rule, distance rule) → 09 risk–coverage with cluster bootstrap → 10 report.

## Gates
- G-data: ≥ N lineages containing both classes per pair (N set after inspection, before modelling). Fail → swap/drop the pair.
- G-split: label-only sanity model near chance. Fail → fix split before any result is used.
- G-novelty: full-text check of the closest prior work (see LIT_NOTES) before the gap is claimed in a manuscript.

## Open items needing the team's decision
1. Is K. pneumoniae–meropenem in scope for the course, or E. coli only?
2. Is a true independent cohort required, or is geographic holdout acceptable as "external"?
3. Source of the 1.5% VME budget – confirm (the plan states it without a citation).

---
## v0.2 amendments (2026-12-22) - supersede conflicting text above
- Pairs provisional (D-001); feasibility gate G-data must pass per pair after the inspect report is reviewed.
- Abstention rules compared: probability threshold (strong baseline), distance threshold, combined; random abstention as reference. H2 is an open test, possibly negative (D-003, pending approval).
- Error budget: provisional 1.5% plus grid 1.5/3/5/7.5/10%, judged on the upper 95% cluster-bootstrap bound; thresholds chosen on validation only (docs/ERROR_BUDGET.md).
- Evaluation tracks, kept separate: (A) lineage-held-out grouped CV; (B) geographic holdout, a **proxy** only. For every split, compute and report nearest-neighbour genomic distance of test to train (distribution vs a random split) before interpreting results.
- Lineage-distance strategy (to confirm with user): Mash distance on assemblies fetched by assembly_ID (access via portal/NCBI to be verified), with MLST as a coarse cross-check; AMR-gene Jaccard is NOT used as the lineage definition. Distance threshold for clusters fixed before inspecting labels.
- Sanity check retained: lineage-label-only model near chance under lineage holdout.
- No main training/evaluation until the user approves (D-005).
