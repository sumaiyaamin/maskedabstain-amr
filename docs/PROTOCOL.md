# Protocol (draft v0.3 = v0 text + v0.2 amendments + D-007/D-008; not yet approved by supervisor)

## Abstention rules and recalibration (definitions; proposed rule-neutral wording)
All rules are evaluated on the same models, the same lineage-aware splits and the same test folds.
- **R0 random abstention (reference only):** abstains at random at matched coverage; repeated draws with fixed seeds (number of draws fixed in the config before test evaluation).
- **Rc confidence-only (the strong baseline; config name `probability_threshold`):** abstains on the isolates whose uncertainty score, computed from the model's own predicted probability only, is highest. The exact score is fixed before test evaluation.
- **Rd distance-only (config name `distance_threshold`):** abstains on the isolates with the largest genomic distance to the training set; no model output is used. The distance measure follows the lineage-distance strategy (D-002) and is fixed before test evaluation.
- **Rcd combined (config name `combined`):** uses both signals; the combination function is fixed and any tuning uses validation data only, before test evaluation.
- **Post-hoc recalibration is not abstention:** it adjusts predicted probabilities (fitted on validation data) and removes no predictions, so coverage stays 100%. Arms compared: raw; recalibrated (full coverage); each rule R in {Rc, Rd, Rcd} applied to the raw model; each rule applied to the recalibrated model; R0 at matched coverage as the reference for every abstaining arm.
- Every arm is summarised as a coverage-VME curve with cluster-bootstrap CIs under lineage-aware evaluation, and judged against the budget grid (1.5% provisional reference plus the sensitivity grid, D-004). ME and categorical agreement are reported alongside.

## Hypotheses (rule-neutral restatement of v0 H1 and H3; H2 as approved in D-007)
- **H1 (comparative estimand; each rule against the random reference; no ranking of rules assumed):** for each rule r in {Rc, Rd, Rcd}, estimate the VME difference between r and R0 at matched coverage, with a CI, and report for each budget in the grid the largest coverage at which the upper 95% bound of VME stays within budget, for r and for R0. H1 is estimation, not a directional test: it claims in advance neither that any rule beats R0 nor which rule is best, and **no material-effect margin is specified**. If a confirmatory directional or "material" hypothesis is wanted later, its margin must be specified before test evaluation and recorded in DECISIONS.md.
- **H2 (non-directional, D-007):** does genomic distance add value beyond confidence? H2a compares Rd with Rc; H2b compares Rcd with Rc; both two-sided, on the coverage-VME curve (largest coverage within each budget; VME at fixed coverage), with cluster-bootstrap CIs. The summary metric is fixed before test evaluation. Distance may add nothing; there is prior contrary evidence in TB (Anojulu & Puttagunta, see LITERATURE_VERIFICATION.md).
  Research question: "Does genomic distance provide additional value beyond prediction confidence in reducing very major errors (VME) under lineage-aware evaluation, and does combining both signals improve the coverage-VME trade-off?"
- **H3 (recalibration and abstention kept distinct; no direction assumed):** H3a: does recalibration alone (coverage 100%) change VME relative to the raw model, and does VME at full coverage fall within each budget? H3b: do the coverage-VME curves of Rc, Rd and Rcd differ between the raw and the recalibrated model? (Recalibration can change a rule's scores; whether it does is tested, not assumed.) H3c: relative to the recalibrated full-coverage arm, how does each abstention rule change VME and coverage? [v0 expected "recalibration alone does not bring VME within budget; abstention adds something". That directional expectation is dropped here unless you ask for it to be kept as a labelled expectation. OPEN]
- Sanity check: a lineage-label-only model must be near chance under lineage holdout, else the split leaked.
Every hypothesis is reported whichever way it comes out; null and negative results are reported.

## Pipeline
00 setup → 01 download/inspect → 02 label harmonisation (target label OPEN, D-010) → 03 features (AMRFinderPlus presence/absence) →
04 lineage distance & clusters → 05 splits (lineage k-fold, geography holdout) → 06 baselines (LR, RF, XGBoost; rule-only) →
07 post-hoc recalibration (separate from abstention) → 08 abstention (Rc confidence-only, Rd distance-only, Rcd combined; R0 random as reference) → 09 risk–coverage with cluster bootstrap → 10 report.

## Gates
- G-data (D-008, provisional research-planning thresholds, not clinical requirements and not analysis filters), per pair: at least 500 usable
  unique isolates, at least 200 resistant, at least 200 susceptible, at least 10 distinct genomic lineages/clusters. "Usable" is defined in D-014:
  phenotype-usable and assembly-listed counts are reported separately; assembly-listed is an upper bound, and "genomic-usable" is reserved for
  assemblies verified retrievable, QC-passed and validly linked to the AST record (D-014 F5, not yet checked). CLSI and EUCAST are never pooled;
  conflicting BioSamples are not silently resolved.
  A pair that fails is excluded with written justification in DECISIONS.md, not silently.
- G-split: label-only sanity model near chance. Fail → fix split before any result is used.
- G-novelty: full-text check of the closest prior work (see LIT_NOTES) before the gap is claimed in a manuscript.

## Open items needing the team's decision
1. Is K. pneumoniae–meropenem in scope for the course, or E. coli only? (still open; both provisional, D-001)
2. External population: country holdout = geographic proxy only; search for an independent cohort continues (D-002).
3. VME budget: provisional, sensitivity grid declared (D-004, ERROR_BUDGET.md).
4. Target phenotype label, conflicting-BioSample rule, multi-assembly rule, same-isolate detection: OPEN (D-010, D-014).

---
## v0.2 amendments (2026-12-22) - supersede conflicting text above
- Pairs provisional (D-001); feasibility gate G-data must pass per pair after the inspect report is reviewed.
- Abstention rules compared: probability threshold (strong baseline), distance threshold, combined; random abstention as reference. H2 is an open, non-directional test, possibly negative (D-007, approved with modification).
- Error budget: provisional 1.5% plus grid 1.5/3/5/7.5/10%, judged on the upper 95% cluster-bootstrap bound; thresholds chosen on validation only (docs/ERROR_BUDGET.md).
- Evaluation tracks, kept separate: (A) lineage-held-out grouped CV; (B) geographic holdout, a **proxy** only. For every split, compute and report nearest-neighbour genomic distance of test to train (distribution vs a random split) before interpreting results.
- Lineage-distance strategy (to confirm with user): Mash distance on assemblies fetched by assembly_ID (access via portal/NCBI to be verified), with MLST as a coarse cross-check; AMR-gene Jaccard is NOT used as the lineage definition. Distance threshold for clusters fixed before inspecting labels.
- Sanity check retained: lineage-label-only model near chance under lineage holdout.
- No main training/evaluation until the user approves (D-005).
