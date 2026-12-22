# VME error budget: evidence and handling

**Decision (provisional, D-004): 1.5% is NOT adopted as a justified clinical threshold.** It stays a provisional primary reference, with a pre-declared sensitivity grid. Recorded before any test-set evaluation.

## What was verified
- FDA, "Class II Special Controls Guidance Document: Antimicrobial Susceptibility Test (AST) Systems" (issued 28 Aug 2009; fda.gov/media/88069/download). For device-vs-reference evaluation: major discrepancy rate <3%; very major discrepancy criteria depend on the number of resistant isolates tested, with an upper 95% confidence limit <7.5% and a lower 95% confidence limit <=1.5% (printed form); growth failure <10%.
  - Meaning: 1.5% is a **lower-confidence-limit benchmark for commercial AST device clearance**, not a flat per-isolate clinical requirement, and not specific to genome-based ML or to abstention.
- No published clinical-outcome evidence for a specific VME threshold was found in what was searched.

## Not verified (do not cite until checked)
- ISO 20776-2:2021 acceptance criteria (paywalled; cited by Samuelsen et al., Clin Microbiol Infect 2026, doi:10.1016/j.cmi.2026.05.012).
- CLSI M52 and EUCAST validation criteria.
- The numeric threshold Scheper et al. call "accepted".

## Handling in the study
1. Primary reporting reference: VME <= 1.5% **judged on the upper 95% cluster-bootstrap bound**, labelled "device-benchmark-inspired, provisional".
2. Sensitivity grid declared now: 1.5, 3, 5, 7.5, 10% (config `abstention.vme_budget_grid`). Report the maximum coverage achieving each budget, per rule, per pair.
3. Because VME is computed on resistant isolates only, report the number of resistant isolates in each test fold and the CI; a budget is not claimed met when the CI is too wide to support it.
4. Report ME and categorical agreement alongside, so a lower VME is not bought with an unreported rise in ME.
5. Thresholds for the abstention rules are chosen on validation data only; the test set is scored once per frozen configuration.
6. If ISO/CLSI/EUCAST criteria are later verified, add them to the grid; do not replace the pre-declared values after seeing results.
