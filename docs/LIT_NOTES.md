# What the literature review supports – and what it does not

The review PDF (21 Dec 2026) found 307 studies, but **only 20 were read beyond the abstract; 287 rows are auto-coded from abstracts**,
screening was single-reviewer, Scopus/WoS/Embase were not searched, and 99 included studies are from 2026 alone.
Therefore "no study lets a genome-based predictor abstain" is **a statement about that search, not an established fact**.

Earlier in this project (14 Dec 2026) targeted searches surfaced work that sits close to the claimed gap and must be read in full
before the gap is asserted (all to be re-verified; none yet read in full by us):
- conformal / abstention-style work on unseen clades in *M. tuberculosis* (Anojulu & Puttagunta, NeurIPS 2026 ICBINB workshop; OpenReview RBZSoNdztV)
- a three-state (S / R / refer) report in *P. aeruginosa* (Scheper et al., medRxiv)
- hierarchical conformal prediction for new groups (Lee, Barber, Willett, arXiv:2306.06342)
Action: read these three in full and log how MaskedAbstain-AMR differs (species/drug, distance-aware rule, VME budget, lineage-held-out scoring).

## Update 2026-12-22
Anojulu & Puttagunta (partial read) already score distance- vs confidence-based abstention on VME under lineage holdout in TB, so the review's "none reports..." sentence must not be used. Details and the comparison table: docs/LITERATURE_VERIFICATION.md.
