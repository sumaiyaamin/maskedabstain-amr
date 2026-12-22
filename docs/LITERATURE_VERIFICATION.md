# Novelty verification of the closest papers (2026-12-22)

Status key: READ-FULL = whole text read; READ-PARTIAL = abstract + selected sections/passages only; ABSTRACT = abstract/page skim only.
Nothing here establishes novelty. It records what was found in what was read. Claims are "not found in what I read", never "none exists".

| Paper (title, ID) | Access | Abstention / selective prediction | Coverage-vs-error curves | Genomic distance used for abstention | VME evaluated | Clinical error budget set in advance | Authors' / our-noted limitations |
|---|---|---|---|---|---|---|---|
| Anojulu & Puttagunta, "Phylogeny-weighted conformal prediction for genomic antibiotic susceptibility testing: four failures of a natural idea". NeurIPS 2026 ICBINB workshop, OpenReview RBZSoNdztV. DOI: none found (UNVERIFIED). Author spelling taken from scraped page. | READ-PARTIAL (abstract, Failure 3, screening, limitations) | Yes: conformal and confidence-based abstention | Abstention-budget analysis (20% budget); full curves not confirmed | **Yes**: patristic and SNP distance as abstention score vs confidence vs random, under lineage-2 holdout | **Yes** (mean VME at 20% abstention, 9 drugs) | Not found | M. tuberculosis only (CRyPTIC, 10,227 genomes), one pipeline, binarised phenotypes, 41 nested clades, negative result for one family of phylogenetic weightings. Reported: patristic 0.0718 vs no-abstain 0.0752 vs confidence 0.0471 vs random 0.0752; SNP distance 0.1012 (worse than random). |
| Scheper et al., "Ruling resistance out, and reading the blank: genome-based antimicrobial susceptibility prediction in clinical Pseudomonas aeruginosa isolates". medRxiv 10.64898/2026.09.10.26362730 (preprint) | READ-PARTIAL (10 passages) | Yes: three-state report (R / non-R / blank) | Not confirmed | No: probability-based | Residual-risk framing; exact VME definition not extracted | An "accepted threshold" is referenced; its numeric value and source were NOT extracted (open item) | Probability depends on local prevalence; model not transferable between centres. Unrefereed. |
| Lee, Barber, Willett, "Distribution-free inference with hierarchical data", arXiv:2306.06342 | READ-PARTIAL (passages) | Conformal method for grouped data, not an abstention policy | n/a | n/a | No (no AMR application) | n/a | General method; useful for group-aware calibration only. |
| Babajide et al., PredKlebAMR, Sci Rep 2026, doi:10.1038/s41598-026-74806-8 | ABSTRACT/page skim | No | No | No | Counts reported; small numbers | No | Internal stratified 80/20 split; external NCBI cohorts; no lineage holdout; optimises sensitivity. |
| Neupane, Neupane, Bhusal, Access Microbiology 2026, doi:10.1099/acmi.0.001345.v1 | ABSTRACT | No | No | No | Not seen in what was read | No | Geography confounded with collection period and study composition; recalibration studied. Slope 0.726 (Norway); ~1.003 within shared 2007-2012 window. |
| Yu, Wheeler, Barquist, PLoS Biol 2025, doi:10.1371/journal.pbio.3003539 | READ-PARTIAL | No | No | No | No | No | Biased-sampling confounding of ML AMR prediction; excluded drug-species with <1,000 genomes or a class >80%. |
| AMRvalid R package v1.0.0 (CRAN, 2026-11-25), doi:10.32614/CRAN.package.AMRvalid | Package description | Scores only; does not train or abstain | n/a | Reports performance by genomic distance to training data | Yes (CA/VME/ME, cluster bootstrap, TRIPOD+AI) | Not fixed by package | Evaluation tool; candidate for reuse in our metrics. |

## Consequences for the plan
1. The review's sentence "none reports distance-based abstention scored on VME under lineage holdout" is **not safe**: Anojulu & Puttagunta do exactly that in TB.
2. Anojulu's result is **evidence against H2** in TB (distance did not beat confidence). H2 must be an open, possibly-negative test in E. coli / K. pneumoniae, with the confidence rule as the strong baseline.
3. What remains unaddressed in what was read: E. coli / K. pneumoniae; a clinical-style error budget fixed before test evaluation; coverage-vs-VME reported with cluster-bootstrap CIs; geography vs lineage kept separate. Novelty wording: "not found in what I read", to be re-checked.
4. Proposed reframing (needs user approval, see DECISIONS D-003): primary question = does any abstention rule (confidence, distance, combined) bring VME within a pre-set budget at usable coverage under lineage holdout, in two Enterobacterales pairs; distance is one candidate rule, not the assumed winner.

## Open verification items
- Read Scheper et al. in full and extract the numeric "accepted threshold" and its source.
- Read Anojulu in full (remaining sections); confirm author names and whether a DOI/arXiv version exists.
- Read PredKlebAMR and Neupane in full text (only abstract-level so far).
