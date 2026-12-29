# Colab runbook: Candidate A coursework pipeline

Everything is resumable. Large outputs go to Drive (`$D`), never to Git. Each step writes a NEW directory;
re-running a finished step is refused or skipped. Python 3.12 is fine (check with `!python --version`; do not reinstall it).

## 0. Setup
```python
from google.colab import drive
drive.mount("/content/drive")
```
```bash
%cd /content
!git clone --depth 1 --branch review/coursework-pipeline https://github.com/sumaiyaamin/maskedabstain-amr.git
%cd /content/maskedabstain-amr
!pip -q install pyarrow duckdb scikit-learn xgboost scipy matplotlib pyyaml pandas numpy joblib pytest requests
!PYTHONPATH=src python -m pytest -q tests --ignore=tests/test_candidate_a_genome_readiness.py   # expect all pass
```
```python
D = "/content/drive/MyDrive/maskedabstain-amr"
INT = "results/integration_candidate_a/integrated_candidate_a.csv"   # already in the repo; not rebuilt
```

## 1. Inspect existing genotype data (STEP 1; pick the fastest that works)
```bash
# portal genotype table (downloads once, resumable)
!python scripts/12_inspect_genotype_sources.py --integration $INT \
   --download-url https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2026-07/genotype.parquet \
   --dest $D/genotype_sources --out $D/genotype_inspection/portal_genotype
# your own export, if it is the file you meant (schema is inspected, not assumed)
!python scripts/12_inspect_genotype_sources.py --integration $INT --file <path>/amr_merged_export.csv \
   --out $D/genotype_inspection/amr_merged_export
```
Use the table only if `candidate_key_coverage` is close to 1 AND `has_gyr_par_point_mutations` is true
(ciprofloxacin resistance is driven by gyrA/parC mutations; gene-only tables will perform poorly).
The script prints the exact next command.

## 2a. Features from a table (fast route)
```bash
!python scripts/13_build_feature_matrix.py from-table --genotype <file> --key-column <col> --key-type assembly \
   --feature-column <symbol col> [--filter <type col>=AMR,POINT] --integration $INT --out $D/features/run-01
```
## 2b. Otherwise AMRFinderPlus on the 4,093 FASTAs (fallback; roughly hours, resumable)
```bash
!mamba create -y -n amrfp -c conda-forge -c bioconda ncbi-amrfinderplus && mamba run -n amrfp amrfinder -u
!mamba run -n amrfp python scripts/14_run_amrfinder.py --integration $INT --fasta-root $D/candidate_a_fastas \
   --out $D/amrfinder/run-01 --threads 4 --limit 3          # smoke test first, then rerun without --limit
!python scripts/13_build_feature_matrix.py from-amrfinder --tsv-dir $D/amrfinder/run-01 --types AMR POINT \
   --integration $INT --out $D/features/run-01
```
## 3. Baseline results first (random stratified split, no lineage needed)
```bash
!python scripts/16_run_experiments.py --integration $INT --features $D/features/run-01/features.npz \
   --out $D/experiments/baseline-01
```
## 4. Lineage (Mash) and the full run
```bash
!mamba create -y -n mash -c conda-forge -c bioconda mash
!mamba run -n mash python scripts/15_mash_lineage.py --integration $INT --fasta-root $D/candidate_a_fastas \
   --out $D/lineage/run-01 --threads 4
!python scripts/16_run_experiments.py --integration $INT --features $D/features/run-01/features.npz \
   --mash $D/lineage/run-01/mash_lineage.npz --out $D/experiments/full-01
```
Outputs per `variant/mode` (`primary|no_missing_mic` x `lineage|random`): `tables/` (model_comparison, risk_coverage,
val_tuned_operating_points, bootstrap CIs, feature importance, confusion matrices, sanity), `figures/`, `models/`,
`predictions/test_predictions.csv`; plus `split_assignments.csv`, `final_comparison_all.csv`,
`reproducibility_manifest.json`. Paste back `final_comparison_all.csv` and the manifest.
