# Censored-MIC investigation execution log

## Current recovery attempt

- **Release requested:** AMR Portal release `2026-07`, path `phenotype.parquet`.
- **Expected official URL from the repository downloader:** `https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2026-07/phenotype.parquet`.
- **Date:** 2026-12-26 UTC. Command completed before verification timestamp `2026-12-26T19:23:12+00:00`; the exact command launch timestamp was not captured.
- **Repository state:** branch `investigation/censored-mic-evidence`, based on shallow commit `698b0cb`; worktree contains uncommitted investigation files.
- **Python:** 3.12.3 in the system interpreter; it lacks DuckDB. Analysis commands used a separate Python 3.12.3 environment with DuckDB, pandas, PyYAML, and pytest available. Environment-specific executable paths are omitted from this committed log.
- **Command executed from repository root:**

  ```bash
  PYTHONPATH=src <analysis-venv>/bin/python \
    scripts/01_inspect_amr_portal.py \
    --release 2026-07 \
    --download \
    --out <temporary-output-directory>
  ```

- **Downloader implementation checked:** `scripts/01_inspect_amr_portal.py` constructs the URL from the fixed `BASE` (`https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases`) and the requested release plus `phenotype.parquet`. It uses HTTPS, probes size with HEAD/ranged GET, streams/resumes to `data/raw/2026-07/phenotype.parquet`, checks known byte count when supplied and validates Parquet magic/footer before renaming the temporary file. `2026-07` was not substituted with another release.
- **Result:** failed before data transfer. Both HEAD and ranged GET failed to resolve `ftp.ebi.ac.uk` (`NameResolutionError`, `[Errno -5] No address associated with hostname`). The downloader retried five times, then raised `RuntimeError: download did not finish`. A separate `web_fetch` attempt to the same official URL failed with `WebFetchBlockedUrlError` citing the same DNS lookup failure.
- **Artifact check after failure:** `data/raw/2026-07/` exists but is empty; no `.part` file or downloaded dataset was produced. No report output directory or preflight CSV was produced by the failed run. At that point the reference metadata was historical only; the matching upload was verified subsequently (below).
- **Recovery search:** no `phenotype.parquet`, previous censored-MIC CSV/JSON files, or Colab notebook were found under the repository/workspace, `/content`, `/content/drive/MyDrive`, `/tmp`, `/mnt/data`, `/workspaces`, `/root`, `/mnt`, `/opt`, or `/var/tmp`. Git is shallow at `698b0cb`; `git lfs ls-files` and the local `.git/lfs` object search found no dataset objects. `git rev-list --objects --all` found no parquet or prior result files.
- **Historical output recovery:** previous counts in `docs/DATA_INSPECTION_LOG.md` and the handover were documented evidence; no historical execution log, Colab output directory, or result CSVs were recovered. The counts were independently recalculated from the checksum-matched upload below.

## Real-data analysis status

The original dataset was subsequently supplied as an external user upload named
`phenotype.parquet`; its environment-specific path is intentionally omitted.

- **File size:** 8,666,443 bytes.
- **SHA-256:** `ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`, an exact match to the historical reference.
- **Parquet validation:** DuckDB read succeeded; 1,714,486 rows, 34 columns. The schema matches the expected phenotype export, including `BioSample_ID`, `assembly_ID`, measurement operator/value/units, raw and updated phenotypes, AST standard/method, platform, database, year, and publication.
- **Handling:** used directly in place; not copied, rewritten, or changed. The official endpoint download failure remains recorded above, but does not affect the checksum-matched input analysis.

The first real-data pass ran at **2026-12-26T19:30:00Z–19:30:09Z** and wrote `results/tables_censored_mic_18fb9b1/`. An enhanced pass completed at **2026-12-26T19:32:54Z–19:33:09Z** into `results/tables_censored_mic_18fb9b1_verified/`. The earlier complete run finished **2026-12-26T19:37:38Z–19:38:08Z** in `results/tables_censored_mic_18fb9b1_final/`. A final audit run with explicit measurement-exclusion accounting completed **19:52:06Z–19:52:35Z** in `results/tables_censored_mic_18fb9b1_final_audit/`; the standards-compliant final output was generated **19:55:39Z–19:56:09Z** in `results/censored_mic_final_2026-12-26/`. Each run used a new output directory; no prior run was overwritten.

**Final enhanced command:**

```bash
PYTHONPATH=src <analysis-venv>/bin/python \
  scripts/02_inspect_censored_mic.py \
  --parquet <local-path-to-verified-phenotype.parquet> \
  --out results/censored_mic_final_2026-12-26
```

The manifest records the input filename, byte size, input SHA-256, source commit and branch, script SHA-256, portable CLI arguments, UTC execution time, Python 3.12.3, DuckDB 2.0.1, and pandas 3.1.2. `summary.json` records SHA-256 values for every CSV and SVG and uses standards-compliant JSON. The audited output contains 13 CSV files, 2 JSON files, and 2 SVG figures.

**Independent checks against the input using direct DuckDB queries:**

- Pair filter: 20,279 observations and 20,232 BioSamples; 20,185 have one row and 47 have exactly two.
- Four target categories: `<=0.5` 1,768 rows/BioSamples; exact 0.5 186; `<=1` 135; exact 1 460. Each category count equals its distinct BioSample count; all six pairwise BioSample overlaps are zero.
- The original all-unit operator aggregation reproduced the prior raw-to-updated figures: EUCAST all rows 10,359 compared / 2,356 disagree; exact 1,478 / 598; censored 8,881 / 1,758. CLSI all rows 8,605 / 612; exact 1,478 / 608; censored 7,127 / 4. Subsequent unit-scope review showed that those exact/censored operator subgroups include non-mg/L and missing-unit rows; they are historical all-unit results, not MIC-only comparisons.
- All four A–D eligibility, R/S, and assembly-listed totals agree with the reproduced tables and earlier feasibility figures.
- The first BioSample-level exact/censored view grouping reproduced historical all-unit view D counts: 1,903 censored-only resistant target-exposed BioSamples (1,865 assembly-listed), 1,220 exact-only resistant (866 listed), and 6,702 censored-only susceptible (5,964 listed). The corrected mg/L-only grouping is documented below.

The input's recorded reference hash establishes identity with the project's previously reported file bytes. It does not recover the missing historical Colab outputs or the Portal's internal phenotype-inference call. DNS access is still needed to independently re-download from EBI, but is no longer needed to run this checksum-verified dataset analysis.

## Final unit-scope correction and real-data rerun

During final diff review, the raw-versus-updated operator aggregation was
found to classify exact/censored signs without filtering `measurement_units`.
The historical all-unit figures above were therefore preserved but relabelled;
they are not MIC-only evidence. The script now reports a separate
`disagreement_by_mic_operator.csv` restricted to normalized `mg/L`, includes
comparable/disagreeing BioSample denominators, and groups view exposure using
mg/L measurements only. The ciprofloxacin-specific script no longer accepts
arbitrary species/antibiotic overrides, preventing these fixed MIC categories
from being applied to a different pair.

The corrected run completed at **2026-12-26T20:04:19.821005Z** and is stored
in `results/censored_mic_final_2026-12-26_mg_l_final/`. Its checksummed input
remains 8,666,443 bytes with SHA-256
`ee029e95d11985925ea31efecc18b0c1b7d02c06f01b177d8bf345454cd75d62`.
The corrected mg/L-only results are:

- EUCAST: all 10,005 compared / 2,294 disagree (22.93%); exact 1,131 / 537
  (47.48%); censored 8,874 / 1,757 (19.80%).
- CLSI: all 8,251 / 540 (6.54%); exact 1,131 / 537 (47.48%); censored
  7,120 / 3 (0.04%).
- For view D, the 1,903 censored-only resistant BioSamples with all labelled
  rows in the combined target intervals are unchanged. Mg/L-only grouping
  gives 784 exact-only resistant (755 listed), 6,698 censored-only susceptible
  (5,960 listed), and separately identifies BioSamples with no mg/L row.

The generated table records row and distinct BioSample denominators; no
disagreement is counted when either label is missing. This correction changes
the scope of the scientific comparison, not the four category definitions,
phenotype labels, pair/view candidacy, or D-010.

## Final audit and two-pair feasibility rerun

- `scripts/01_inspect_amr_portal.py` was rerun with the exact configured pair filters and `--release 2026-07` against the same checksum-matched external file. An initial attempt with system Python stopped before analysis because DuckDB was not installed there; the command succeeded in the analysis environment. Exact successful command (external source path redacted):

  ```bash
  PYTHONPATH=src <analysis-venv>/bin/python \
    scripts/01_inspect_amr_portal.py \
    --release 2026-07 \
    --parquet <local-path-to-verified-phenotype.parquet> \
    --config configs/study.yaml \
    --out results/stage2_pair_inspection_2026-07
  ```

- The successful two-pair run completed between 19:45:48 and 19:47:59 UTC; an exact start timestamp was not captured. All 57 generated files (54 CSV and 3 JSON) are preserved in `results/stage2_pair_inspection_2026-07/`. JSON manifests retain the input size/hash but omit the environment-specific local path.
- The initial final censored-MIC rerun completed at 19:56:09 UTC. Its measurement-exclusion table accounted for all 20,279 E. coli-ciprofloxacin rows outside the four target categories: 6,285 missing measurements; 82 missing units; 836 non-mg/L units; and 10,527 valid mg/L observations outside those categories. No malformed numeric MIC or unsupported/missing operator occurred in this real-data pair; synthetic tests cover those cases. The later unit-corrected rerun is documented separately above.
- `docs/STAGE_1_FINAL_AUDIT.md` and `docs/STAGE_2_FEASIBILITY_PREPARATION.md` distinguish reproduced data, historical provenance, plausible interpretation, and unresolved evidence.

## Validation performed

- Final full repository suite: **16 passed in 11.78s** using `PYTHONPATH=src` and Python 3.12.3, DuckDB 2.0.1, pandas 3.1.2, PyYAML 6.0.5, and pytest 9.2.0.
- The first final output had 13 CSVs. The corrected output contains 14 CSVs and two SVGs; their SHA-256 values are recorded in its `summary.json`. Independent source-size/hash/Parquet-shape checks, output hashes, SVG XML parsing, and strict JSON parsing were repeated after the correction.
- The two-pair output reports 20,279 E. coli-ciprofloxacin rows and 8,073 K. pneumoniae-meropenem rows; the K. pneumoniae view counts reproduce 2,608 / 1,248 / 6,010 / 5,737.
- Synthetic tests verify script logic; the checksum-matched real-data outputs were separately recalculated and verified. Synthetic tests are not represented as real-data validation.
- Integrated secret scanning and coordinated review/CodeQL validation tools were not available in this session. Local sensitive-pattern/path checks, Python compilation, and whitespace checks are recorded in the final handoff; they are not equivalent to those services.
- No dataset parquet was copied into or committed with the repository.
