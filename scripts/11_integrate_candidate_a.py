#!/usr/bin/env python3
"""Build the deterministic Candidate A integration table from committed artifacts.

Inspection/preparation only: no label is recoded or dropped, no deduplication, no QC
claim, no model. Refuses to write into a non-empty output directory.

Example (repository root):
  PYTHONPATH=src python scripts/11_integrate_candidate_a.py \
      --out results/integration_candidate_a
Optional external feature table (explicit key, never guessed):
  ... --gene-table /path/amr_merged_export.csv --gene-key-column <col> --gene-key-type assembly
"""

import argparse
import hashlib
import json
import platform
import subprocess
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maskedabstain import integration as I  # noqa: E402

GR = ROOT / "results" / "candidate_a_genome_readiness"
BATCH1 = ROOT / "results" / "candidate_a_retrieval" / "batch-01" / "accession_results.csv"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def git(*args):
    try:
        return subprocess.check_output(["git", *args], cwd=ROOT, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return None


def rel(path):
    """Repo-relative path when inside the repo; else the bare file name (no local paths)."""
    p = Path(path).resolve()
    try:
        return str(p.relative_to(ROOT))
    except ValueError:
        return p.name


def read(path):
    return pd.read_csv(path, dtype=str, keep_default_na=False)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", default=str(GR / "candidate_a_biosample_manifest.csv"))
    ap.add_argument("--all-rows", default=str(GR / "candidate_a_all_pair_rows.csv"))
    ap.add_argument("--unique-assemblies", default=str(GR / "candidate_a_unique_assemblies.csv"))
    ap.add_argument("--retrieval-results", action="append", default=None,
                    help="row-level accession_results.csv (repeatable); default: committed Batch 1")
    ap.add_argument("--gene-table", default=None)
    ap.add_argument("--gene-key-column", default=None)
    ap.add_argument("--gene-key-type", choices=["assembly", "biosample"], default=None)
    ap.add_argument("--out", required=True)
    args = ap.parse_args(argv)

    out = Path(args.out)
    if out.exists() and any(out.iterdir()):
        sys.exit(f"refusing to write into non-empty {out}")
    if args.gene_table and not (args.gene_key_column and args.gene_key_type):
        sys.exit("--gene-table requires --gene-key-column and --gene-key-type (no key guessing)")

    inputs = {"manifest": args.manifest, "all_rows": args.all_rows, "unique_assemblies": args.unique_assemblies}
    manifest, all_rows, ua = (read(args.manifest), read(args.all_rows), read(args.unique_assemblies))
    ret_paths = args.retrieval_results or ([str(BATCH1)] if BATCH1.exists() else [])
    ret = pd.concat([read(p) for p in ret_paths], ignore_index=True) if ret_paths else None
    for i, p in enumerate(ret_paths):
        inputs[f"retrieval_results_{i}"] = p

    integrated = I.build_integrated(manifest, all_rows, ua, ret)
    rederived = I.rederive_view_a(all_rows)
    audit = I.integration_audit(integrated, rederived, ua)

    if args.gene_table:
        genes = read(args.gene_table)
        integrated, gaudit = I.match_gene_table(integrated, genes, args.gene_key_column, args.gene_key_type)
        audit["gene_table"] = gaudit
        inputs["gene_table"] = args.gene_table
    else:
        audit["gene_table"] = "NOT_SUPPLIED (amr_merged_export.csv not found in repository or its history)"

    # hard consistency gates: stop instead of writing a questionable table
    problems = [k for k in ("reconciliation_only_in_manifest", "reconciliation_only_in_rederived",
                            "reconciliation_label_mismatches", "n_duplicate_assembly_accessions_among_listed",
                            "n_listed_not_in_unique_assembly_manifest",
                            "n_unique_assembly_manifest_not_in_integrated", "n_label_not_binary")
                if audit[k] != 0]
    if audit["n_unique_biosample_ids"] != audit["n_integrated_biosamples"]:
        problems.append("duplicate_biosample_ids")
    if problems:
        sys.exit(f"integration gate failed (nothing written): {problems}: {json.dumps(audit, indent=1)}")

    out.mkdir(parents=True, exist_ok=True)
    integrated.to_csv(out / "integrated_candidate_a.csv", index=False, lineterminator="\n")
    (out / "integration_audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
    manifest_out = {
        "script": "scripts/11_integrate_candidate_a.py",
        "script_sha256": sha256(Path(__file__)),
        "module_sha256": sha256(ROOT / "src" / "maskedabstain" / "integration.py"),
        "git_commit": git("rev-parse", "HEAD"),
        "git_dirty_tracked": bool(git("status", "--porcelain", "--untracked-files=no")),
        "python": platform.python_version(),
        "pandas": pd.__version__,
        "inputs": {k: {"path": rel(v), "sha256": sha256(Path(v))} for k, v in inputs.items()},
        "outputs": {n: sha256(out / n) for n in ("integrated_candidate_a.csv", "integration_audit.json")},
        "n_rows": int(len(integrated)),
    }
    (out / "integration_manifest.json").write_text(json.dumps(manifest_out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({k: audit[k] for k in audit if k not in ("measurement_type_by_label", "missing_by_field")}, indent=2))
    print("wrote", out)


if __name__ == "__main__":
    main()
