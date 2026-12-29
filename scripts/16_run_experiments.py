#!/usr/bin/env python3
"""Run the coursework experiment (resumable). Reads the Candidate A integration table, a feature matrix
(npz from scripts/13) and optionally Mash outputs (npz from scripts/15). Writes ONLY into --out.

  python scripts/16_run_experiments.py --integration results/integration_candidate_a/integrated_candidate_a.csv \
     --features $DRIVE/features/features.npz [--mash $DRIVE/lineage/mash_lineage.npz] --out $DRIVE/experiments/run-01
Re-running with the same --out resumes (finished models are reloaded); a different config hash is refused.
"""
import argparse, hashlib, json, platform, subprocess, sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maskedabstain import features as F, modeling as M, pipeline as P, splits as S  # noqa: E402


def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def git(*a):
    try:
        return subprocess.check_output(["git", *a], cwd=ROOT, text=True, stderr=subprocess.DEVNULL).strip()
    except Exception:
        return None


def prepare(integration, feats, mash, cfg):
    df = pd.read_csv(integration, dtype=str, keep_default_na=False)
    df = df[(df.assembly_listed == "True") & (df.y_resistant_view_A != "")].copy()
    df["y"] = df.y_resistant_view_A.astype(float).astype(int)
    X, ids, names = F.load_matrix(feats)
    pos = {b: i for i, b in enumerate(ids)}
    keep = df.BioSample_ID.isin(pos)
    audit = {"integration_assembly_listed": int(len(df)), "with_features": int(keep.sum())}
    df = df[keep].sort_values("BioSample_ID").reset_index(drop=True)
    X = X[[pos[b] for b in df.BioSample_ID]]
    D = None
    if mash:
        z = np.load(mash, allow_pickle=False)
        acc_pos = {a: i for i, a in enumerate(z["names"])}
        ok = df.assembly_accession.isin(acc_pos)
        audit["with_mash"] = int(ok.sum())
        if not ok.all():
            raise SystemExit(f"{(~ok).sum()} modelling genomes missing from the Mash matrix")
        sel = [acc_pos[a] for a in df.assembly_accession]
        D = z["D"][np.ix_(sel, sel)]
        df["lineage_cluster"] = z["labels"][sel]
    return df, X, names, D, audit


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--integration", required=True)
    ap.add_argument("--features", required=True)
    ap.add_argument("--mash", default=None)
    ap.add_argument("--config", default=str(ROOT / "configs" / "experiment_candidate_a.yaml"))
    ap.add_argument("--out", required=True)
    ap.add_argument("--bootstrap-reps", type=int, default=None)
    a = ap.parse_args(argv)
    cfg = yaml.safe_load(open(a.config))
    if a.bootstrap_reps is not None:
        cfg["bootstrap_reps"] = a.bootstrap_reps
    out = Path(a.out)
    chash = hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest()
    hp = out / "config_hash.txt"
    if hp.exists() and hp.read_text().strip() != chash:
        sys.exit("config hash differs from the existing run in --out; use a new --out directory")
    out.mkdir(parents=True, exist_ok=True)
    hp.write_text(chash + "\n")
    (out / "config_used.json").write_text(json.dumps(cfg, indent=1))

    df, X, names, D, audit = prepare(a.integration, a.features, a.mash, cfg)
    y, ids = df.y.values, df.BioSample_ID.values
    print(f"modelling units: {len(df)} (R={y.sum()}, S={(1 - y).sum()}); features: {len(names)}")

    # groups: lineage cluster (if any) merged with shared isolate strings (leakage guard)
    iso = [s if (n > 1 and s not in ("", "(missing)")) else "" for s, n in zip(df.isolate, df.isolate_string_n_biosamples.astype(int))]
    base = df.lineage_cluster.values if "lineage_cluster" in df else np.arange(len(df))
    groups = S.merge_groups_by_key(base, iso) if cfg["split"]["merge_shared_isolate_strings"] else base
    modes = {}
    if D is not None:
        modes["lineage"] = S.grouped_split(y, groups, cfg["split"]["fractions"], cfg["seed"])
    modes["random"] = S.stratified_split(y, cfg["split"]["fractions"], cfg["seed"])
    sp = pd.DataFrame({"BioSample_ID": ids, "assembly_accession": df.assembly_accession, "y": y, "group": groups})
    for m, s in modes.items():
        sp[f"split_{m}"] = s
    sp.to_csv(out / "split_assignments.csv", index=False)
    leak = {m: S.leakage_report(s, groups) for m, s in modes.items()}
    print("leakage:", json.dumps(leak))
    if "lineage" in leak and leak["lineage"]["n_groups_in_multiple_splits"]:
        raise SystemExit("lineage split leaks groups across splits")

    summaries = {}
    variants = {"primary": np.ones(len(df), bool)}
    if cfg["sensitivity"]["no_missing_mic"]:
        variants["no_missing_mic"] = (df.measurement_type != "no_measurement").values
    for vname, mask in variants.items():
        for m, s in modes.items():
            i = np.where(mask)[0]
            res = P.run_mode(f"{vname}/{m}", ids[i], y[i], X[i], names, s[i], groups[i],
                             D[np.ix_(i, i)] if D is not None else None,
                             cfg, out / vname / m)
            summaries[f"{vname}/{m}"] = {"final_model": res["final_model"], "sanity": res["sanity"]}
    allcmp = pd.concat([pd.read_csv(p) for p in sorted(out.glob("*/*/tables/model_comparison.csv"))])
    allcmp.to_csv(out / "final_comparison_all.csv", index=False)
    manifest = {"git_commit": git("rev-parse", "HEAD"), "git_dirty_tracked": bool(git("status", "--porcelain", "--untracked-files=no")),
                "python": platform.python_version(), "config_sha256": chash, "gb_backend": M.gb_backend(),
                "inputs": {k: sha(v) for k, v in (("integration", a.integration), ("features", a.features)) if v},
                "mash": sha(a.mash) if a.mash else None, "prep_audit": audit, "leakage": leak, "summaries": summaries,
                "versions": {m: __import__(m).__version__ for m in ("numpy", "pandas", "sklearn", "scipy")}}
    (out / "reproducibility_manifest.json").write_text(json.dumps(manifest, indent=1, default=str))
    print(allcmp[allcmp.probabilities == "cal"][["mode", "model", "test_auroc", "test_average_precision", "test_brier", "test_vme"]].to_string(index=False))
    print("COMPLETE:", out)


if __name__ == "__main__":
    main()
