#!/usr/bin/env python3
"""STEP 2: build the presence/absence feature matrix for the Candidate A modelling units.

  from-table      long genotype table (parquet/CSV) with an explicit key and feature column
  from-amrfinder  directory of per-assembly AMRFinderPlus TSVs (<accession>.tsv from script 14)

Units = integration rows with an assembly accession and a binary label. No label is read here.
Writes features.npz (+ features_audit.json) into a NEW --out directory.
"""
import argparse, json, sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maskedabstain import features as F  # noqa: E402


def units(integration):
    df = pd.read_csv(integration, dtype=str, keep_default_na=False)
    df = df[(df.assembly_listed == "True") & (df.y_resistant_view_A != "")]
    return df.sort_values("BioSample_ID").reset_index(drop=True)


def read_long(path, key_col, feat_col, keys, filters):
    path = str(path)
    cols = [key_col, feat_col] + [c for c, _ in filters]
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        parts = [b.to_pandas() for b in pq.ParquetFile(path).iter_batches(batch_size=500_000, columns=cols)]
    else:
        parts = list(pd.read_csv(path, dtype=str, usecols=cols, chunksize=500_000, low_memory=False))
    out = []
    for df in parts:
        df = df[df[key_col].astype(str).str.strip().isin(keys)]
        for c, v in filters:
            df = df[df[c].astype(str).isin(v)]
        out.append(df[[key_col, feat_col]])
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame(columns=[key_col, feat_col])


def finish(u, X, names, audit, out, gate, allow_low):
    cov = audit["n_entities_with_rows"] / max(audit["n_entities"], 1)
    audit["entity_coverage"] = cov
    out = Path(out)
    if out.exists() and any(out.iterdir()):
        sys.exit(f"refusing to write into non-empty {out}")
    if cov < gate and not allow_low:
        sys.exit(f"coverage {cov:.3f} < {gate}: genomes without any rows cannot be told apart from missing annotation. "
                 "Nothing written. Use --allow-low-coverage only after inspecting why.")
    out.mkdir(parents=True, exist_ok=True)
    F.save_matrix(out / "features.npz", X, u.BioSample_ID.tolist(), names)
    audit["n_positive_features_per_entity_median"] = float(pd.Series(X.sum(axis=1)).median())
    (out / "features_audit.json").write_text(json.dumps(audit, indent=1))
    print(json.dumps(audit, indent=1))
    print("wrote", out / "features.npz")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("from-table")
    t.add_argument("--genotype", required=True)
    t.add_argument("--key-column", required=True)
    t.add_argument("--key-type", choices=["assembly", "biosample"], required=True)
    t.add_argument("--feature-column", required=True)
    t.add_argument("--filter", action="append", default=[], help="COL=v1,v2 keep rows whose COL is in the list")
    m = sub.add_parser("from-amrfinder")
    m.add_argument("--tsv-dir", required=True)
    m.add_argument("--types", nargs="*", default=None, help="e.g. AMR (default: all rows)")
    for p in (t, m):
        p.add_argument("--integration", required=True)
        p.add_argument("--out", required=True)
        p.add_argument("--min-coverage", type=float, default=0.9)
        p.add_argument("--allow-low-coverage", action="store_true")
    a = ap.parse_args(argv)
    u = units(a.integration)
    if a.cmd == "from-table":
        filters = [(f.split("=", 1)[0], f.split("=", 1)[1].split(",")) for f in a.filter]
        ent_col = "assembly_accession" if a.key_type == "assembly" else "BioSample_ID"
        long = read_long(a.genotype, a.key_column, a.feature_column, set(u[ent_col]), filters)
        X, names, audit = F.build_matrix(u, long, ent_col, a.key_column, a.feature_column)
        audit["source"] = Path(a.genotype).name
    else:
        rows, missing = [], []
        for acc in u.assembly_accession:
            p = Path(a.tsv_dir) / f"{acc}.tsv"
            if not p.exists():
                missing.append(acc)
                continue
            rows += [(acc, s) for s in F.parse_amrfinder_tsv(p, a.types)]
        long = pd.DataFrame(rows, columns=["acc", "feat"])
        # a genome whose TSV exists but is empty is a real "no hits" genome: keep it in coverage
        have = {acc for acc in u.assembly_accession if (Path(a.tsv_dir) / f"{acc}.tsv").exists()}
        X, names, audit = F.build_matrix(u, long, "assembly_accession", "acc", "feat")
        audit["n_entities_with_rows"] = len(have)
        audit["no_rows_in_table"] = len(u) - len(have)
        audit["tsv_missing"] = len(missing)
        audit["source"] = "amrfinder_tsv_dir"
    finish(u, X, names, audit, a.out, a.min_coverage, a.allow_low_coverage)


if __name__ == "__main__":
    main()
