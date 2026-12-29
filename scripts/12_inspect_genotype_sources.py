#!/usr/bin/env python3
"""STEP 1: is usable AMR genotype data already available for Candidate A? (inspection only)

Reads a genotype parquet/CSV (portal `genotype.parquet`, `phenotype_genotype_merged.parquet`, or your
`amr_merged_export.csv`; they are NOT assumed equivalent), prints schema, keys, symbol columns and the
coverage of the 4,093 Candidate A assemblies / BioSamples, and whether gyrA/parC point mutations exist
(essential for ciprofloxacin). Optionally downloads a portal file first (resumable).

  python scripts/12_inspect_genotype_sources.py --integration results/integration_candidate_a/integrated_candidate_a.csv \
      --download-url https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/2026-07/genotype.parquet \
      --dest /content/drive/MyDrive/maskedabstain-amr/genotype_sources --out results/genotype_inspection_genotype_parquet
  python scripts/12_inspect_genotype_sources.py --integration ... --file /path/amr_merged_export.csv --out ...
"""
import argparse, json, sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maskedabstain import genotype_inspect as G  # noqa: E402


def download(url, dest_dir):
    import requests
    dest_dir.mkdir(parents=True, exist_ok=True)
    path = dest_dir / url.rsplit("/", 1)[1]
    head = requests.head(url, allow_redirects=True, timeout=60)
    total = int(head.headers.get("Content-Length", 0))
    print(f"remote size: {total:,} bytes")
    if path.exists() and total and path.stat().st_size == total:
        print("already downloaded:", path)
        return path
    part = path.with_suffix(path.suffix + ".part")
    have = part.stat().st_size if part.exists() else 0
    hdr = {"Range": f"bytes={have}-"} if have else {}
    with requests.get(url, headers=hdr, stream=True, timeout=120) as r:
        r.raise_for_status()
        with open(part, "ab" if have else "wb") as f:
            for chunk in r.iter_content(1 << 22):
                f.write(chunk)
    if total and part.stat().st_size != total:
        sys.exit(f"incomplete download ({part.stat().st_size} of {total}); rerun to resume")
    part.rename(path)
    return path


def chunks(path):
    path = str(path)
    if path.endswith(".parquet"):
        import pyarrow.parquet as pq
        pf = pq.ParquetFile(path)
        yield pf.schema_arrow.names, None
        for b in pf.iter_batches(batch_size=500_000):
            yield None, b.to_pandas()
    else:
        first = True
        for df in pd.read_csv(path, dtype=str, chunksize=500_000, low_memory=False):
            if first:
                yield list(df.columns), None
                first = False
            yield None, df


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--integration", required=True)
    ap.add_argument("--file")
    ap.add_argument("--download-url")
    ap.add_argument("--dest")
    ap.add_argument("--key-column")
    ap.add_argument("--symbol-column")
    ap.add_argument("--type-column")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    path = Path(a.file) if a.file else download(a.download_url, Path(a.dest))
    integ = pd.read_csv(a.integration, dtype=str, keep_default_na=False)
    integ = integ[integ.assembly_listed == "True"]
    it = chunks(path)
    cols, _ = next(it)
    det = G.detect_columns(cols)
    print("columns:", cols)
    print("detected:", json.dumps(det, indent=1))
    key = a.key_column or (det["key_candidates"][0] if det["key_candidates"] else None)
    sym = a.symbol_column or (det["symbol_candidates"][0] if det["symbol_candidates"] else None)
    if not key or not sym:
        sys.exit("could not detect key/symbol columns; pass --key-column / --symbol-column")
    cand = set(integ.assembly_accession) if "assembly" in key.lower() else set(integ.BioSample_ID)
    acc = G.Accumulator(key, sym, cand, a.type_column)
    for _, df in it:
        acc.update(df)
    res = {"file": path.name, "columns": cols, "detected": det, **acc.result()}
    out = Path(a.out)
    if out.exists() and any(out.iterdir()):
        sys.exit(f"refusing to write into non-empty {out}")
    out.mkdir(parents=True, exist_ok=True)
    (out / "genotype_inspection.json").write_text(json.dumps(res, indent=1, default=str))
    print(json.dumps({k: v for k, v in res.items() if k not in ("columns", "top_symbols")}, indent=1, default=str))
    print("top symbols:", res["top_symbols"][:15])
    print("\nSUGGESTED NEXT STEP (if coverage ~1 and point mutations present):\n"
          f"python scripts/13_build_feature_matrix.py from-table --genotype {path} --key-column {key} "
          f"--key-type {'assembly' if 'assembly' in key.lower() else 'biosample'} --feature-column {sym} "
          "--integration <integration.csv> --out <features_dir>")


if __name__ == "__main__":
    main()
