#!/usr/bin/env python3
"""Mash distances and label-free lineage clusters for the Candidate A genomes (resumable; no QC).

Colab setup:  !mamba create -y -n mash -c conda-forge -c bioconda mash
Run:  !mamba run -n mash python scripts/15_mash_lineage.py --integration <csv> --fasta-root $DRIVE/candidate_a_fastas \
        --out $DRIVE/lineage/run-01 --threads 4
Writes mash_lineage.npz (names=accessions, D=full distance matrix, labels=cluster id) and lineage_diagnostics.json.
The cluster threshold comes only from the distance distribution (maskedabstain.lineage.choose_threshold).
"""
import argparse, json, subprocess, sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from maskedabstain import lineage as L  # noqa: E402


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--integration", required=True)
    ap.add_argument("--fasta-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--mash-bin", default="mash")
    ap.add_argument("-k", type=int, default=21)
    ap.add_argument("-s", type=int, default=10000)
    a = ap.parse_args(argv)
    df = pd.read_csv(a.integration, dtype=str, keep_default_na=False)
    accs = sorted(df[(df.assembly_listed == "True") & (df.y_resistant_view_A != "")].assembly_accession)
    files = {p.name[: -len(".fasta.gz")]: p for p in Path(a.fasta_root).rglob("*.fasta.gz")}
    missing = [x for x in accs if x not in files]
    if missing:
        sys.exit(f"{len(missing)} FASTAs not found under --fasta-root (first: {missing[:3]})")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    lst = out / "fasta_list.txt"
    lst.write_text("\n".join(str(files[x]) for x in accs) + "\n")
    msh, tri = out / "sketch.msh", out / "triangle.txt"
    if not msh.exists():
        subprocess.run([a.mash_bin, "sketch", "-p", str(a.threads), "-k", str(a.k), "-s", str(a.s), "-l", str(lst), "-o", str(out / "sketch")], check=True)
    if not tri.exists():
        with open(str(tri) + ".part", "w") as f:
            subprocess.run([a.mash_bin, "triangle", "-p", str(a.threads), str(msh)], check=True, stdout=f)
        Path(str(tri) + ".part").rename(tri)
    names, D = L.read_mash_triangle(tri)
    names = [Path(n).name[: -len(".fasta.gz")] for n in names]
    if sorted(names) != accs:
        sys.exit("accession set in the Mash matrix differs from the integration table")
    t, lab, diag = L.choose_threshold(D)
    np.savez_compressed(out / "mash_lineage.npz", names=np.array(names), D=D, labels=lab)
    diag.update({"n_genomes": len(names), "mash_k": a.k, "mash_s": a.s})
    (out / "lineage_diagnostics.json").write_text(json.dumps(diag, indent=1))
    print(json.dumps(diag, indent=1))


if __name__ == "__main__":
    main()
