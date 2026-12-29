#!/usr/bin/env python3
"""FALLBACK route: run AMRFinderPlus on the Candidate A FASTAs (resumable; no QC).

Colab setup (once):
  !curl -L https://micro.mamba.pm/api/micromamba/linux-64/latest | tar -xj bin/micromamba   (or use mamba)
  !mamba create -y -n amrfp -c conda-forge -c bioconda ncbi-amrfinderplus
  !mamba run -n amrfp amrfinder -u          # download/update the database
Run:
  !mamba run -n amrfp python scripts/14_run_amrfinder.py --integration <csv> --fasta-root $DRIVE/candidate_a_fastas \
      --out $DRIVE/amrfinder/run-01 --threads 4 [--limit 3]
`--organism Escherichia` enables point-mutation detection (gyrA/parC), essential for ciprofloxacin.
Existing <accession>.tsv files are skipped, so a disconnected session just resumes.
"""
import argparse, csv, gzip, shutil, subprocess, sys, tempfile, time
from pathlib import Path

import pandas as pd


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--integration", required=True)
    ap.add_argument("--fasta-root", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--organism", default="Escherichia")
    ap.add_argument("--amrfinder-bin", default="amrfinder")
    ap.add_argument("--limit", type=int, default=None)
    a = ap.parse_args(argv)
    df = pd.read_csv(a.integration, dtype=str, keep_default_na=False)
    accs = sorted(df[(df.assembly_listed == "True") & (df.y_resistant_view_A != "")].assembly_accession)
    files = {p.name[: -len(".fasta.gz")]: p for p in Path(a.fasta_root).rglob("*.fasta.gz")}
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    ver = subprocess.run([a.amrfinder_bin, "--version"], capture_output=True, text=True).stdout.strip()
    dbv = subprocess.run([a.amrfinder_bin, "--database_version"], capture_output=True, text=True)
    (out / "amrfinder_versions.txt").write_text(f"{ver}\n{dbv.stdout}{dbv.stderr}")
    log = out / "run_log.csv"
    new = not log.exists()
    done = failed = 0
    with open(log, "a", newline="") as lf:
        w = csv.writer(lf)
        if new:
            w.writerow(["accession", "status", "seconds", "detail"])
        todo = [x for x in accs if not (out / f"{x}.tsv").exists()]
        if a.limit:
            todo = todo[: a.limit]
        print(f"{len(accs)} genomes, {len(accs) - len([x for x in accs if not (out / f'{x}.tsv').exists()])} already done, running {len(todo)}")
        for acc in todo:
            t0 = time.time()
            if acc not in files:
                w.writerow([acc, "fasta_missing", 0, ""]); lf.flush(); failed += 1
                continue
            with tempfile.TemporaryDirectory() as td:
                fna = Path(td) / f"{acc}.fna"
                with gzip.open(files[acc], "rb") as src, open(fna, "wb") as dst:
                    shutil.copyfileobj(src, dst)
                part = out / f"{acc}.tsv.part"
                r = subprocess.run([a.amrfinder_bin, "-n", str(fna), "--organism", a.organism, "--threads", str(a.threads),
                                    "-o", str(part)], capture_output=True, text=True)
            if r.returncode == 0 and part.exists():
                part.rename(out / f"{acc}.tsv")
                w.writerow([acc, "ok", round(time.time() - t0, 1), ""]); done += 1
            else:
                part.unlink(missing_ok=True)
                w.writerow([acc, "amrfinder_failed", round(time.time() - t0, 1), (r.stderr or "")[-300:].replace("\n", " ")]); failed += 1
            lf.flush()
    print(f"ok={done} failed={failed}; rerun to resume/retry failures")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
