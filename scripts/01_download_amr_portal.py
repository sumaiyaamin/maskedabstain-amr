"""Download AMR Portal parquet views (EMBL-EBI) for the two study pairs.

UNTESTED: written from the portal's developer docs (https://www.ebi.ac.uk/amr/developers/).
Run in Colab first with --inspect to see real counts before anything else.
"""
import argparse, json, pathlib, duckdb, yaml

BASE = "https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases"

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True, help="e.g. 2026-07")
    ap.add_argument("--config", default="configs/study.yaml")
    ap.add_argument("--out", default="data/raw")
    ap.add_argument("--inspect", action="store_true", help="only print counts, download nothing")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))
    url = f"{BASE}/{a.release}/phenotype_genotype_merged.parquet"
    con = duckdb.connect()
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    report = {"release": a.release, "source": url, "pairs": {}}
    for p in cfg["pairs"]:
        sp, ab = p["species"], p["antibiotic"]
        q = f"""SELECT resistance_phenotype AS y, ast_standard, count(DISTINCT BioSample_ID) AS n
                FROM read_parquet('{url}')
                WHERE species = ? AND lower(antibiotic_name) = ?
                GROUP BY 1, 2 ORDER BY n DESC"""
        rows = con.execute(q, [sp, ab]).fetchall()
        report["pairs"][f"{sp}|{ab}"] = [dict(y=r[0], ast_standard=r[1], n=r[2]) for r in rows]
        print(sp, ab); [print("  ", r) for r in rows]
        if not a.inspect:
            f = out / f"{sp.split()[0][0]}{sp.split()[1]}_{ab}_{a.release}.parquet"
            con.execute(f"""COPY (SELECT * FROM read_parquet('{url}')
                            WHERE species = ? AND lower(antibiotic_name) = ?) TO '{f}' (FORMAT parquet)""", [sp, ab])
    (out / f"download_report_{a.release}.json").write_text(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()
