"""INSPECT ONLY: describe the AMR Portal phenotype data for each study pair. Downloads nothing to disk except small CSV summaries.

UNTESTED (written from the portal's published schema, https://www.ebi.ac.uk/amr/developers/). duckdb was not installable in the
authoring sandbox, so the first real run is yours in Colab. If a column name is wrong the error will say which; send it back.

Usage (Colab):  pip -q install duckdb pyyaml pandas pyarrow
                python scripts/01_inspect_amr_portal.py --release 2026-07
Local test:     python scripts/01_inspect_amr_portal.py --url path/to/phenotype.parquet --release local
Outputs:        results/tables/inspect_<release>_<pair>_<section>.csv  and  results/tables/inspect_<release>_summary.json
"""
import argparse, json, pathlib, re
import duckdb, pandas as pd, yaml

BASE = "https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases"
LABEL = ("CASE lower(resistance_phenotype) WHEN 'resistant' THEN 'R' WHEN 'susceptible' THEN 'S' "
         "WHEN 'intermediate' THEN 'I' WHEN 'non-susceptible' THEN 'NS' ELSE 'other_or_missing' END")
KEYCOLS = ["assembly_ID", "SRA_accession", "collection_year", "ISO_country_code", "country", "host",
           "isolation_source_category", "AMR_associated_publications", "ast_standard",
           "laboratory_typing_method", "measurement", "resistance_phenotype", "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST"]

def tag(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--url", default=None, help="override phenotype parquet path/URL (for local tests)")
    ap.add_argument("--config", default="configs/study.yaml")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--min_per_class", type=int, default=30, help="reporting threshold only; NOT a study decision")
    a = ap.parse_args()
    cfg = yaml.safe_load(open(a.config))
    url = a.url or f"{BASE}/{a.release}/phenotype.parquet"
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    pd.set_option("display.width", 200); pd.set_option("display.max_rows", 60)
    def Q(sql, params=None):
        return con.execute(sql, params or []).df()
    summary = {"release": a.release, "source": url, "pairs": {}}

    for p in cfg["pairs"]:
        sp, ab = p["species"], p["antibiotic"]
        pt = f"{tag(sp)}__{tag(ab)}"
        W = "species = ? AND lower(antibiotic_name) LIKE ?"
        P = [sp, f"%{ab.lower()}%"]
        print("\n" + "=" * 100 + f"\nPAIR: {sp} / {ab}\n" + "=" * 100)
        def save(name, df):
            df.to_csv(out / f"inspect_{a.release}_{pt}_{name}.csv", index=False)
            print(f"\n--- {name}"); print(df.to_string(index=False) if len(df) else "(empty)")
            return df

        # 0. which antibiotic_name strings matched (guards against silent name mismatches)
        names = save("antibiotic_name_variants", Q(
            f"SELECT antibiotic_name, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples FROM read_parquet('{url}') WHERE {W} GROUP BY 1 ORDER BY 2 DESC", P))
        if names.empty:
            summary["pairs"][pt] = {"error": "no rows matched species/antibiotic"}; continue

        # 1. totals
        tot = save("totals", Q(f"""SELECT count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples,
            count(DISTINCT CASE WHEN assembly_ID IS NOT NULL THEN BioSample_ID END) AS n_biosamples_with_assembly
            FROM read_parquet('{url}') WHERE {W}""", P))

        # 2. label x test standard (distinct biosamples)
        save("label_by_standard", Q(f"""SELECT {LABEL} AS label, coalesce(ast_standard,'(missing)') AS ast_standard,
            count(DISTINCT BioSample_ID) AS n_biosamples FROM read_parquet('{url}') WHERE {W} GROUP BY 1,2 ORDER BY 3 DESC""", P))
        lab = save("label_overall", Q(f"""SELECT {LABEL} AS label, count(DISTINCT BioSample_ID) AS n_biosamples
            FROM read_parquet('{url}') WHERE {W} GROUP BY 1 ORDER BY 2 DESC""", P))

        # 3. missingness of key columns (share of rows)
        sel = ", ".join([f"round(100.0*avg(CASE WHEN {c} IS NULL OR trim(CAST({c} AS VARCHAR))='' THEN 1 ELSE 0 END),1) AS pct_missing_{c}" for c in KEYCOLS])
        miss = Q(f"SELECT {sel} FROM read_parquet('{url}') WHERE {W}", P).T.reset_index()
        miss.columns = ["column", "pct_missing"]; save("missingness", miss)

        # 4. method, year, country, region, publication (batch) coverage
        save("lab_method", Q(f"""SELECT coalesce(laboratory_typing_method,'(missing)') AS method, count(DISTINCT BioSample_ID) AS n
            FROM read_parquet('{url}') WHERE {W} GROUP BY 1 ORDER BY 2 DESC""", P))
        save("by_year", Q(f"""SELECT collection_year, count(DISTINCT BioSample_ID) AS n,
            count(DISTINCT CASE WHEN {LABEL}='R' THEN BioSample_ID END) AS n_R, count(DISTINCT CASE WHEN {LABEL}='S' THEN BioSample_ID END) AS n_S
            FROM read_parquet('{url}') WHERE {W} GROUP BY 1 ORDER BY 1""", P))
        cty = save("by_country", Q(f"""SELECT coalesce(country,'(missing)') AS country, coalesce(geographical_region,'(missing)') AS region,
            count(DISTINCT BioSample_ID) AS n, count(DISTINCT CASE WHEN {LABEL}='R' THEN BioSample_ID END) AS n_R,
            count(DISTINCT CASE WHEN {LABEL}='S' THEN BioSample_ID END) AS n_S,
            round(100.0*count(DISTINCT CASE WHEN {LABEL}='R' THEN BioSample_ID END)/nullif(count(DISTINCT CASE WHEN {LABEL} IN ('R','S') THEN BioSample_ID END),0),1) AS pct_R
            FROM read_parquet('{url}') WHERE {W} GROUP BY 1,2 ORDER BY 3 DESC LIMIT 40""", P))
        save("by_publication_top", Q(f"""SELECT coalesce(AMR_associated_publications,'(missing)') AS publication, count(DISTINCT BioSample_ID) AS n,
            round(100.0*count(DISTINCT CASE WHEN {LABEL}='R' THEN BioSample_ID END)/nullif(count(DISTINCT CASE WHEN {LABEL} IN ('R','S') THEN BioSample_ID END),0),1) AS pct_R
            FROM read_parquet('{url}') WHERE {W} GROUP BY 1 ORDER BY 2 DESC LIMIT 20""", P))

        # 5. duplicate / conflicting labels per biosample
        save("label_conflicts", Q(f"""WITH x AS (SELECT BioSample_ID, count(*) AS n_rows, count(DISTINCT {LABEL}) AS n_labels
            FROM read_parquet('{url}') WHERE {W} AND {LABEL} IN ('R','S') GROUP BY 1)
            SELECT count(*) AS n_biosamples_with_RS_label, sum(CASE WHEN n_rows>1 THEN 1 ELSE 0 END) AS n_with_multiple_rows,
            sum(CASE WHEN n_labels>1 THEN 1 ELSE 0 END) AS n_with_conflicting_R_and_S FROM x""", P))

        # 6. usable subset (assembly present, R or S) and how many countries have both classes (reporting only)
        use = save("usable_summary", Q(f"""WITH u AS (SELECT DISTINCT BioSample_ID, assembly_ID, {LABEL} AS label, country
            FROM read_parquet('{url}') WHERE {W} AND assembly_ID IS NOT NULL AND {LABEL} IN ('R','S'))
            SELECT count(DISTINCT BioSample_ID) AS n_usable, count(DISTINCT CASE WHEN label='R' THEN BioSample_ID END) AS n_R,
            count(DISTINCT CASE WHEN label='S' THEN BioSample_ID END) AS n_S FROM u""", P))
        both = save("countries_with_both_classes", Q(f"""WITH u AS (SELECT DISTINCT BioSample_ID, {LABEL} AS label, country
            FROM read_parquet('{url}') WHERE {W} AND assembly_ID IS NOT NULL AND {LABEL} IN ('R','S') AND country IS NOT NULL)
            SELECT country, count(DISTINCT CASE WHEN label='R' THEN BioSample_ID END) AS n_R, count(DISTINCT CASE WHEN label='S' THEN BioSample_ID END) AS n_S
            FROM u GROUP BY 1 HAVING n_R >= {a.min_per_class} AND n_S >= {a.min_per_class} ORDER BY n_R+n_S DESC""", P))
        summary["pairs"][pt] = {"matched_names": names.to_dict("records"), "totals": tot.to_dict("records")[0],
                                "labels": lab.to_dict("records"), "usable": use.to_dict("records")[0],
                                "countries_with_both_classes_min%d" % a.min_per_class: both.to_dict("records")}
    (out / f"inspect_{a.release}_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print("\nWrote summaries to", out)

if __name__ == "__main__":
    main()
