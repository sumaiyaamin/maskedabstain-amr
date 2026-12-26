"""INSPECT ONLY (no label change, no recoding, no deduplication, no filtering of study data, no modelling).

Question (user-approved 2026-12-25): why does Updated_phenotype_EUCAST disagree with resistance_phenotype for E. coli-ciprofloxacin rows with
censored MICs such as '<= 0.5 mg/L' and '<= 1 mg/L'?  This script only DESCRIBES the portal rows; every table is a count or a row extract.
Same exact pair filter as 01_inspect_amr_portal.py (trimmed, case-insensitive equality on species and antibiotic_name).

Sections written to --out as censored_mic_<section>.csv (and printed):
  schema_columns            all parquet columns, flagged when the name suggests breakpoint/guideline/version/edition information
  sign_inventory            exact stored measurement_sign strings with the operator class used below (exact / capped_le / capped_lt / capped_ge / capped_gt / no_sign / other)
  operator_value_matrix     per (operator class, numeric MIC, mg/L): rows and the distribution of Updated_EUCAST, Updated_CLSI and resistance_phenotype
                            (compare exact '=' rows with capped rows of the same value to see whether capped values behave as exact numbers)
  rows_le05_le1             row-level extract: every '<=' 0.5 / '<=' 1 mg/L row of the pair with identifiers, raw measurement, phenotypes, year, publication, metadata
                            and eucast_disagrees (1/0, NULL when either value is missing)
  eucast_disagreement_concentration   where EUCAST-updated vs raw disagreements sit (year x publication x database x platform x standard x method)
  censoring_effect_overall / censoring_effect_by_standard_method   disagreement rates with all rows, exact-only, censored-only, '<=0.5/<=1'-only, and all rows excluding '<=0.5/<=1'
  view_biosamples_by_measurement_type   views C and D (Updated labels): BioSamples by label, whether their labelled rows are exact/censored, and whether ALL labelled rows
                            are '<=0.5/<=1' rows (exposure only: nothing is removed or relabelled)
Normalization for comparison: lower(trim()); NULL/empty are missing. Original strings are shown where useful.
"""
import argparse, pathlib, sys


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parquet", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--species", default="Escherichia coli")
    ap.add_argument("--antibiotic", default="ciprofloxacin")
    a = ap.parse_args()
    import duckdb
    src = str(pathlib.Path(a.parquet).resolve()).replace("'", "''")
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect(); T = f"read_parquet('{src}')"
    Q = lambda sql: con.execute(sql).df()
    esc = lambda s: s.replace("'", "''")
    ORIG = lambda c: f"coalesce(CAST({c} AS VARCHAR),'<NULL>')"
    NORM = lambda c: (f"(CASE WHEN {c} IS NULL THEN '(NULL)' WHEN trim(CAST({c} AS VARCHAR)) = '' THEN '(empty)' ELSE lower(trim(CAST({c} AS VARCHAR))) END)")
    MISSING = lambda n: f"{n} IN ('(NULL)','(empty)')"
    HASA = "(assembly_ID IS NOT NULL AND trim(assembly_ID) <> '')"
    W = f"lower(trim(species)) = lower(trim('{esc(a.species)}')) AND lower(trim(antibiotic_name)) = lower(trim('{esc(a.antibiotic)}'))"
    R_, EU_, CL_ = "resistance_phenotype", "Updated_phenotype_EUCAST", "Updated_phenotype_CLSI"
    tag = "censored_mic"
    def save(name, df):
        df.to_csv(out / f"{tag}_{name}.csv", index=False)
        print(f"\n--- {name} ({len(df)} rows)"); print(df.to_string(index=False) if len(df) else "(empty)")
        return df
    print(f"PAIR: {a.species} / {a.antibiotic}  (exact filter)  parquet={a.parquet}")
    BASE = f"""base AS (SELECT *, lower(trim(measurement_sign)) AS sg, TRY_CAST(measurement AS DOUBLE) AS mnum, lower(trim(measurement_units)) AS mu,
        CASE WHEN measurement_sign IS NULL OR trim(measurement_sign) = '' THEN 'no_sign' WHEN lower(trim(measurement_sign)) IN ('=','==') THEN 'exact'
             WHEN lower(trim(measurement_sign)) = '<=' THEN 'capped_le' WHEN lower(trim(measurement_sign)) = '<' THEN 'capped_lt'
             WHEN lower(trim(measurement_sign)) = '>=' THEN 'capped_ge' WHEN lower(trim(measurement_sign)) = '>' THEN 'capped_gt' ELSE 'other' END AS op_class,
        CASE WHEN lower(trim(measurement_sign)) = '<=' AND lower(trim(measurement_units)) = 'mg/l' AND TRY_CAST(measurement AS DOUBLE) IN (0.5, 1.0) THEN 1 ELSE 0 END AS is_le05_le1
        FROM {T} WHERE {W})"""
    WB = "WITH " + BASE

    cols = Q(f"DESCRIBE SELECT * FROM {T}")
    cols["name_suggests_breakpoint_info"] = cols["column_name"].str.lower().str.contains("break|guideline|version|edition|ecoff|standard")
    save("schema_columns", cols[["column_name", "column_type", "name_suggests_breakpoint_info"]])

    save("sign_inventory", Q(f"""{WB} SELECT {ORIG('measurement_sign')} AS sign_original, op_class, {ORIG('measurement_units')} AS units_original, count(*) AS n_rows
        FROM base GROUP BY 1,2,3 ORDER BY 4 DESC"""))

    lab = lambda fld, v: f"sum(CASE WHEN {NORM(fld)} = '{v}' THEN 1 ELSE 0 END)"
    labs = lambda fld, p: ", ".join([f"{lab(fld, v)} AS {p}_{k}" for v, k in [("susceptible", "S"), ("intermediate", "I"), ("resistant", "R")]] +
                                    [f"sum(CASE WHEN {MISSING(NORM(fld))} THEN 1 ELSE 0 END) AS {p}_missing"])
    save("operator_value_matrix", Q(f"""{WB} SELECT op_class, mnum AS mic_numeric, count(*) AS n_rows, {labs(EU_, 'updated_eucast')}, {labs(CL_, 'updated_clsi')}, {labs(R_, 'raw')}
        FROM base WHERE mu = 'mg/l' GROUP BY 1,2 ORDER BY 2,1"""))

    dis = lambda fld: f"CASE WHEN {MISSING(NORM(fld))} OR {MISSING(NORM(R_))} THEN NULL WHEN {NORM(fld)} <> {NORM(R_)} THEN 1 ELSE 0 END"
    save("rows_le05_le1", Q(f"""{WB} SELECT BioSample_ID, SRA_accession, assembly_ID, collection_year, {ORIG('country')} AS country, {ORIG('AMR_associated_publications')} AS publication,
        {ORIG('database')} AS database, {ORIG('platform')} AS platform, species, antibiotic_name, {ORIG('ast_standard')} AS ast_standard, {ORIG('laboratory_typing_method')} AS method,
        {ORIG('measurement')} AS measurement, {ORIG('measurement_sign')} AS measurement_sign, {ORIG('measurement_units')} AS measurement_units,
        {ORIG(R_)} AS resistance_phenotype, {ORIG(EU_)} AS updated_eucast, {ORIG(CL_)} AS updated_clsi, {ORIG('used_ECOFF')} AS used_ECOFF,
        {dis(EU_)} AS eucast_disagrees, {dis(CL_)} AS clsi_disagrees
        FROM base WHERE is_le05_le1 = 1 ORDER BY collection_year, publication, BioSample_ID"""))

    cmpE = f"NOT {MISSING(NORM(EU_))} AND NOT {MISSING(NORM(R_))}"
    dE = f"CASE WHEN {NORM(EU_)} <> {NORM(R_)} THEN 1 ELSE 0 END"
    save("eucast_disagreement_concentration", Q(f"""{WB} SELECT collection_year, {ORIG('AMR_associated_publications')} AS publication, {ORIG('database')} AS database, {ORIG('platform')} AS platform,
        {ORIG('ast_standard')} AS ast_standard, {ORIG('laboratory_typing_method')} AS method, count(*) AS n_compared, sum({dE}) AS n_disagree,
        sum(CASE WHEN op_class LIKE 'capped%' THEN {dE} ELSE 0 END) AS n_disagree_capped, sum(CASE WHEN op_class = 'exact' THEN {dE} ELSE 0 END) AS n_disagree_exact,
        sum(CASE WHEN is_le05_le1 = 1 THEN {dE} ELSE 0 END) AS n_disagree_le05_le1
        FROM base WHERE {cmpE} GROUP BY 1,2,3,4,5,6 ORDER BY n_disagree DESC, n_compared DESC LIMIT 150"""))

    subsets = [("all_rows", "1=1"), ("exact_only", "op_class = 'exact'"), ("censored_only", "op_class LIKE 'capped%'"), ("no_sign", "op_class = 'no_sign'"),
               ("le05_le1_only", "is_le05_le1 = 1"), ("all_excluding_le05_le1", "is_le05_le1 = 0"), ("all_excluding_censored", "op_class NOT LIKE 'capped%'")]
    parts, parts2 = [], []
    for tg, fld in [("CLSI", CL_), ("EUCAST", EU_)]:
        cmp_ = f"NOT {MISSING(NORM(fld))} AND NOT {MISSING(NORM(R_))}"; d_ = f"CASE WHEN {NORM(fld)} <> {NORM(R_)} THEN 1 ELSE 0 END"
        for nm, cond in subsets:
            parts.append(f"SELECT '{tg}' AS updated_field, '{nm}' AS subset, count(*) AS n_compared, sum({d_}) AS n_disagree, round(100.0*sum({d_})/nullif(count(*),0),2) AS pct_disagree "
                         f"FROM base WHERE {cmp_} AND {cond}")
        parts2.append(f"""SELECT '{tg}' AS updated_field, {ORIG('ast_standard')} AS ast_standard_original, {ORIG('laboratory_typing_method')} AS method_original,
            sum(CASE WHEN {cmp_} THEN 1 ELSE 0 END) AS n_compared_all, sum(CASE WHEN {cmp_} THEN {d_} ELSE 0 END) AS n_disagree_all,
            sum(CASE WHEN {cmp_} AND op_class = 'exact' THEN 1 ELSE 0 END) AS n_compared_exact, sum(CASE WHEN {cmp_} AND op_class = 'exact' THEN {d_} ELSE 0 END) AS n_disagree_exact,
            sum(CASE WHEN {cmp_} AND op_class LIKE 'capped%' THEN 1 ELSE 0 END) AS n_compared_censored, sum(CASE WHEN {cmp_} AND op_class LIKE 'capped%' THEN {d_} ELSE 0 END) AS n_disagree_censored
            FROM base GROUP BY 2,3""")
    save("censoring_effect_overall", Q(f"{WB} " + " UNION ALL ".join(f"SELECT * FROM ({p})" for p in parts)))
    save("censoring_effect_by_standard_method", Q(f"{WB} " + " UNION ALL ".join(f"SELECT * FROM ({p})" for p in parts2)).sort_values(
        ["updated_field", "n_compared_all"], ascending=[True, False]))

    vparts = []
    for vn, fld in [("C_Updated_phenotype_CLSI", CL_), ("D_Updated_phenotype_EUCAST", EU_)]:
        vparts.append(f"""SELECT '{vn}' AS pheno_view,
            CASE WHEN n_c > 0 AND n_e = 0 THEN 'censored_only' WHEN n_c > 0 AND n_e > 0 THEN 'censored_and_exact' WHEN n_e > 0 THEN 'exact_only' ELSE 'no_measurement_sign_or_other' END AS measurement_type,
            CASE WHEN n_t = n_rows THEN 'all_labelled_rows_are_le05_le1' WHEN n_t > 0 THEN 'some_labelled_rows_are_le05_le1' ELSE 'none' END AS le05_le1_exposure,
            CASE WHEN n_lab > 1 THEN '(conflicting)' ELSE lab END AS label, count(*) AS n_biosamples, sum(CASE WHEN has_asm THEN 1 ELSE 0 END) AS n_assembly_listed
            FROM (SELECT r.BioSample_ID, count(DISTINCT r.lab) AS n_lab, min(r.lab) AS lab, sum(CASE WHEN r.op_class LIKE 'capped%' THEN 1 ELSE 0 END) AS n_c,
                         sum(CASE WHEN r.op_class = 'exact' THEN 1 ELSE 0 END) AS n_e, sum(r.is_le05_le1) AS n_t, count(*) AS n_rows, bool_or(s.has_asm) AS has_asm
                  FROM (SELECT BioSample_ID, {NORM(fld)} AS lab, op_class, is_le05_le1 FROM base WHERE NOT {MISSING(NORM(fld))}) r
                  JOIN (SELECT BioSample_ID, bool_or({HASA}) AS has_asm FROM {T} WHERE {W} GROUP BY 1) s ON r.BioSample_ID = s.BioSample_ID GROUP BY 1) x
            GROUP BY 1,2,3,4""")
    save("view_biosamples_by_measurement_type", Q(f"{WB} " + " UNION ALL ".join(f"SELECT * FROM ({p})" for p in vparts)).sort_values(
        ["pheno_view", "label", "measurement_type", "le05_le1_exposure"]))
    print(f"\nWrote tables to {out}")


if __name__ == "__main__":
    main()
