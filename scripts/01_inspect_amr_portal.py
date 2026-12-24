"""INSPECT ONLY (no label selection, no recoding, no deduplication, no filtering, no modelling).

Describes the AMR Portal `phenotype.parquet` for each pair in configs/study.yaml, from a LOCAL parquet file.
PAIR FILTER: exact (trimmed, case-insensitive) match on `species` and `antibiotic_name`; substring matches appear only in the *_variants diagnostics.
DuckDB never reads over HTTP here; the only network step is the optional `--download` (requests, streaming, resumable).

STATUS: this docstring does not track what has been executed; see docs/DATA_INSPECTION_LOG.md (sections B, D, F) for that. Last recorded
(user-reported, run in Colab on commit 27088b3): the download-helper tests and the synthetic-data test (tests/test_inspect_smoke.py) passed (12 passed),
and the real inspection of release 2026-07 ran to completion. Sections added later are marked as not yet run in the log until the user runs them.

Usage (Colab):
  pip -q install duckdb pyyaml pandas pyarrow requests pytest
  python scripts/01_inspect_amr_portal.py --release 2026-07 --download          # fetch + verify + cache, then inspect
  python scripts/01_inspect_amr_portal.py --release 2026-07                      # uses cached data/raw/2026-07/phenotype.parquet
  python scripts/01_inspect_amr_portal.py --release 2026-07 --parquet /path/to/phenotype.parquet   # any local copy

VALUE HANDLING. Every label-like field is reported two ways:
  <field>_original    exact stored string (CAST to VARCHAR); SQL NULL is shown as the marker <NULL>; whitespace and case untouched
  <field>_normalized  grouping/comparison key only: lower(trim(x)); SQL NULL -> '(NULL)'; empty or whitespace-only -> '(empty)'
Grouping uses the originals or the normalized key as stated in each section; where a section groups by the normalized key it also states how many
original spellings fell under it. Nothing is recoded: intermediate / non-susceptible / other values keep their own rows. The fields
resistance_phenotype, Updated_phenotype_CLSI, Updated_phenotype_EUCAST and ast_standard are never pooled.

USABILITY (D-014). unit = distinct BioSample_ID; a row is NOT assumed to be one independent isolate.
  view A/B = resistance_phenotype on rows with normalized ast_standard = 'clsi' / 'eucast'; view C/D = Updated_phenotype_CLSI / _EUCAST on all pair rows
  phenotype side (per BioSample, per view): rows with a non-missing normalized value ('(NULL)' and '(empty)' are missing) are collected;
    status 'consistent' = exactly one distinct normalized value, 'conflicting' = more than one (kept, counted apart, NOT resolved; value shows min|max)
  binary-eligible = consistent AND value exactly 'resistant' or 'susceptible'
  assembly-listing side (computed SEPARATELY, then joined by BioSample): over ALL pair rows of that BioSample (not only rows in the view), assembly_ID non-empty.
    n_with_assembly_pair_rows        >=1 pair row lists an assembly accession  (the "assembly-listed" count used in usability_summary)
    n_with_assembly_any_row_in_file  >=1 row of that BioSample ANYWHERE in the file (any antibiotic) lists an assembly accession (informational)
  "Assembly-listed" means ONLY that the portal associates an assembly accession with the BioSample. It is NOT verified genomic usability: this script
  does not check that the assembly can be retrieved, passes QC, has an AMRFinderPlus/annotation record, or that the AST-genome link is valid.
  Those verification tiers are future work (docs/DECISIONS.md D-014); the term "genomic-usable" is reserved for BioSamples that pass them.

Outputs in --out (default results/tables): inspect_<release>_<pair>_<section>.csv, inspect_<release>_summary.json, _schema.json, _manifest.json
Sections per pair: species_variants, antibiotic_name_variants, pair_filter_reconciliation, raw_value_inventory, totals, label_by_standard, label_overall, label_fields_crosstab,
  label_disagreement, missingness, lab_method, by_year, by_country, by_publication_top, duplicate_biosamples, label_conflicts,
  usability_views, usability_original_strings, usability_summary, usability_by_country, assembly_accession_prefixes, assembly_sharing_{summary,distribution,examples},
  raw_assembly_label_counts_by_standard, countries_with_any_class_rows,
  disagreement_by_standard_method_{CLSI,EUCAST}, disagreement_by_year_{CLSI,EUCAST}, disagreement_by_measurement_{CLSI,EUCAST}.
Columns named n_biosamples_any_resistant_row / n_biosamples_any_susceptible_row count BioSamples having at least one such row; a conflicting
BioSample is counted in BOTH, so these are not mutually exclusive and are NOT usable-isolate counts. usability_summary is the authoritative descriptive count.
"""
import argparse, hashlib, json, pathlib, struct, sys, re

BASE = "https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases"
KEYCOLS = ["assembly_ID", "SRA_accession", "collection_year", "ISO_country_code", "country", "host",
           "isolation_source_category", "AMR_associated_publications", "ast_standard", "laboratory_typing_method",
           "measurement", "measurement_sign", "measurement_units", "resistance_phenotype",
           "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST", "used_ECOFF", "database", "platform"]

def tag(s):
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")

def sha256_of(path, chunk=1 << 22):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b: break
            h.update(b)
    return h.hexdigest()

def is_parquet(path):
    """Cheap validity check: PAR1 magic at both ends and a plausible footer length (last 8 bytes = uint32 footer length + PAR1)."""
    p = pathlib.Path(path)
    if not p.is_file() or p.stat().st_size < 12: return False
    size = p.stat().st_size
    with open(p, "rb") as f:
        head = f.read(4); f.seek(-8, 2); flen, tail = struct.unpack("<I4s", f.read(8))
    return head == b"PAR1" and tail == b"PAR1" and 0 < flen <= size - 12

def probe_size(sess, url):
    """Return (total_bytes or None, how). Tries HEAD; if HEAD fails, is refused or lacks Content-Length, falls back to GET Range bytes=0-0
    (total from Content-Range), then to the Content-Length of a plain GET response. None means the size cannot be learned in advance."""
    H = {"Accept-Encoding": "identity"}
    try:
        r = sess.head(url, allow_redirects=True, timeout=60, headers=H)
        if r.status_code == 200 and r.headers.get("Content-Length", "").isdigit():
            return int(r.headers["Content-Length"]), "HEAD"
    except Exception as e:
        print(f"HEAD failed ({e}); trying a ranged GET", file=sys.stderr)
    try:
        with sess.get(url, headers={**H, "Range": "bytes=0-0"}, stream=True, timeout=60) as r:
            cr = r.headers.get("Content-Range", "")
            if r.status_code == 206 and "/" in cr and cr.rsplit("/", 1)[1].isdigit():
                return int(cr.rsplit("/", 1)[1]), "GET-Range"
            if r.status_code == 200 and r.headers.get("Content-Length", "").isdigit():
                return int(r.headers["Content-Length"]), "GET-Content-Length"
    except Exception as e:
        print(f"ranged GET failed ({e})", file=sys.stderr)
    return None, "unknown"

def check_content_range(header, have, total, content_length):
    """Validate a 206 response before appending. Returns (ok, reason, total_from_header_or_None).
    Requires: 'bytes START-END/TOTAL'; START == have (bytes already on disk); END >= START; TOTAL numeric or '*';
    if TOTAL is numeric then END < TOTAL and, when a total is already known, TOTAL equals it; if Content-Length is present it equals END-START+1."""
    m = re.fullmatch(r"\s*bytes\s+(\d+)-(\d+)/(\d+|\*)\s*", header or "")
    if not m: return False, f"missing or malformed Content-Range: {header!r}", None
    a, b, t = int(m.group(1)), int(m.group(2)), m.group(3)
    if a != have: return False, f"range starts at {a} but {have} bytes are on disk", None
    if b < a: return False, f"range end {b} < start {a}", None
    tot = int(t) if t.isdigit() else None
    if tot is not None and b >= tot: return False, f"range end {b} >= total {tot}", None
    if tot is not None and total is not None and tot != total: return False, f"range total {tot} != expected total {total}", None
    if content_length is not None and str(content_length).isdigit() and int(content_length) != b - a + 1:
        return False, f"Content-Length {content_length} != range span {b - a + 1}", None
    return True, "ok", tot

def download(url, dest, retries=5):
    """Streaming download with resume (HTTP Range) when the server supports it.
    Size check: if the total size is known (HEAD, else Range probe, else GET Content-Length) the file must match it exactly.
    If the total size is NOT available, completeness cannot be proven: the stream must end without error, the PAR1 magic and footer
    length must be valid, and the manifest records content_length_source='unknown'.
    Resume safety: a 206 response is appended only if its Content-Range passes check_content_range (start == bytes already on disk, consistent
    end/total/length). Otherwise nothing is appended, the partial file is discarded and the download restarts from zero (counted in
    info['range_rejections']). A 200 reply to a Range request, or a 416, also restarts from zero. Returns (path, info dict)."""
    import requests, time
    dest = pathlib.Path(dest); dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    sess = requests.Session()
    total, how = probe_size(sess, url)
    info = {"content_length_source": how, "expected_bytes": total, "range_rejections": 0}
    done = False
    for attempt in range(1, retries + 1):
        have = part.stat().st_size if part.exists() else 0
        if total is not None and have == total: done = True; break
        if total is not None and have > total: part.unlink(); have = 0
        hdr = {"Accept-Encoding": "identity", **({"Range": f"bytes={have}-"} if have else {})}
        try:
            with sess.get(url, headers=hdr, stream=True, timeout=120) as r:
                if r.status_code == 416 or (r.status_code == 200 and have):      # range not honoured: restart from zero
                    print(f"server did not honour Range (HTTP {r.status_code}); restarting from zero", file=sys.stderr)
                    part.unlink(missing_ok=True); info["range_rejections"] += 1; continue
                if r.status_code == 206:
                    ok, why, tot_hdr = check_content_range(r.headers.get("Content-Range"), have, total, r.headers.get("Content-Length"))
                    if not ok:
                        print(f"rejected 206 response, nothing appended: {why}; restarting from zero", file=sys.stderr)
                        part.unlink(missing_ok=True); info["range_rejections"] += 1; continue
                    if total is None and tot_hdr is not None: total = tot_hdr; info["content_length_source"] = "GET-Content-Range"; info["expected_bytes"] = total
                elif r.status_code != 200:
                    r.raise_for_status()
                with open(part, "ab" if have else "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        if chunk: f.write(chunk)
            if total is None: done = True; break           # size unknown: a cleanly ended stream is all we can go on
        except Exception as e:
            print(f"download attempt {attempt}/{retries} interrupted: {e}", file=sys.stderr); time.sleep(min(2 * attempt, 10))
    size = part.stat().st_size if part.exists() else 0
    if total is not None and size != total:
        raise RuntimeError(f"incomplete download: {size} of {total} bytes; rerun to resume")
    if not done and total is not None and size == total: done = True
    if not done:
        raise RuntimeError("download did not finish; rerun to resume")
    if not is_parquet(part):
        raise RuntimeError("file failed the parquet check (PAR1 magic / footer length)" +
                           ("; the server gave no total size, so delete the .part file and retry" if total is None else ""))
    part.rename(dest)
    info["bytes"] = dest.stat().st_size
    return dest, info

def esc(x):
    return str(x).replace("'", "''")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--parquet", default=None, help="local phenotype.parquet (default data/raw/<release>/phenotype.parquet)")
    ap.add_argument("--download", action="store_true", help="download the release file to the local cache first")
    ap.add_argument("--config", default="configs/study.yaml")
    ap.add_argument("--out", default="results/tables")
    ap.add_argument("--min_per_class", type=int, default=30, help="reporting threshold only; NOT a study decision")
    a = ap.parse_args()

    import duckdb, pandas as pd, yaml
    local = pathlib.Path(a.parquet) if a.parquet else pathlib.Path("data/raw") / a.release / "phenotype.parquet"
    dl_info = None
    if a.download:
        url = f"{BASE}/{a.release}/phenotype.parquet"
        if local.exists() and is_parquet(local):
            print(f"cache hit, not re-downloading: {local}")
        else:
            print(f"downloading {url} -> {local}"); _, dl_info = download(url, local)
    if not is_parquet(local):
        sys.exit(f"{local} missing or not a valid parquet file. Use --download or --parquet <path>.")
    src = esc(local.resolve())
    cfg = yaml.safe_load(open(a.config))
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)
    con = duckdb.connect()
    T = f"read_parquet('{src}')"
    Q = lambda sql: con.execute(sql).df()

    ORIG = lambda c: f"coalesce(CAST({c} AS VARCHAR),'<NULL>')"                     # exact stored string; NULL marker
    NORM = lambda c: (f"(CASE WHEN {c} IS NULL THEN '(NULL)' WHEN trim(CAST({c} AS VARCHAR)) = '' THEN '(empty)' "
                      f"ELSE lower(trim(CAST({c} AS VARCHAR))) END)")                # grouping/comparison key only
    MISSING = lambda n: f"{n} IN ('(NULL)','(empty)')"
    HASA = "(assembly_ID IS NOT NULL AND trim(assembly_ID) <> '')"
    nR = f"count(DISTINCT CASE WHEN {NORM('resistance_phenotype')}='resistant' THEN BioSample_ID END)"
    nS = f"count(DISTINCT CASE WHEN {NORM('resistance_phenotype')}='susceptible' THEN BioSample_ID END)"
    RC, SC = "n_biosamples_any_resistant_row", "n_biosamples_any_susceptible_row"
    R_, CL_, EU_, ST_ = "resistance_phenotype", "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST", "ast_standard"

    schema = Q(f"DESCRIBE SELECT * FROM {T}")
    (out / f"inspect_{a.release}_schema.json").write_text(schema.to_json(orient="records", indent=2))
    manifest = {"release": a.release, "file": str(local), "bytes": local.stat().st_size, "sha256": sha256_of(local),
                "n_rows": int(Q(f"SELECT count(*) AS n FROM {T}").n[0]), "n_columns": len(schema), "download": dl_info}
    (out / f"inspect_{a.release}_manifest.json").write_text(json.dumps(manifest, indent=2))
    print("MANIFEST", json.dumps(manifest))
    cols = set(schema.column_name)
    missing_cols = [c for c in KEYCOLS + ["BioSample_ID", "species", "antibiotic_name", "organism", "genus"] if c not in cols]
    if missing_cols: print("WARNING columns absent from this file:", missing_cols)
    pd.set_option("display.width", 220); pd.set_option("display.max_rows", 80)
    summary = {"manifest": manifest, "absent_columns": missing_cols, "pairs": {}}

    for p in cfg["pairs"]:
        sp, ab = p["species"], p["antibiotic"]
        pt = f"{tag(sp)}__{tag(ab)}"
        # PAIR FILTER (D-019): EXACT match on trimmed, lower-cased species and antibiotic_name. No substring matching, so combination
        # products (e.g. meropenem-vaborbactam) and related species (e.g. Campylobacter coli, Streptococcus pneumoniae) cannot enter the pair.
        SPX = f"lower(trim(species)) = lower(trim('{esc(sp)}'))"
        ABX = f"lower(trim(antibiotic_name)) = lower(trim('{esc(ab)}'))"
        W = f"{SPX} AND {ABX}"
        print("\n" + "=" * 100 + f"\nPAIR: {sp} / {ab}\n" + "=" * 100)
        def save(name, df):
            df.to_csv(out / f"inspect_{a.release}_{pt}_{name}.csv", index=False)
            print(f"\n--- {name}"); print(df.to_string(index=False) if len(df) else "(empty)")
            return df
        # Diagnostics ONLY (substring matches shown so near-misses are visible); in_pair_filter says whether the row family is in the pair.
        save("species_variants", Q(f"""SELECT species, organism, ({SPX}) AS in_pair_filter, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples
            FROM {T} WHERE lower(species) LIKE '%{esc(sp.split()[-1].lower())}%' GROUP BY 1,2,3 ORDER BY 3 DESC, 4 DESC"""))
        names = save("antibiotic_name_variants", Q(f"""SELECT antibiotic_name AS antibiotic_name_original, ({ABX}) AS in_pair_filter, count(*) AS n_rows,
            count(DISTINCT BioSample_ID) AS n_biosamples FROM {T} WHERE {SPX} AND lower(antibiotic_name) LIKE '%{esc(ab.lower())}%'
            GROUP BY 1,2 ORDER BY 2 DESC, 3 DESC"""))
        near = names[~names.in_pair_filter.astype(bool)]
        if len(near): print(f"NOTE: {len(near)} near-match antibiotic_name variant(s) are EXCLUDED from this pair: {near.antibiotic_name_original.tolist()}")
        save("pair_filter_reconciliation", Q(f"""SELECT 'exact species + exact antibiotic (USED for every table)' AS filter, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples
            FROM {T} WHERE {SPX} AND {ABX}
            UNION ALL SELECT 'exact species + antibiotic LIKE (diagnostic only)', count(*), count(DISTINCT BioSample_ID) FROM {T}
              WHERE {SPX} AND lower(antibiotic_name) LIKE '%{esc(ab.lower())}%'
            UNION ALL SELECT 'species LIKE epithet + exact antibiotic (diagnostic only)', count(*), count(DISTINCT BioSample_ID) FROM {T}
              WHERE lower(species) LIKE '%{esc(sp.split()[-1].lower())}%' AND {ABX}"""))
        if not names.in_pair_filter.astype(bool).any():
            summary["pairs"][pt] = {"error": "no rows matched species/antibiotic exactly"}; continue
        # exact strings of every label-like field next to their normalized key
        inv = " UNION ALL ".join([f"""SELECT '{f}' AS field, {ORIG(f)} AS value_original, length(CAST({f} AS VARCHAR)) AS length_original,
            {NORM(f)} AS value_normalized, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples FROM {T} WHERE {W} GROUP BY 2,3,4"""
            for f in [R_, CL_, EU_, ST_, "laboratory_typing_method"]])
        save("raw_value_inventory", Q(inv + " ORDER BY 1, 5 DESC"))
        tot = save("totals", Q(f"""SELECT count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples, count(DISTINCT CASE WHEN {HASA} THEN assembly_ID END) AS n_assemblies,
            sum(CASE WHEN {HASA} THEN 0 ELSE 1 END) AS n_rows_missing_assembly FROM {T} WHERE {W}"""))
        save("label_by_standard", Q(f"""SELECT {ORIG(R_)} AS resistance_phenotype_original, {NORM(R_)} AS resistance_phenotype_normalized,
            {ORIG(ST_)} AS ast_standard_original, {NORM(ST_)} AS ast_standard_normalized, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples
            FROM {T} WHERE {W} GROUP BY 1,2,3,4 ORDER BY 5 DESC"""))
        lab = save("label_overall", Q(f"""SELECT {ORIG(R_)} AS resistance_phenotype_original, {NORM(R_)} AS resistance_phenotype_normalized,
            count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples FROM {T} WHERE {W} GROUP BY 1,2 ORDER BY 3 DESC"""))
        save("label_fields_crosstab", Q(f"""SELECT {ORIG(ST_)} AS ast_standard_original, {ORIG(R_)} AS resistance_phenotype_original,
            {ORIG(CL_)} AS updated_clsi_original, {ORIG(EU_)} AS updated_eucast_original,
            {NORM(ST_)} AS ast_standard_normalized, {NORM(R_)} AS resistance_phenotype_normalized,
            {NORM(CL_)} AS updated_clsi_normalized, {NORM(EU_)} AS updated_eucast_normalized, count(*) AS n_rows
            FROM {T} WHERE {W} GROUP BY 1,2,3,4,5,6,7,8 ORDER BY 9 DESC"""))
        def disagree(label, fa, fb):
            return f"""SELECT '{label}' AS comparison, {ORIG(fa)} AS first_original, {ORIG(fb)} AS second_original,
              {NORM(fa)} AS first_normalized, {NORM(fb)} AS second_normalized, count(*) AS n_rows FROM {T}
              WHERE {W} AND NOT {MISSING(NORM(fa))} AND NOT {MISSING(NORM(fb))} AND {NORM(fa)} <> {NORM(fb)} GROUP BY 2,3,4,5"""
        save("label_disagreement", Q(" UNION ALL ".join([
            disagree("first=Updated_phenotype_CLSI, second=resistance_phenotype", CL_, R_),
            disagree("first=Updated_phenotype_EUCAST, second=resistance_phenotype", EU_, R_),
            disagree("first=Updated_phenotype_CLSI, second=Updated_phenotype_EUCAST", CL_, EU_)]) + " ORDER BY 1, 6 DESC"))
        sel = ", ".join([f"sum(CASE WHEN {c} IS NULL OR trim(CAST({c} AS VARCHAR))='' THEN 1 ELSE 0 END) AS n_missing_{c}" for c in KEYCOLS if c in cols])
        m = Q(f"SELECT count(*) AS n_rows, {sel} FROM {T} WHERE {W}").iloc[0]
        miss = pd.DataFrame({"column": [c[10:] for c in m.index if c.startswith("n_missing_")],
                             "n_missing_null_or_empty": [int(m[c]) for c in m.index if c.startswith("n_missing_")]})
        miss["pct_missing"] = (100.0 * miss.n_missing_null_or_empty / int(m["n_rows"])).round(2); miss["n_rows"] = int(m["n_rows"])
        save("missingness", miss)
        save("lab_method", Q(f"""SELECT {ORIG('laboratory_typing_method')} AS method_original, count(*) AS n_rows, count(DISTINCT BioSample_ID) AS n_biosamples
            FROM {T} WHERE {W} GROUP BY 1 ORDER BY 2 DESC"""))
        save("by_year", Q(f"""SELECT collection_year, count(DISTINCT BioSample_ID) AS n_biosamples, {nR} AS {RC}, {nS} AS {SC}
            FROM {T} WHERE {W} GROUP BY 1 ORDER BY 1"""))
        save("by_country", Q(f"""SELECT {ORIG('country')} AS country_original, {ORIG('geographical_region')} AS region_original,
            count(DISTINCT BioSample_ID) AS n_biosamples, {nR} AS {RC}, {nS} AS {SC}
            FROM {T} WHERE {W} GROUP BY 1,2 ORDER BY 3 DESC LIMIT 40"""))
        save("by_publication_top", Q(f"""SELECT {ORIG('AMR_associated_publications')} AS publication_original, count(DISTINCT BioSample_ID) AS n_biosamples,
            {nR} AS {RC}, {nS} AS {SC} FROM {T} WHERE {W} GROUP BY 1 ORDER BY 2 DESC LIMIT 20"""))

        # ---- usability views (D-014). Phenotype side and assembly-listing side are computed separately and joined by BioSample.
        VIEWS = [("A_resistance_phenotype_CLSI_rows", R_, f"{NORM(ST_)} = 'clsi'"),
                 ("B_resistance_phenotype_EUCAST_rows", R_, f"{NORM(ST_)} = 'eucast'"),
                 ("C_Updated_phenotype_CLSI", CL_, "TRUE"),
                 ("D_Updated_phenotype_EUCAST", EU_, "TRUE")]
        ctes = [f"""asm AS (SELECT BioSample_ID, count(DISTINCT CASE WHEN {HASA} THEN assembly_ID END) AS n_asm, bool_or({HASA}) AS has_asm,
                     bool_and({HASA}) AS all_rows_have FROM {T} WHERE {W} GROUP BY 1)""",
                f"""asm_file AS (SELECT DISTINCT BioSample_ID AS bs_file FROM {T}
                     WHERE {HASA} AND BioSample_ID IN (SELECT DISTINCT BioSample_ID FROM {T} WHERE {W}))"""]
        sels = []
        for k, (vn, fld, filt) in enumerate(VIEWS):
            ctes.append(f"""ph{k} AS (SELECT BioSample_ID, count(*) AS n_rows, count(DISTINCT v) AS n_vals, count(DISTINCT o) AS n_orig,
                CASE WHEN count(DISTINCT v) = 1 THEN 'consistent' ELSE 'conflicting' END AS status,
                CASE WHEN count(DISTINCT v) = 1 THEN min(v) ELSE min(v) || '|' || max(v) END AS value_normalized
                FROM (SELECT BioSample_ID, {NORM(fld)} AS v, {ORIG(fld)} AS o FROM {T} WHERE {W} AND {filt}) q
                WHERE NOT {MISSING('v')} GROUP BY 1)""")
            sels.append(f"""SELECT '{vn}' AS pheno_view, p.status, p.value_normalized, count(*) AS n_biosamples,
                sum(CASE WHEN a.has_asm THEN 1 ELSE 0 END) AS n_with_assembly_pair_rows,
                sum(CASE WHEN f.bs_file IS NOT NULL THEN 1 ELSE 0 END) AS n_with_assembly_any_row_in_file,
                sum(CASE WHEN a.n_asm > 1 THEN 1 ELSE 0 END) AS n_with_multiple_assemblies,
                sum(CASE WHEN a.has_asm AND NOT a.all_rows_have THEN 1 ELSE 0 END) AS n_assembly_in_only_some_pair_rows,
                sum(CASE WHEN p.n_orig > p.n_vals THEN 1 ELSE 0 END) AS n_with_extra_original_spellings,
                sum(p.n_rows) AS n_view_rows
                FROM ph{k} p JOIN asm a ON p.BioSample_ID = a.BioSample_ID LEFT JOIN asm_file f ON p.BioSample_ID = f.bs_file GROUP BY 1,2,3""")
        uv = save("usability_views", Q("WITH " + ",\n".join(ctes) + "\n" + " UNION ALL ".join(sels) + " ORDER BY 1, 2, 4 DESC"))
        save("usability_original_strings", Q(" UNION ALL ".join([
            f"""SELECT '{vn}' AS pheno_view, {NORM(fld)} AS value_normalized, {ORIG(fld)} AS value_original, count(*) AS n_rows,
                count(DISTINCT BioSample_ID) AS n_biosamples FROM {T} WHERE {W} AND {filt} AND NOT {MISSING(NORM(fld))} GROUP BY 2,3"""
            for vn, fld, filt in VIEWS]) + " ORDER BY 1, 4 DESC"))
        isbin = uv.value_normalized.isin(["resistant", "susceptible"]) & (uv.status == "consistent")
        rows = []
        for vn, _, _ in VIEWS:
            v = uv[uv.pheno_view == vn]; b = uv[isbin & (uv.pheno_view == vn)]
            g = lambda d, val, col: int(d.loc[d.value_normalized == val, col].sum())
            rows.append({"pheno_view": vn,
                "phenotype_interpretable_biosamples": int(v.n_biosamples.sum()),
                "phenotype_conflicting_biosamples": int(v.loc[v.status == "conflicting", "n_biosamples"].sum()),
                "phenotype_nonbinary_consistent_biosamples": int(v.loc[(v.status == "consistent") & ~v.value_normalized.isin(["resistant", "susceptible"]), "n_biosamples"].sum()),
                "phenotype_binary_eligible": int(b.n_biosamples.sum()), "phenotype_resistant": g(b, "resistant", "n_biosamples"), "phenotype_susceptible": g(b, "susceptible", "n_biosamples"),
                "assembly_listed_binary_eligible": int(b.n_with_assembly_pair_rows.sum()), "assembly_listed_resistant": g(b, "resistant", "n_with_assembly_pair_rows"),
                "assembly_listed_susceptible": g(b, "susceptible", "n_with_assembly_pair_rows"),
                "assembly_listed_binary_eligible_anyrow_in_file": int(b.n_with_assembly_any_row_in_file.sum()),
                "assembly_listed_resistant_anyrow_in_file": g(b, "resistant", "n_with_assembly_any_row_in_file"),
                "assembly_listed_susceptible_anyrow_in_file": g(b, "susceptible", "n_with_assembly_any_row_in_file")})
        usum = pd.DataFrame(rows)
        # descriptive comparison with the D-008 planning thresholds on ASSEMBLY-LISTED counts (an upper bound, NOT verified genomic usability); lineage criterion not evaluable here
        usum["D008_n_ge_500"] = usum.assembly_listed_binary_eligible >= 500; usum["D008_R_ge_200"] = usum.assembly_listed_resistant >= 200
        usum["D008_S_ge_200"] = usum.assembly_listed_susceptible >= 200; usum["D008_lineages_ge_10"] = "not_evaluable_here"; usum["D008_flag_basis"] = "assembly_listed_upper_bound_not_verified"
        save("usability_summary", usum)

        # ---- DIAGNOSTIC ONLY (no filtering, no label choice): per-view country class table. The four views stay in separate rows (pheno_view); never pooled.
        # Country assignment rule (per BioSample, over its pair rows). ORIG() already maps SQL NULL to the string '<NULL>' BEFORE min()/count(DISTINCT), so a missing
        # country is an ordinary value here and is never silently dropped. If a BioSample's rows carry exactly one distinct stored value (including '<NULL>') it is
        # assigned that value; if they carry more than one (e.g. missing on one row, 'Norway' on another, or two different countries) it is assigned the explicit
        # bucket '<MULTIPLE>' instead of an arbitrary min(). An empty-string country stays '' (exact stored value, not mapped to '<NULL>').
        geo = f"""geo AS (SELECT BioSample_ID, count(DISTINCT {ORIG('country')}) AS n_cv,
                   CASE WHEN count(DISTINCT {ORIG('country')}) > 1 THEN '<MULTIPLE>' ELSE min({ORIG('country')}) END AS country_original
                   FROM {T} WHERE {W} GROUP BY 1)"""
        isR, isS = "(p.status = 'consistent' AND p.value_normalized = 'resistant')", "(p.status = 'consistent' AND p.value_normalized = 'susceptible')"
        csels = [f"""SELECT '{vn}' AS pheno_view, g.country_original, count(*) AS n_interpretable_biosamples,
                sum(CASE WHEN p.status = 'conflicting' THEN 1 ELSE 0 END) AS n_conflicting,
                sum(CASE WHEN p.status = 'consistent' AND p.value_normalized NOT IN ('resistant','susceptible') THEN 1 ELSE 0 END) AS n_nonbinary_consistent,
                sum(CASE WHEN {isR} THEN 1 ELSE 0 END) AS n_resistant, sum(CASE WHEN {isS} THEN 1 ELSE 0 END) AS n_susceptible,
                sum(CASE WHEN {isR} AND a.has_asm THEN 1 ELSE 0 END) AS assembly_listed_resistant,
                sum(CASE WHEN {isS} AND a.has_asm THEN 1 ELSE 0 END) AS assembly_listed_susceptible,
                sum(CASE WHEN g.n_cv > 1 THEN 1 ELSE 0 END) AS n_country_values_gt1
                FROM ph{k} p JOIN asm a ON p.BioSample_ID = a.BioSample_ID JOIN geo g ON p.BioSample_ID = g.BioSample_ID GROUP BY 1,2"""
                for k, (vn, _, _) in enumerate(VIEWS)]
        save("usability_by_country", Q("WITH " + ",\n".join(ctes + [geo]) + "\n" + " UNION ALL ".join(csels)).sort_values(
            ["pheno_view", "n_interpretable_biosamples", "country_original"], ascending=[True, False, True]))

        # ---- DIAGNOSTIC ONLY: assembly accession prefixes and accessions shared across BioSamples (pair rows only; other antibiotics not checked).
        # Key = trim(assembly_ID); prefix = text before the first digit ('GCA_', 'GCF_', 'ERZ', ...). The NCBI-format flag is a regex check, not a check that the accession exists.
        AK = "trim(assembly_ID)"
        save("assembly_accession_prefixes", Q(f"""SELECT regexp_extract({AK}, '^[^0-9]*', 0) AS accession_prefix, count(*) AS n_rows,
            count(DISTINCT BioSample_ID) AS n_biosamples, count(DISTINCT assembly_ID) AS n_distinct_accessions_raw, count(DISTINCT {AK}) AS n_distinct_accessions_trimmed,
            sum(CASE WHEN regexp_matches({AK}, '^GC[AF]_[0-9]{{9}}\\.[0-9]+$') THEN 1 ELSE 0 END) AS n_rows_matching_ncbi_assembly_format,
            sum(CASE WHEN assembly_ID <> {AK} THEN 1 ELSE 0 END) AS n_rows_with_surrounding_whitespace, min({AK}) AS example_accession
            FROM {T} WHERE {W} AND {HASA} GROUP BY 1 ORDER BY 2 DESC"""))
        acc = f"""acc AS (SELECT {AK} AS accession, count(DISTINCT BioSample_ID) AS n_biosamples, count(*) AS n_rows,
                  count(DISTINCT CASE WHEN {NORM(R_)} NOT IN ('(NULL)','(empty)') THEN {NORM(R_)} END) AS n_distinct_nonmissing_resistance_phenotype,
                  min(BioSample_ID) AS biosample_min, max(BioSample_ID) AS biosample_max
                  FROM {T} WHERE {W} AND {HASA} GROUP BY 1)"""
        save("assembly_sharing_summary", Q(f"""WITH {acc} SELECT count(*) AS n_accessions, sum(CASE WHEN n_biosamples > 1 THEN 1 ELSE 0 END) AS n_accessions_shared_by_multiple_biosamples,
            coalesce(sum(CASE WHEN n_biosamples > 1 THEN n_biosamples END), 0) AS n_biosamples_on_shared_accessions, max(n_biosamples) AS max_biosamples_per_accession FROM acc"""))
        save("assembly_sharing_distribution", Q(f"""WITH {acc} SELECT n_biosamples AS n_biosamples_per_accession, count(*) AS n_accessions FROM acc GROUP BY 1 ORDER BY 1"""))
        save("assembly_sharing_examples", Q(f"""WITH {acc} SELECT accession, n_biosamples, n_rows, n_distinct_nonmissing_resistance_phenotype, biosample_min, biosample_max
            FROM acc WHERE n_biosamples > 1 ORDER BY n_biosamples DESC, accession LIMIT 100"""))

        # ---- disagreement diagnostics (descriptive; no hypothesis assumed). Compared on normalized values, originals shown.
        for tg, fld in [("CLSI", CL_), ("EUCAST", EU_)]:
            cmpw = f"NOT {MISSING(NORM(fld))} AND NOT {MISSING(NORM(R_))}"
            dis = f"CASE WHEN {NORM(fld)} <> {NORM(R_)} THEN 1 ELSE 0 END"
            save(f"disagreement_by_standard_method_{tg}", Q(f"""SELECT {ORIG(ST_)} AS ast_standard_original, {ORIG('laboratory_typing_method')} AS method_original,
                count(*) AS n_compared, sum({dis}) AS n_disagree, round(100.0*sum({dis})/count(*),2) AS pct_disagree
                FROM {T} WHERE {W} AND {cmpw} GROUP BY 1,2 ORDER BY 3 DESC"""))
            save(f"disagreement_by_year_{tg}", Q(f"""SELECT collection_year, count(*) AS n_compared, sum({dis}) AS n_disagree,
                round(100.0*sum({dis})/count(*),2) AS pct_disagree FROM {T} WHERE {W} AND {cmpw} GROUP BY 1 ORDER BY 1"""))
            save(f"disagreement_by_measurement_{tg}", Q(f"""SELECT {ORIG('measurement_sign')} AS measurement_sign_original, {ORIG('measurement')} AS measurement_original,
                TRY_CAST(measurement AS DOUBLE) AS measurement_numeric, {ORIG('measurement_units')} AS units_original,
                {ORIG(R_)} AS resistance_phenotype_original, {ORIG(fld)} AS updated_original, count(*) AS n_rows
                FROM {T} WHERE {W} AND {cmpw} GROUP BY 1,2,3,4,5,6 ORDER BY 3, 7 DESC LIMIT 400"""))

        # ---- repeated BioSamples and conflicts: descriptive only, nothing is removed
        nm = lambda c: f"CASE WHEN NOT {MISSING(NORM(c))} THEN {NORM(c)} END"      # normalized value, NULL when missing
        om = lambda c: f"CASE WHEN NOT {MISSING(NORM(c))} THEN {ORIG(c)} END"      # original string, NULL when missing
        save("duplicate_biosamples", Q(f"""WITH x AS (SELECT BioSample_ID, count(*) AS n_rows,
              count(DISTINCT CASE WHEN {HASA} THEN assembly_ID END) AS n_assemblies,
              count(DISTINCT {nm(R_)}) AS n_norm_labels, count(DISTINCT {om(R_)}) AS n_orig_labels,
              sum(CASE WHEN {MISSING(NORM(R_))} THEN 1 ELSE 0 END) AS n_label_missing_rows,
              count(DISTINCT {nm(ST_)}) AS n_standards, sum(CASE WHEN {MISSING(NORM(ST_))} THEN 1 ELSE 0 END) AS n_standard_missing_rows
              FROM {T} WHERE {W} GROUP BY 1)
            SELECT count(*) AS n_biosamples, sum(CASE WHEN n_rows>1 THEN 1 ELSE 0 END) AS n_biosamples_with_multiple_rows,
              sum(CASE WHEN n_assemblies>1 THEN 1 ELSE 0 END) AS n_with_multiple_assemblies,
              sum(CASE WHEN n_norm_labels>1 THEN 1 ELSE 0 END) AS n_with_multiple_nonmissing_normalized_resistance_phenotype,
              sum(CASE WHEN n_orig_labels>n_norm_labels THEN 1 ELSE 0 END) AS n_with_case_or_whitespace_spelling_variants,
              sum(CASE WHEN n_label_missing_rows>0 AND n_norm_labels>0 THEN 1 ELSE 0 END) AS n_with_some_missing_and_some_nonmissing_resistance_phenotype,
              sum(CASE WHEN n_standards>1 THEN 1 ELSE 0 END) AS n_with_multiple_nonmissing_standards,
              sum(CASE WHEN n_standard_missing_rows>0 AND n_standards>0 THEN 1 ELSE 0 END) AS n_with_some_missing_and_some_nonmissing_standard FROM x"""))
        conf = save("label_conflicts", Q(f"""WITH x AS (SELECT BioSample_ID, count(*) AS n_rows, count(DISTINCT {NORM(R_)}) AS n_labels
            FROM {T} WHERE {W} AND {NORM(R_)} IN ('resistant','susceptible') GROUP BY 1)
            SELECT count(*) AS n_biosamples_with_resistant_or_susceptible_row, sum(CASE WHEN n_rows>1 THEN 1 ELSE 0 END) AS n_with_multiple_rows,
            sum(CASE WHEN n_labels>1 THEN 1 ELSE 0 END) AS n_with_both_resistant_and_susceptible FROM x"""))
        # NOT authoritative: row-level tallies, a conflicting BioSample appears in both columns; see usability_summary for the authoritative counts
        use = save("raw_assembly_label_counts_by_standard", Q(f"""SELECT {ORIG(ST_)} AS ast_standard_original, count(DISTINCT BioSample_ID) AS n_biosamples,
            {nR} AS {RC}, {nS} AS {SC} FROM {T} WHERE {W} AND {HASA} AND {NORM(R_)} IN ('resistant','susceptible') GROUP BY 1 ORDER BY 2 DESC"""))
        both = save("countries_with_any_class_rows", Q(f"""WITH u AS (SELECT BioSample_ID, {ORIG(ST_)} AS std, {NORM(R_)} AS lab, {ORIG('country')} AS country
            FROM {T} WHERE {W} AND {HASA} AND {NORM(R_)} IN ('resistant','susceptible') AND country IS NOT NULL)
            SELECT std AS ast_standard_original, country AS country_original, count(DISTINCT CASE WHEN lab='resistant' THEN BioSample_ID END) AS {RC},
              count(DISTINCT CASE WHEN lab='susceptible' THEN BioSample_ID END) AS {SC}
            FROM u GROUP BY 1,2 HAVING count(DISTINCT CASE WHEN lab='resistant' THEN BioSample_ID END) >= {int(a.min_per_class)}
              AND count(DISTINCT CASE WHEN lab='susceptible' THEN BioSample_ID END) >= {int(a.min_per_class)}""").sort_values(
            ["ast_standard_original", RC], ascending=[True, False]))
        summary["pairs"][pt] = {"near_match_antibiotic_variants_excluded": near.to_dict("records"), "totals": tot.to_dict("records")[0], "label_overall": lab.to_dict("records"),
                                "usability_summary": usum.to_dict("records"), "label_conflicts": conf.to_dict("records")[0],
                                "raw_assembly_label_counts_by_standard": use.to_dict("records"),
                                f"countries_with_any_class_rows_min{a.min_per_class}": both.to_dict("records")}
    (out / f"inspect_{a.release}_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print("\nWrote summaries to", out)

if __name__ == "__main__":
    main()
