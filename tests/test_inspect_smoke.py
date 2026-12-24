"""SYNTHETIC-DATA smoke test for scripts/01_inspect_amr_portal.py (tiny hand-made parquet, NOT real data).
STATUS: written but NOT yet run by anyone (duckdb is unavailable in the authoring sandbox).
Skips if duckdb is missing. Run in Colab:  pytest -q tests/test_inspect_smoke.py
Passing this means the script runs and gives the expected synthetic counts; it says nothing about real data."""
import json, pathlib, subprocess, sys, pytest
duckdb = pytest.importorskip("duckdb")
ROOT = pathlib.Path(__file__).resolve().parents[1]

def build(path):
    con = duckdb.connect()
    con.execute("""CREATE TABLE t(BioSample_ID VARCHAR, SRA_accession VARCHAR, assembly_ID VARCHAR, collection_year INTEGER, ISO_country_code VARCHAR,
      country VARCHAR, geographical_region VARCHAR, host VARCHAR, isolation_source_category VARCHAR, genus VARCHAR, organism VARCHAR, species VARCHAR,
      AMR_associated_publications VARCHAR, Updated_phenotype_CLSI VARCHAR, Updated_phenotype_EUCAST VARCHAR, used_ECOFF VARCHAR, database VARCHAR,
      antibiotic_name VARCHAR, ast_standard VARCHAR, laboratory_typing_method VARCHAR, measurement VARCHAR, measurement_sign VARCHAR,
      measurement_units VARCHAR, platform VARCHAR, resistance_phenotype VARCHAR)""")
    rows = []
    def add(b, asm, yr, cty, ab, std, ph, cl=None, eu=None, sp="Escherichia coli", pub="1"):
        rows.append((b, None, asm, yr, "XXX", cty, "Europe", "Homo sapiens", "urine", "g", sp, sp, pub, cl, eu, None, "db", ab, std, "MIC", "1", "==", "mg/l", None, ph))
    for i in range(6): add(f"S{i}", f"GCA_{i}", 2015, "Norway", "ciprofloxacin", "CLSI", "resistant", cl="resistant")
    for i in range(6, 10): add(f"S{i}", f"GCA_{i}", 2016, "Norway", "ciprofloxacin", "CLSI", "susceptible", cl="resistant")   # CLSI disagreement
    add("S10", None, 2016, "UK", "ciprofloxacin", "EUCAST", "susceptible", eu="susceptible")                                    # no assembly
    add("S11", "GCA_11", 2017, "UK", "ciprofloxacin", "EUCAST", None, eu="resistant")                                           # missing raw label
    add("S1", "GCA_1", 2015, "Norway", "ciprofloxacin", "CLSI", "susceptible")                                                   # duplicate biosample, conflicting label
    # S12: assembly sits ONLY on a row that is outside view A (EUCAST row, no phenotype); two CLSI rows differ only in case/whitespace
    add("S12", None, 2019, "UK", "ciprofloxacin", "CLSI", "Resistant ")
    add("S12", None, 2019, "UK", "ciprofloxacin", "CLSI", "resistant")
    add("S12", "GCA_12", 2019, "UK", "ciprofloxacin", "EUCAST", None)
    # S13: one standard is NULL on a second row; must NOT count as multiple standards
    add("S13", "GCA_13", 2019, "UK", "ciprofloxacin", "CLSI", "resistant")
    add("S13", "GCA_13", 2019, "UK", "ciprofloxacin", None, "resistant")
    add("K1", "GCA_k1", 2018, "India", "meropenem", "CLSI", "resistant", sp="Klebsiella pneumoniae")
    add("K2", "GCA_k2", 2018, "India", "meropenem", "CLSI", "susceptible", sp="Klebsiella pneumoniae")
    add("K3", "", 2018, "India", "meropenem", "CLSI", "susceptible", sp="Klebsiella pneumoniae")      # empty-string assembly: must not count as an assembly
    con.executemany("INSERT INTO t VALUES (" + ",".join(["?"] * 25) + ")", rows)
    con.execute(f"COPY t TO '{path}' (FORMAT PARQUET)")

def test_script(tmp_path):
    pq = tmp_path / "phenotype.parquet"; build(pq)
    cfg = tmp_path / "c.yaml"
    cfg.write_text("pairs:\n  - {species: 'Escherichia coli', antibiotic: 'ciprofloxacin'}\n  - {species: 'Klebsiella pneumoniae', antibiotic: 'meropenem'}\n")
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(ROOT / "scripts/01_inspect_amr_portal.py"), "--release", "synthetic", "--parquet", str(pq),
                        "--config", str(cfg), "--out", str(out), "--min_per_class", "1"], capture_output=True, text=True, cwd=ROOT)
    assert r.returncode == 0, r.stdout[-2000:] + r.stderr[-2000:]
    s = json.loads((out / "inspect_synthetic_summary.json").read_text())
    e = s["pairs"]["Escherichia_coli__ciprofloxacin"]
    assert e["totals"]["n_rows"] == 18 and e["totals"]["n_biosamples"] == 14
    assert e["totals"]["n_rows_missing_assembly"] == 3
    assert e["totals"]["n_assemblies"] == 13                        # GCA_0..9, 11, 12, 13 (S1 repeats GCA_1)
    assert e["label_conflicts"]["n_with_both_resistant_and_susceptible"] == 1
    k = s["pairs"]["Klebsiella_pneumoniae__meropenem"]
    assert k["totals"]["n_biosamples"] == 3
    assert k["totals"]["n_assemblies"] == 2 and k["totals"]["n_rows_missing_assembly"] == 1     # K3 has assembly_ID = ''
    import pandas as pd
    u = pd.read_csv(out / "inspect_synthetic_Escherichia_coli__ciprofloxacin_usability_summary.csv").set_index("pheno_view")
    a = u.loc["A_resistance_phenotype_CLSI_rows"]
    assert (a.phenotype_interpretable_biosamples, a.phenotype_conflicting_biosamples, a.phenotype_binary_eligible) == (12, 1, 11)
    assert (a.phenotype_resistant, a.phenotype_susceptible, a.assembly_listed_binary_eligible) == (7, 4, 11)   # S12 listed via another pair row
    uvw = pd.read_csv(out / "inspect_synthetic_Escherichia_coli__ciprofloxacin_usability_views.csv")
    r = uvw[(uvw.pheno_view == "A_resistance_phenotype_CLSI_rows") & (uvw.value_normalized == "resistant") & (uvw.status == "consistent")].iloc[0]
    assert (r.n_biosamples, r.n_with_assembly_pair_rows, r.n_with_extra_original_spellings, r.n_assembly_in_only_some_pair_rows) == (7, 7, 1, 1)
    b = u.loc["B_resistance_phenotype_EUCAST_rows"]
    assert (b.phenotype_binary_eligible, b.assembly_listed_binary_eligible) == (1, 0)            # S10 has no assembly
    assert u.loc["C_Updated_phenotype_CLSI"].phenotype_resistant == 10
    d = u.loc["D_Updated_phenotype_EUCAST"]
    assert (d.phenotype_binary_eligible, d.assembly_listed_resistant, d.assembly_listed_susceptible) == (2, 1, 0)
    dup = pd.read_csv(out / "inspect_synthetic_Escherichia_coli__ciprofloxacin_duplicate_biosamples.csv").iloc[0]
    assert dup.n_biosamples == 14 and dup.n_biosamples_with_multiple_rows == 3                       # S1, S12, S13
    assert dup.n_with_multiple_nonmissing_normalized_resistance_phenotype == 1                          # only S1; S12 (value + NULL) must not count
    assert dup.n_with_some_missing_and_some_nonmissing_resistance_phenotype == 1                        # S12
    assert dup.n_with_case_or_whitespace_spelling_variants == 1                                          # S12 'Resistant ' vs 'resistant'
    assert dup.n_with_multiple_nonmissing_standards == 1                                                 # S12 (CLSI + EUCAST); S13 (CLSI + NULL) must not count
    assert dup.n_with_some_missing_and_some_nonmissing_standard == 1                                    # S13
    assert dup.n_with_multiple_assemblies == 0
    for name in ["usability_views", "usability_original_strings", "raw_value_inventory", "raw_assembly_label_counts_by_standard", "countries_with_any_class_rows", "disagreement_by_year_CLSI", "disagreement_by_measurement_EUCAST", "disagreement_by_standard_method_CLSI"]:
        assert (out / f"inspect_synthetic_Escherichia_coli__ciprofloxacin_{name}.csv").exists()
    for name in ["totals", "label_disagreement", "missingness", "duplicate_biosamples", "usability_summary"]:
        assert (out / f"inspect_synthetic_Escherichia_coli__ciprofloxacin_{name}.csv").exists()
