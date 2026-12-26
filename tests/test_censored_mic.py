"""Synthetic test for scripts/02_inspect_censored_mic.py (needs duckdb; skipped otherwise). Expected values are hand-derived from SYN_ROWS."""
import pathlib, subprocess, sys
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]
COLS = ["BioSample_ID", "SRA_accession", "assembly_ID", "collection_year", "country", "species", "antibiotic_name", "ast_standard", "laboratory_typing_method",
        "measurement", "measurement_sign", "measurement_units", "resistance_phenotype", "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST", "used_ECOFF",
        "AMR_associated_publications", "database", "platform"]
EC, CP = "Escherichia coli", "ciprofloxacin"


def row(b, asm, yr, pub, sign, meas, raw, eu, cl, sp=EC, ab=CP, units="mg/L", std="CLSI"):
    return (b, "SRR" + b, asm, yr, "Norway", sp, ab, std, "broth dilution", meas, sign, units if meas is not None else None, raw, cl, eu, None, pub, "db1", "plat1")


SYN_ROWS = [
    row("B1", "A1", 2020, "P1", "<=", "0.5", "susceptible", "resistant", None),
    row("B2", "A2", 2020, "P1", "<=", "0.5", "susceptible", "resistant", None),
    row("B3", None, 2019, "P2", "<=", "1", "susceptible", "resistant", None),
    row("B4", "A4", 2019, "P2", "<=", "0.5", "susceptible", "susceptible", "susceptible"),
    row("B5", "A5", 2020, "P1", "==", "0.5", "susceptible", "intermediate", "intermediate"),
    row("B6", "A6", 2018, "P3", ">", "4", "resistant", "resistant", "resistant"),
    row("B7", "A7", 2018, "P3", "==", "0.015", "susceptible", "susceptible", "susceptible"),
    row("B8", "A8", 2018, "P3", None, None, "resistant", "resistant", None),
    row("B9", "A9", 2020, "P1", "<=", "0.5", "susceptible", "resistant", None),
    row("B9", "A9", 2020, "P1", "==", "8", "resistant", "resistant", None),
    row("K1", "AK", 2020, "P1", "<=", "0.5", "susceptible", "resistant", None, sp="Klebsiella pneumoniae"),   # other species: must be ignored
]


def test_censored_mic_script(tmp_path):
    duckdb = pytest.importorskip("duckdb"); pd = pytest.importorskip("pandas")
    pq = tmp_path / "syn.parquet"; con = duckdb.connect()
    con.execute("CREATE TABLE t (" + ", ".join(f"{c} {'INTEGER' if c == 'collection_year' else 'VARCHAR'}" for c in COLS) + ")")
    con.executemany(f"INSERT INTO t VALUES ({','.join('?' * len(COLS))})", SYN_ROWS)
    con.execute(f"COPY t TO '{pq}' (FORMAT PARQUET)")
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, str(ROOT / "scripts/02_inspect_censored_mic.py"), "--parquet", str(pq), "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-2000:]
    rd = lambda n: pd.read_csv(out / f"censored_mic_{n}.csv", keep_default_na=False)

    sc = rd("schema_columns"); assert "Updated_phenotype_EUCAST" in set(sc.column_name)
    assert not sc.set_index("column_name").loc["Updated_phenotype_EUCAST", "name_suggests_breakpoint_info"]
    assert sc.set_index("column_name").loc["ast_standard", "name_suggests_breakpoint_info"]            # name contains 'standard' (a flag on the NAME only)

    ex = rd("rows_le05_le1")                                                                           # r1, r2, r3, r4 and B9's '<=0.5' row; K1 excluded (other species)
    assert sorted(ex.BioSample_ID) == ["B1", "B2", "B3", "B4", "B9"]
    assert dict(zip(ex.BioSample_ID, ex.eucast_disagrees)) == {"B1": 1, "B2": 1, "B3": 1, "B4": 0, "B9": 1}

    mx = rd("operator_value_matrix").set_index(["op_class", "mic_numeric"])
    m = mx.loc[("capped_le", 0.5)]; assert (m.n_rows, m.updated_eucast_R, m.updated_eucast_S, m.updated_clsi_missing, m.raw_S) == (4, 3, 1, 3, 4)
    m = mx.loc[("exact", 0.5)]; assert (m.n_rows, m.updated_eucast_I, m.updated_clsi_I) == (1, 1, 1)

    ov = rd("censoring_effect_overall").set_index(["updated_field", "subset"])
    exp = {("EUCAST", "all_rows"): (10, 5), ("EUCAST", "exact_only"): (3, 1), ("EUCAST", "censored_only"): (6, 4), ("EUCAST", "no_sign"): (1, 0),
           ("EUCAST", "le05_le1_only"): (5, 4), ("EUCAST", "all_excluding_le05_le1"): (5, 1), ("EUCAST", "all_excluding_censored"): (4, 1),
           ("CLSI", "all_rows"): (4, 1), ("CLSI", "exact_only"): (2, 1), ("CLSI", "censored_only"): (2, 0)}
    for k, v in exp.items():
        assert (int(ov.loc[k, "n_compared"]), int(ov.loc[k, "n_disagree"])) == v, k

    vw = rd("view_biosamples_by_measurement_type"); vw = vw[vw.pheno_view == "D_Updated_phenotype_EUCAST"].set_index(["measurement_type", "le05_le1_exposure", "label"])
    expv = {("censored_only", "all_labelled_rows_are_le05_le1", "resistant"): (3, 2), ("censored_only", "all_labelled_rows_are_le05_le1", "susceptible"): (1, 1),
            ("exact_only", "none", "intermediate"): (1, 1), ("censored_only", "none", "resistant"): (1, 1), ("exact_only", "none", "susceptible"): (1, 1),
            ("no_measurement_sign_or_other", "none", "resistant"): (1, 1), ("censored_and_exact", "some_labelled_rows_are_le05_le1", "resistant"): (1, 1)}
    assert set(vw.index) == set(expv)
    for k, v in expv.items():
        assert (int(vw.loc[k, "n_biosamples"]), int(vw.loc[k, "n_assembly_listed"])) == v, k
    assert len(rd("eucast_disagreement_concentration")) >= 1 and len(rd("sign_inventory")) >= 1
