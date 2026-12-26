"""Synthetic parquet tests for the inspection-only censored-MIC analysis."""

import json
import pathlib
import subprocess
import sys

import pytest

duckdb = pytest.importorskip("duckdb")
pandas = pytest.importorskip("pandas")

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "02_inspect_censored_mic.py"
COLS = [
    "BioSample_ID",
    "assembly_ID",
    "species",
    "antibiotic_name",
    "measurement",
    "measurement_sign",
    "measurement_units",
    "resistance_phenotype",
    "Updated_phenotype_CLSI",
    "Updated_phenotype_EUCAST",
    "ast_standard",
    "laboratory_typing_method",
    "platform",
    "database",
    "collection_year",
    "AMR_associated_publications",
]


def _row(biosample, assembly, mic, sign, raw, clsi, eucast, **metadata):
    row = {
        "BioSample_ID": biosample,
        "assembly_ID": assembly,
        "species": "Escherichia coli",
        "antibiotic_name": "ciprofloxacin",
        "measurement": mic,
        "measurement_sign": sign,
        "measurement_units": "mg/L",
        "resistance_phenotype": raw,
        "Updated_phenotype_CLSI": clsi,
        "Updated_phenotype_EUCAST": eucast,
        "ast_standard": "CLSI",
        "laboratory_typing_method": "broth dilution",
        "platform": "platform-1",
        "database": "database-1",
        "collection_year": 2020,
        "AMR_associated_publications": "publication-1",
    }
    row.update(metadata)
    return tuple(row[column] for column in COLS)


def _make_parquet(path):
    connection = duckdb.connect()
    column_sql = ", ".join(
        f'"{column}" {"INTEGER" if column == "collection_year" else "VARCHAR"}'
        for column in COLS
    )
    connection.execute(f"CREATE TABLE observations ({column_sql})")
    rows = [
        _row("B1", "A1", "0.5", "<=", "Susceptible ", "susceptible", "resistant"),
        _row("B2", "A2", "0.5", "==", "susceptible", "susceptible", "intermediate"),
        _row("B3", "A3", "1", "<=", "susceptible", "intermediate", "resistant"),
        _row("B3", "A3", "1.0", "=", "resistant", "resistant", "resistant"),
        _row("B4", None, "0.5", "≤", "susceptible", "susceptible", "intermediate"),
        _row(
            "B4",
            "A4",
            "1",
            "==",
            "susceptible",
            "susceptible",
            "intermediate",
            platform="platform-assembly-only",
        ),
        _row("B4", "A4b", "0.5", "==", "susceptible", "susceptible", "intermediate"),
        _row(
            "B5",
            "A5",
            "0.5",
            "==",
            "susceptible",
            "susceptible",
            "susceptible",
            ast_standard="EUCAST",
        ),
        _row("B6", "A6", "0.5", "<", "susceptible", "susceptible", "resistant"),
        _row("B7", "A7", "1", "<=", None, "resistant", None, platform=None),
        _row("B8", "A8", None, "<=", None, None, None, ast_standard="UNKNOWN"),
        _row("B9", "A9", "not-a-number", "<=", None, None, None, ast_standard="UNKNOWN"),
        _row("B10", "A10", "0.5", "==", "resistant", "resistant", "resistant", measurement_units="mm", ast_standard="UNKNOWN"),
        _row("B11", "A11", "0.5", "<>", None, None, None, ast_standard="UNKNOWN"),
        _row("B12", "A12", "0.25", "<", None, None, None, ast_standard="UNKNOWN"),
        _row(
            "OTHER",
            "AO",
            "0.5",
            "<=",
            "resistant",
            "resistant",
            "resistant",
            species="Klebsiella pneumoniae",
        ),
    ]
    connection.executemany(
        f"INSERT INTO observations VALUES ({','.join('?' for _ in COLS)})", rows
    )
    connection.execute(f"COPY observations TO '{path}' (FORMAT PARQUET)")


def _run(tmp_path):
    parquet = tmp_path / "phenotype.parquet"
    _make_parquet(parquet)
    out = tmp_path / "new-output"
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--parquet",
            str(parquet),
            "--out",
            str(out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 0, result.stdout[-2000:] + result.stderr[-2000:]
    return parquet, out


def test_categories_overlaps_stratification_and_views_are_biosample_aware(tmp_path):
    _, out = _run(tmp_path)
    counts = pandas.read_csv(out / "category_counts.csv").set_index("category")
    assert (counts.loc["le_0.5", ["n_observations", "n_distinct_biosamples"]].tolist()) == [2, 2]
    assert (counts.loc["exact_0.5", ["n_observations", "n_distinct_biosamples"]].tolist()) == [3, 3]
    assert counts.loc["exact_0.5", "n_distinct_assembly_accessions"] == 4
    assert (counts.loc["le_1", ["n_observations", "n_distinct_biosamples"]].tolist()) == [2, 2]
    assert (counts.loc["exact_1", ["n_observations", "n_distinct_biosamples"]].tolist()) == [2, 2]
    assert counts.loc["le_0.5", "n_assembly_listed_biosamples"] == 2
    assert counts.loc["le_0.5", "updated_eucast_resistant"] == 1
    assert counts.loc["le_0.5", "updated_eucast_intermediate"] == 1
    assert counts.loc["exact_1", "raw_vs_updated_eucast_compared"] == 2
    assert counts.loc["exact_1", "raw_vs_updated_eucast_compared_biosamples"] == 2
    assert counts.loc["exact_1", "raw_vs_updated_eucast_disagreements"] == 1
    assert counts.loc["exact_1", "raw_vs_updated_eucast_disagreeing_biosamples"] == 1
    exclusions = pandas.read_csv(out / "measurement_exclusion_summary.csv").set_index("reason")
    assert exclusions.loc["missing_measurement", "n_observations"] == 1
    assert exclusions.loc["malformed_measurement", "n_observations"] == 1
    assert exclusions.loc["non_mg_l_units", "n_observations"] == 1
    assert exclusions.loc["missing_or_unsupported_operator", "n_observations"] == 1
    assert exclusions.loc["valid_mg_l_observation_outside_four_categories", "n_observations"] == 2
    operators = pandas.read_csv(out / "disagreement_by_operator.csv").set_index(
        "operator_group"
    )
    assert operators.loc["all_rows", "n_observations"] == 15
    assert operators.loc["exact_operator", "n_observations"] == 6
    assert operators.loc["censored_operator", "n_observations"] == 8
    assert operators.loc["other_or_missing_operator", "n_observations"] == 1
    mic_operators = pandas.read_csv(out / "disagreement_by_mic_operator.csv").set_index(
        "operator_group"
    )
    assert mic_operators.loc["all_mg_l_rows", "n_observations"] == 14
    assert mic_operators.loc["exact_operator", "n_observations"] == 5
    assert mic_operators.loc["censored_operator", "n_observations"] == 8
    assert mic_operators["measurement_scope"].eq("mg_l_only").all()
    classified = pandas.read_csv(out / "classified_measurement_rows.csv")
    assert classified.loc[classified.BioSample_ID == "B1", "resistance_phenotype"].iloc[0] == "Susceptible "

    overlap = pandas.read_csv(out / "biosample_overlap.csv").set_index(
        ["category_a", "category_b"]
    )
    assert overlap.loc[("le_1", "exact_1"), "n_biosamples_in_both"] == 1
    assert overlap.loc[("le_0.5", "exact_0.5"), "n_biosamples_in_both"] == 1
    assert overlap.loc[("le_0.5", "exact_1"), "n_biosamples_in_both"] == 1

    strata = pandas.read_csv(out / "metadata_stratification.csv")
    assert (
        strata[
            (strata.category == "le_0.5")
            & (strata.metadata_field == "ast_standard")
            & (strata.metadata_value == "clsi")
        ].iloc[0].n_observations
        == 2
    )
    assert set(strata.metadata_field) == {
        "ast_standard",
        "laboratory_typing_method",
        "platform",
        "database",
        "collection_year",
        "AMR_associated_publications",
    }

    views = pandas.read_csv(out / "views_by_category.csv").set_index(
        ["view", "category"]
    )
    assert views.loc[
        ("D_Updated_phenotype_EUCAST", "le_0.5"), "n_biosamples"
    ] == 2
    assert views.loc[
        ("D_Updated_phenotype_EUCAST", "le_0.5"),
        "n_assembly_listed_biosamples",
    ] == 2
    assert views.loc[
        ("D_Updated_phenotype_EUCAST", "le_1"),
        "n_biosamples_with_mixed_measurement_categories",
    ] == 1
    overall = pandas.read_csv(out / "views_overall.csv").set_index("view")
    assert overall.loc[
        "D_Updated_phenotype_EUCAST", "n_binary_eligible_biosamples"
    ] == 5
    view_operator = pandas.read_csv(out / "views_by_operator.csv")
    b10_d = view_operator[
        (view_operator.view == "D_Updated_phenotype_EUCAST")
        & (view_operator.measurement_type == "no_mg_l_measurement")
        & (view_operator.label_status == "resistant")
    ].iloc[0]
    assert b10_d.n_biosamples == 1
    assert b10_d.n_mg_l_observations == 0
    d_censored_target_r = view_operator[
        (view_operator.view == "D_Updated_phenotype_EUCAST")
        & (view_operator.measurement_type == "censored_only")
        & (view_operator.target_interval_exposure == "all_labelled_rows_are_le05_le1")
        & (view_operator.label_status == "resistant")
    ]
    assert d_censored_target_r.iloc[0].n_biosamples == 1
    assert (
        "B5"
        not in set(
            pandas.read_csv(out / "view_biosample_detail.csv").query(
                "view == 'A_resistance_phenotype_CLSI_rows'"
            ).BioSample_ID
        )
    )

    matched = pandas.read_csv(out / "matched_group_summary.csv")
    row = matched[
        (matched.comparison == "le_1_vs_exact_1")
        & (matched.matching_scheme == "core_metadata")
    ].iloc[0]
    assert row.n_common_groups == 1
    assert row.n_rows_excluded_for_missing_match_metadata == 1
    assert row.n_le_1_observations_without_matched_stratum == 0
    assert row.n_exact_1_observations_without_matched_stratum == 1
    summary_text = (out / "summary.json").read_text()

    def reject_nonstandard_constant(value):
        raise ValueError(f"non-standard JSON value: {value}")

    summary = json.loads(summary_text, parse_constant=reject_nonstandard_constant)
    assert summary["pair"]["antibiotic"] == "ciprofloxacin"
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["input_path"] == "phenotype.parquet"
    assert "/tmp/" not in json.dumps(manifest)
    assert (out / "mic_category_raw_vs_updated_eucast.svg").is_file()
    assert (out / "phenotype_view_binary_counts.svg").is_file()


def test_existing_output_is_not_overwritten(tmp_path):
    parquet = tmp_path / "phenotype.parquet"
    _make_parquet(parquet)
    out = tmp_path / "already-existing"
    out.mkdir()
    marker = out / "keep.txt"
    marker.write_text("preserve")
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--parquet",
            str(parquet),
            "--out",
            str(out),
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0
    assert marker.read_text() == "preserve"


def test_ciprofloxacin_thresholds_cannot_be_applied_to_another_pair():
    result = subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--parquet",
            "unused.parquet",
            "--out",
            "unused-output",
            "--antibiotic",
            "meropenem",
        ],
        cwd=ROOT,
        capture_output=True,
        text=True,
    )
    assert result.returncode == 2
    assert "unrecognized arguments: --antibiotic" in result.stderr
