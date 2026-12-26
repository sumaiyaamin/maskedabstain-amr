import importlib.util
import pathlib

import pandas as pd
import pytest


ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "candidate_a", ROOT / "scripts/04_candidate_a_genome_readiness.py"
)
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def synthetic_frame():
    return pd.DataFrame([
        {
            "BioSample_ID": "BS1", "SRA_accession": "SRA1",
            "assembly_ID": "GCA_1", "collection_year": 2020,
            "ISO_country_code": "US", "isolate": "iso1",
            "isolation_source": "urine", "isolation_source_category": "urinary",
            "AMR_associated_publications": "pub1", "ast_standard": " CLSI ",
            "laboratory_typing_method": "broth dilution", "measurement": "1",
            "measurement_sign": "<=", "measurement_units": "mg/L",
            "platform": "platform1", "resistance_phenotype": "resistant",
            "species": " Escherichia coli ", "antibiotic_name": " ciprofloxacin ",
            "country": "United States", "geographical_region": "Americas",
            "database": "NCBI",
        },
        {
            "BioSample_ID": "BS2", "SRA_accession": "SRA2",
            "assembly_ID": "GCA_2", "collection_year": 2021,
            "ISO_country_code": "GB", "isolate": "iso2",
            "isolation_source": "blood", "isolation_source_category": "bloodstream",
            "AMR_associated_publications": None, "ast_standard": "CLSI",
            "laboratory_typing_method": "broth dilution", "measurement": "0.5",
            "measurement_sign": "=", "measurement_units": "mg/L",
            "platform": "platform2", "resistance_phenotype": "susceptible",
            "species": "Escherichia coli", "antibiotic_name": "ciprofloxacin",
            "country": "United Kingdom", "geographical_region": "Europe",
            "database": "PATRIC",
        },
        {
            "BioSample_ID": "BS1", "SRA_accession": "SRA1",
            "assembly_ID": "GCA_1", "collection_year": 2020,
            "ISO_country_code": "US", "isolate": "iso1",
            "isolation_source": "urine", "isolation_source_category": "urinary",
            "AMR_associated_publications": "pub1", "ast_standard": "CLSI",
            "laboratory_typing_method": "broth dilution", "measurement": "1",
            "measurement_sign": "<=", "measurement_units": "mg/L",
            "platform": "platform1", "resistance_phenotype": " Resistant ",
            "species": "escherichia coli", "antibiotic_name": "ciprofloxacin",
            "country": "United States", "geographical_region": "Americas",
            "database": "NCBI",
        },
        {
            "BioSample_ID": "BS3", "SRA_accession": "SRA3",
            "assembly_ID": None, "collection_year": None,
            "ISO_country_code": None, "isolate": None,
            "isolation_source": None, "isolation_source_category": None,
            "AMR_associated_publications": None, "ast_standard": "EUCAST",
            "laboratory_typing_method": None, "measurement": None,
            "measurement_sign": None, "measurement_units": None,
            "platform": None, "resistance_phenotype": "resistant",
            "species": "Escherichia coli", "antibiotic_name": "ciprofloxacin",
            "country": None, "geographical_region": None,
            "database": None,
        },
        {
            "BioSample_ID": "K1", "SRA_accession": "K-SRA",
            "assembly_ID": "GCA_K", "collection_year": 2022,
            "ISO_country_code": "NO", "isolate": "Kiso",
            "isolation_source": "blood", "isolation_source_category": "bloodstream",
            "AMR_associated_publications": "Kpub", "ast_standard": "CLSI",
            "laboratory_typing_method": "broth dilution", "measurement": "2",
            "measurement_sign": "=", "measurement_units": "mg/L",
            "platform": "Kplatform", "resistance_phenotype": "resistant",
            "species": "Klebsiella pneumoniae", "antibiotic_name": "ciprofloxacin",
            "country": "Norway", "geographical_region": "Europe",
            "database": "PATRIC",
        },
        {
            "BioSample_ID": "BSCOMBO", "SRA_accession": "SRA-C",
            "assembly_ID": "GCA_C", "collection_year": 2020,
            "ISO_country_code": "US", "isolate": "iso-c",
            "isolation_source": "urine", "isolation_source_category": "urinary",
            "AMR_associated_publications": "pub-c", "ast_standard": "CLSI",
            "laboratory_typing_method": "broth dilution", "measurement": "1",
            "measurement_sign": "=", "measurement_units": "mg/L",
            "platform": "platform-c", "resistance_phenotype": "resistant",
            "species": "Escherichia coli", "antibiotic_name": "ciprofloxacin-vaborbactam",
            "country": "United States", "geographical_region": "Americas",
            "database": "NCBI",
        },
    ])


def test_exact_filter_and_view_a(tmp_path):
    frame = synthetic_frame()
    parquet = tmp_path / "synthetic.parquet"
    frame.to_parquet(parquet)
    pair, view_a_rows, manifest, assemblies, probe, summary = mod.build_candidate_a(parquet)

    assert len(pair) == 4
    assert set(pair["BioSample_ID"]) == {"BS1", "BS2", "BS3"}
    assert not {"K1"} <= set(pair["BioSample_ID"])
    assert len(view_a_rows) == 3
    assert set(manifest["BioSample_ID"]) == {"BS1", "BS2"}
    assert summary["total_eligible_biosamples"] == 2
    assert (summary["resistant_biosamples"], summary["susceptible_biosamples"]) == (1, 1)
    assert summary["assembly_linked_eligible_biosamples"] == 2
    assert summary["unique_assembly_accessions"] == 2
    assert summary["qc_performed"] is False
    assert summary["lineage_analysis_performed"] is False


def test_no_eucast_mixing_and_original_label_preserved(tmp_path):
    frame = synthetic_frame()
    parquet = tmp_path / "synthetic.parquet"
    frame.to_parquet(parquet)
    pair, view_a_rows, manifest, assemblies, probe, summary = mod.build_candidate_a(parquet)

    assert set(pair["_standard_normalized"]) == {"clsi", "eucast"}
    assert view_a_rows["resistance_phenotype"].isin([" Resistant ", "resistant", "susceptible"]).all()
    assert "BS3" not in set(manifest["BioSample_ID"])


def test_repeated_rows_and_missing_assembly_are_reported(tmp_path):
    frame = synthetic_frame()
    parquet = tmp_path / "synthetic.parquet"
    frame.to_parquet(parquet)
    pair, view_a_rows, manifest, assemblies, probe, summary = mod.build_candidate_a(parquet)

    bs1 = manifest.set_index("BioSample_ID").loc["BS1"]
    assert bs1["pair_row_count"] == 2
    assert bs1["assembly_accessions"] == "GCA_1"
    assert summary["eligible_biosamples_with_multiple_rows"] >= 1


def test_probe_overlap_is_limited_to_actual_manifest(tmp_path):
    frame = synthetic_frame()
    frame.loc[0, "assembly_ID"] = "GCA_003075555.1"
    parquet = tmp_path / "synthetic.parquet"
    frame.to_parquet(parquet)
    pair, view_a_rows, manifest, assemblies, probe, summary = mod.build_candidate_a(parquet)

    assert set(probe["BioSample_ID"]) == {"BS1"}
    assert set(probe["probe_accessions"]) == {"GCA_003075555.1"}
    assert summary["probe_accessions_overlapping_candidate_a"] == 1
