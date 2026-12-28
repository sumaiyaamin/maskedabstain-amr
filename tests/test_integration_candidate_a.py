import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from maskedabstain import integration as I

ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("integ_script", ROOT / "scripts" / "11_integrate_candidate_a.py")
script = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(script)

ROW_COLS = ["BioSample_ID", "isolate", "ast_standard", "resistance_phenotype"]


def rows(data):
    return pd.DataFrame(data, columns=ROW_COLS)


def manifest(bs):
    cols = ["BioSample_ID", "phenotype_view", "resistance_phenotype", "assembly_accessions",
            "assembly_accession_count", "assembly_listed", "AST_standard", "MIC_measurement",
            "MIC_measurement_sign", "MIC_units", "country", "ISO_country_code", "geographical_region",
            "publication", "database", "laboratory_typing_method", "platform", "collection_year",
            "isolate", "isolation_source", "isolation_source_category", "SRA_accession",
            "pair_row_count", "CLSI_view_row_count", "in_12_genome_probe", "probe_accessions",
            "linkage_status"]
    recs = []
    for b, label, acc, val, sign, units in bs:
        recs.append([b, "A_resistance_phenotype_CLSI", label, acc, "1" if acc else "0",
                     "True" if acc else "False", "CLSI", val, sign, units, "X", "X", "X", "(missing)",
                     "DB", "broth dilution", "P", "2020", "(missing)", "", "", "SRA" + b, "1", "1", "False", "", "ok"])
    return pd.DataFrame(recs, columns=cols)


def uniq(accs):
    return pd.DataFrame([[a, "1", b, "0", "0", "False", "one_to_one"] for a, b in accs],
                        columns=["assembly_accession", "biosample_count", "biosample_ids",
                                 "resistant_biosamples", "susceptible_biosamples", "in_12_genome_probe",
                                 "mapping_class"])


def test_measurement_type_keeps_censored_and_exact_apart():
    mt = I.measurement_type
    assert mt("<=", "0.5", "mg/L") == "censored"
    assert mt(">", "4", "mg/L") == "censored"
    assert mt("==", "0.5", "mg/L") == "exact"
    assert mt("=", "1", "mm") == "exact"
    assert mt("(missing)", "(missing)", "(missing)") == "no_measurement"
    assert mt("(multiple_values)", "1", "mg/L") == "multiple_values"
    assert mt("~", "1", "mg/L") == "other_sign"


def test_rederive_view_a_rules():
    r = rows([
        ["S1", "i1", "CLSI", "resistant"],
        ["S2", "i2", " clsi ", "Susceptible"],
        ["S3", "i3", "CLSI", "resistant"], ["S3", "i3", "CLSI", "susceptible"],   # conflict
        ["S4", "i4", "CLSI", "intermediate"],                                       # non-binary
        ["S5", "i5", "EUCAST", "resistant"],                                        # wrong standard
        ["S6", "i6", "CLSI", ""],                                                   # empty label
    ])
    got = I.rederive_view_a(r)
    assert dict(zip(got.BioSample_ID, got.label_rederived)) == {"S1": "resistant", "S2": "susceptible"}


def test_integration_flags_and_no_silent_changes():
    mf = manifest([
        ["S2", "susceptible", "GCA_2.1", "0.5", "<=", "mg/L"],
        ["S1", "resistant", "GCA_1.1", "4", "==", "mg/L"],
        ["S3", "resistant", "", "(missing)", "(missing)", "(missing)"],
    ])
    r = rows([
        ["S1", "ISO-A", "CLSI", "resistant"],
        ["S1", "ISO-A", "EUCAST", "susceptible"],      # cross-standard disagreement, flagged only
        ["S2", "ISO-A", "CLSI", "susceptible"],        # same isolate string as S1
        ["S3", "", "CLSI", "resistant"],
    ])
    ua = uniq([("GCA_1.1", "S1"), ("GCA_2.1", "S2")])
    ret = pd.DataFrame([["GCA_1.1", "retrieved", "200", "p", "f", "valid"]],
                       columns=["accession", "outcome", "http_status", "payload_sha256", "fasta_sha256",
                                "fasta_parse_result"])
    out = I.build_integrated(mf, r, ua, ret)
    assert list(out.BioSample_ID) == ["S1", "S2", "S3"]               # deterministic sort
    assert list(out.label_original) == ["resistant", "susceptible", "resistant"]
    assert list(out.y_resistant_view_A) == [1, 0, 1]
    assert list(out.measurement_type) == ["exact", "censored", "no_measurement"]
    assert list(out.is_censored_measurement) == [False, True, False]
    assert list(out.assembly_listed) == [True, True, False]
    assert list(out.retrieval_row_level_evidence) == [True, False, False]   # no evidence invented
    assert list(out.isolate_string_n_biosamples) == [2, 2, 0]
    assert list(out.n_other_rows_disagreeing) == [1, 0, 0]
    assert len(out) == 3                                              # nothing dropped
    audit = I.integration_audit(out, I.rederive_view_a(r), ua)
    assert audit["n_resistant"] == 2 and audit["n_susceptible"] == 1
    assert audit["n_assembly_listed"] == 2 and audit["n_missing_assembly"] == 1
    assert audit["reconciliation_label_mismatches"] == 0
    assert audit["n_with_row_level_retrieval_evidence"] == 1
    assert "NOT_RUN" in audit["qc_status"]


def test_gene_table_match_audit_counts_unmatched_and_duplicates():
    integ = pd.DataFrame({"BioSample_ID": ["S1", "S2", "S3"], "assembly_accession": ["A1", "A2", ""]})
    genes = pd.DataFrame({"asm": ["A1", "A1", "A9", ""], "gene": ["x", "y", "z", "w"]})
    out, a = I.match_gene_table(integ, genes, "asm", "assembly")
    assert list(out.gene_table_n_rows) == [2, 0, 0]                  # duplicates counted, not dropped
    assert a["integrated_biosamples_matched"] == 1
    assert a["integrated_biosamples_unmatched_with_key"] == 1        # S2; S3 has no key
    assert a["gene_table_keys_not_in_candidate_a"] == 1
    assert a["gene_table_rows_with_empty_key"] == 1
    with pytest.raises(KeyError):
        I.match_gene_table(integ, genes, "nope", "assembly")
    with pytest.raises(ValueError):
        I.match_gene_table(integ, genes, "asm", "isolate")


def _write_inputs(tmp_path, mf, r, ua):
    paths = {}
    for name, df in (("manifest", mf), ("all_rows", r), ("ua", ua)):
        p = tmp_path / f"{name}.csv"
        df.to_csv(p, index=False)
        paths[name] = str(p)
    return paths


def _args(paths, out, extra=()):
    return ["--manifest", paths["manifest"], "--all-rows", paths["all_rows"],
            "--unique-assemblies", paths["ua"], "--retrieval-results", "/nonexistent-skip", *extra,
            "--out", str(out)]


def test_script_is_deterministic_and_refuses_overwrite(tmp_path, monkeypatch):
    mf = manifest([["S1", "resistant", "GCA_1.1", "4", "==", "mg/L"],
                   ["S2", "susceptible", "GCA_2.1", "0.5", "<=", "mg/L"]])
    r = rows([["S1", "a", "CLSI", "resistant"], ["S2", "b", "CLSI", "susceptible"]])
    ua = uniq([("GCA_1.1", "S1"), ("GCA_2.1", "S2")])
    paths = _write_inputs(tmp_path, mf, r, ua)
    empty = tmp_path / "ret.csv"
    pd.DataFrame(columns=["accession", "outcome", "http_status", "payload_sha256", "fasta_sha256",
                          "fasta_parse_result"]).to_csv(empty, index=False)

    def run(out):
        a = _args(paths, out)
        a[a.index("/nonexistent-skip")] = str(empty)
        script.main(a)

    run(tmp_path / "o1")
    run(tmp_path / "o2")
    m1 = json.loads((tmp_path / "o1" / "integration_manifest.json").read_text())
    m2 = json.loads((tmp_path / "o2" / "integration_manifest.json").read_text())
    assert m1["outputs"] == m2["outputs"]                             # byte-identical outputs
    with pytest.raises(SystemExit):
        run(tmp_path / "o1")                                          # non-empty dir refused


def test_script_gate_stops_on_reconciliation_mismatch(tmp_path):
    mf = manifest([["S1", "resistant", "GCA_1.1", "4", "==", "mg/L"]])
    r = rows([["S1", "a", "CLSI", "susceptible"]])                    # manifest disagrees with rows
    ua = uniq([("GCA_1.1", "S1")])
    paths = _write_inputs(tmp_path, mf, r, ua)
    empty = tmp_path / "ret.csv"
    pd.DataFrame(columns=["accession", "outcome", "http_status", "payload_sha256", "fasta_sha256",
                          "fasta_parse_result"]).to_csv(empty, index=False)
    a = _args(paths, tmp_path / "bad")
    a[a.index("/nonexistent-skip")] = str(empty)
    with pytest.raises(SystemExit):
        script.main(a)
    assert not (tmp_path / "bad").exists()                            # nothing written


def test_real_committed_artifacts_reconcile_to_recorded_counts(tmp_path):
    gr = ROOT / "results" / "candidate_a_genome_readiness"
    if not (gr / "candidate_a_biosample_manifest.csv").exists():
        pytest.skip("committed Candidate A artifacts absent")
    script.main(["--out", str(tmp_path / "real")])
    a = json.loads((tmp_path / "real" / "integration_audit.json").read_text())
    assert (a["n_integrated_biosamples"], a["n_resistant"], a["n_susceptible"]) == (4364, 987, 3377)
    assert (a["n_assembly_listed"], a["n_assembly_listed_resistant"], a["n_assembly_listed_susceptible"]) == (4093, 891, 3202)
    assert a["n_missing_assembly"] == 271
