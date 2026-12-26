import csv
import gzip
import hashlib
import importlib.util
import json
import pathlib

import pytest


ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "candidate_batch_audit",
    ROOT / "scripts/06_audit_candidate_a_batch.py",
)
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def make_audit_inputs(tmp_path):
    accessions = ["GCA_001.1", "GCA_002.1"]
    accession_list = tmp_path / "accessions.csv"
    write_csv(
        accession_list,
        ["assembly_accession"],
        [{"assembly_accession": accession} for accession in accessions],
    )
    manifest = tmp_path / "run_manifest.json"
    manifest.write_text(json.dumps({
        "batch_index": 1,
        "batch_size": 2,
        "batch_accessions": accessions,
        "qc_performed": False,
        "qc_thresholds_applied": False,
    }), encoding="utf-8")

    retained_dir = tmp_path / "fastas"
    retained_dir.mkdir()
    results = []
    endpoint_attempts = []
    inventory = []
    for index, accession in enumerate(accessions, start=1):
        fasta = f">contig{index}\nACGT\n".encode()
        compressed = gzip.compress(fasta)
        name = f"{accession}.fasta.gz"
        (retained_dir / name).write_bytes(compressed)
        checksum = hashlib.sha256(f"payload-{index}".encode()).hexdigest()
        fasta_checksum = hashlib.sha256(fasta).hexdigest()
        results.append({
            "accession": accession,
            "outcome": "retrieved",
            "http_status": "200",
            "downloaded_bytes": str(index * 100),
            "payload_sha256": checksum,
            "fasta_sha256": fasta_checksum,
            "fasta_parse_result": "valid",
            "error": "",
        })
        endpoint_attempts.append({
            "accession": accession,
            "outcome": "retrieved",
            "http_status": "200",
        })
        inventory.append({
            "filename": name,
            "byte_size": str(len(compressed)),
            "sha256": hashlib.sha256(compressed).hexdigest(),
        })

    results_path = tmp_path / "accession_results.csv"
    write_csv(results_path, list(results[0]), results)
    attempts_path = tmp_path / "endpoint_attempts.csv"
    write_csv(attempts_path, list(endpoint_attempts[0]), endpoint_attempts)
    inventory_path = tmp_path / "fasta_inventory.csv"
    write_csv(inventory_path, list(inventory[0]), inventory)
    return accession_list, manifest, results_path, attempts_path, inventory_path, retained_dir


def run_audit(inputs, retained=True):
    accession_list, manifest, results, attempts, inventory, retained_dir = inputs
    return mod.audit_batch(
        accession_list,
        "assembly_accession",
        manifest,
        results,
        attempts,
        inventory,
        retained_dir if retained else None,
    )


def test_batch_audit_reconciles_records_and_checks_retained_gzip(tmp_path):
    summary = run_audit(make_audit_inputs(tmp_path))
    assert summary["audit_status"] == "passed"
    assert summary["accession_sets_reconciled"]
    assert summary["retrieved_accessions"] == 2
    assert summary["downloaded_payload_bytes"] == 300
    assert summary["retained_fasta_payloads_present_and_verified"]
    assert summary["retained_inventory_rows"] == 2
    assert summary["qc_performed"] is False


def test_batch_audit_rejects_inventory_accession_mismatch(tmp_path):
    inputs = make_audit_inputs(tmp_path)
    inventory = inputs[4]
    write_csv(
        inventory,
        ["filename", "byte_size", "sha256"],
        [{
            "filename": "GCA_999.1.fasta.gz",
            "byte_size": "1",
            "sha256": "a" * 64,
        }],
    )
    with pytest.raises(ValueError, match="inventory does not match"):
        run_audit(inputs, retained=False)


def test_batch_audit_distinguishes_inventory_from_unavailable_payloads(tmp_path):
    summary = run_audit(make_audit_inputs(tmp_path), retained=False)
    assert summary["retained_inventory_rows"] == 2
    assert summary["retained_fasta_payloads_present_and_verified"] is False
