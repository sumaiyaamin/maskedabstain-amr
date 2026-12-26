import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

import pytest


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "candidate_bulk_retrieval",
    ROOT / "scripts/07_retrieve_candidate_a_remaining.py",
)
bulk = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(bulk)

RETRIEVER_SPEC = importlib.util.spec_from_file_location(
    "candidate_batch_retriever",
    ROOT / "scripts/05_retrieve_candidate_a_batches.py",
)
retriever = importlib.util.module_from_spec(RETRIEVER_SPEC)
RETRIEVER_SPEC.loader.exec_module(retriever)


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def setup_run(tmp_path, remaining_count=3):
    accessions = [f"GCA_{index:09d}.1" for index in range(1, 26 + remaining_count)]
    accession_file = tmp_path / "canonical.csv"
    write_csv(
        accession_file,
        ["assembly_accession"],
        [{"assembly_accession": accession} for accession in accessions],
    )
    baseline_fasta_dir = tmp_path / "candidate_a_fastas" / "batch-01"
    baseline_fasta_dir.mkdir(parents=True)
    baseline_results = []
    baseline_inventory = []
    for index, accession in enumerate(accessions[:25], start=1):
        fasta = f">contig_{index}\nACGTACGT\n".encode()
        compressed = gzip.compress(fasta)
        filename = f"{accession}.fasta.gz"
        path = baseline_fasta_dir / filename
        path.write_bytes(compressed)
        baseline_results.append({
            "accession": accession,
            "outcome": "retrieved",
            "http_status": "200",
            "fasta_parse_result": "valid",
            "fasta_sha256": hashlib.sha256(fasta).hexdigest(),
            "error": "",
        })
        baseline_inventory.append({
            "filename": filename,
            "byte_size": len(compressed),
            "sha256": hashlib.sha256(compressed).hexdigest(),
        })
    baseline_results_path = tmp_path / "baseline_results.csv"
    write_csv(
        baseline_results_path,
        list(baseline_results[0]),
        baseline_results,
    )
    baseline_inventory_path = tmp_path / "baseline_inventory.csv"
    write_csv(
        baseline_inventory_path,
        ["filename", "byte_size", "sha256"],
        baseline_inventory,
    )
    baseline_manifest_path = tmp_path / "baseline_manifest.json"
    baseline_manifest_path.write_text(json.dumps({
        "batch_index": 1,
        "batch_size": 25,
        "batch_accessions": accessions[:25],
        "status": "retrieved_all",
    }), encoding="utf-8")
    drive_root = tmp_path / "drive"
    drive_root.mkdir()
    args = {
        "accessions_file": accession_file,
        "accession_column": "assembly_accession",
        "baseline_manifest_path": baseline_manifest_path,
        "baseline_results_path": baseline_results_path,
        "baseline_inventory_path": baseline_inventory_path,
        "baseline_fasta_dir": baseline_fasta_dir,
        "drive_root": drive_root,
        "chunk_size": 2,
        "retry_count": 1,
        "backoff_seconds": 0,
        "throttle_seconds": 0,
        "timeout_seconds": 1,
        "disk_usage_fn": lambda _path: SimpleNamespace(free=10**12),
    }
    return args, accessions, baseline_fasta_dir


def fake_retrieval(accession, retain_dir, on_attempt, outcome="retrieved"):
    fasta = f">{accession}_contig\nACGTACGT\n".encode()
    row = {
        "accession": accession,
        "source_endpoint": "fake",
        "request_url": "https://example.invalid/fake",
        "dns_result": "resolved",
        "http_status": "200" if outcome == "retrieved" else "503",
        "downloaded_bytes": 8,
        "payload_sha256": hashlib.sha256(b"payload").hexdigest(),
        "fasta_sha256": hashlib.sha256(fasta).hexdigest() if outcome == "retrieved" else "",
        "fasta_parse_result": "valid" if outcome == "retrieved" else "not_attempted",
        "contigs": 1 if outcome == "retrieved" else "",
        "total_bases": 8 if outcome == "retrieved" else "",
        "n50": 8 if outcome == "retrieved" else "",
        "gc_percent": 50.0 if outcome == "retrieved" else "",
        "outcome": outcome,
        "error": "" if outcome == "retrieved" else "HTTP 503",
        "retry_number": 1,
    }
    on_attempt(row)
    if outcome == "retrieved":
        retriever.atomic_retain_fasta(retain_dir, accession, fasta)
    return {
        "accession": accession,
        "outcome": outcome,
        "source_endpoint": "fake",
        "http_status": row["http_status"],
        "downloaded_bytes": 8,
        "payload_sha256": row["payload_sha256"],
        "fasta_sha256": row["fasta_sha256"],
        "error": row["error"],
    }, [row]


def test_interruption_recovers_verified_file_and_preserves_batch_one(tmp_path):
    args, accessions, baseline_dir = setup_run(tmp_path)
    baseline_hashes = {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in baseline_dir.glob("*.fasta.gz")
    }
    remaining = accessions[25:]
    calls = []

    def interrupted(*_args, **kwargs):
        accession = _args[1]
        calls.append(accession)
        result, attempts = fake_retrieval(
            accession, kwargs["retain_dir"], kwargs["on_attempt"]
        )
        if accession == remaining[0]:
            raise KeyboardInterrupt
        return result, attempts

    with pytest.raises(KeyboardInterrupt):
        bulk.run_bulk(**args, retrieve_fn=interrupted)

    resumed_calls = []

    def resume(*_args, **kwargs):
        accession = _args[1]
        resumed_calls.append(accession)
        return fake_retrieval(
            accession, kwargs["retain_dir"], kwargs["on_attempt"]
        )

    report = bulk.run_bulk(**args, retrieve_fn=resume)
    assert report["status"] == "complete"
    assert report["batch_1_preserved_and_excluded"] == 25
    assert report["successful_remaining_accessions"] == len(remaining)
    assert report["skipped_accessions_this_run"] >= 1
    assert remaining[0] not in resumed_calls
    assert set(resumed_calls) == set(remaining[1:])
    assert {
        path.name: hashlib.sha256(path.read_bytes()).hexdigest()
        for path in baseline_dir.glob("*.fasta.gz")
    } == baseline_hashes
    statuses = []
    for path in Path(report["log_directory"]).glob("chunk-*/accession_status.csv"):
        statuses.extend(bulk.read_csv(path))
    assert len(statuses) == len(remaining)
    assert {row["accession"] for row in statuses} == set(remaining)


def test_partial_failure_is_persisted_and_resume_does_not_redownload_successes(tmp_path):
    args, accessions, _baseline_dir = setup_run(tmp_path)
    remaining = accessions[25:]
    calls = []

    def first_run(*_args, **kwargs):
        accession = _args[1]
        calls.append(accession)
        return fake_retrieval(
            accession,
            kwargs["retain_dir"],
            kwargs["on_attempt"],
            outcome="network_error" if accession == remaining[0] else "retrieved",
        )

    initial = bulk.run_bulk(**args, retrieve_fn=first_run)
    assert initial["status"] == "partial"
    assert initial["failed_accessions"] == [remaining[0]]
    assert calls == remaining

    retry_calls = []

    def retry_run(*_args, **kwargs):
        accession = _args[1]
        retry_calls.append(accession)
        return fake_retrieval(
            accession, kwargs["retain_dir"], kwargs["on_attempt"]
        )

    resumed = bulk.run_bulk(**args, retrieve_fn=retry_run)
    assert resumed["status"] == "complete"
    assert retry_calls == [remaining[0]]
    assert resumed["skipped_accessions_this_run"] == len(remaining) - 1
    retried_attempts = []
    for path in Path(resumed["log_directory"]).glob("chunk-*/endpoint_attempts.csv"):
        retried_attempts.extend(bulk.read_csv(path))
    assert len(retried_attempts) == len(remaining) + 1
    assert len({row["accession"] for row in retried_attempts}) == len(remaining)


def test_invalid_existing_fasta_is_preserved_and_not_redownloaded(tmp_path):
    args, accessions, _baseline_dir = setup_run(tmp_path, remaining_count=1)
    accession = accessions[25]
    fasta_dir = args["drive_root"] / "candidate_a_fastas" / "remaining" / "chunk-001"
    fasta_dir.mkdir(parents=True)
    bad_file = fasta_dir / f"{accession}.fasta.gz"
    bad_file.write_bytes(b"not gzip")
    original = bad_file.read_bytes()
    calls = []

    def should_not_download(*_args, **_kwargs):
        calls.append(True)
        raise AssertionError("must not overwrite an existing invalid file")

    report = bulk.run_bulk(**args, retrieve_fn=should_not_download)
    assert report["status"] == "partial"
    assert report["failed_accessions"] == [accession]
    assert not calls
    assert bad_file.read_bytes() == original


def test_drive_space_shortage_stops_before_any_retrieval(tmp_path):
    args, accessions, _baseline_dir = setup_run(tmp_path, remaining_count=1)
    args["disk_usage_fn"] = lambda _path: SimpleNamespace(free=1)
    calls = []

    def should_not_download(*_args, **_kwargs):
        calls.append(True)
        raise AssertionError("must stop before network retrieval")

    with pytest.raises(bulk.InsufficientDriveSpace):
        bulk.run_bulk(**args, retrieve_fn=should_not_download)
    assert not calls
    manifest = json.loads(
        (args["drive_root"] / "candidate_a_retrieval" / "remaining-chunk-2"
         / "chunk-001" / "chunk_manifest.json").read_text()
    )
    assert manifest["status"] == "storage_blocked"
