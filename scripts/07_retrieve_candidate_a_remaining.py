#!/usr/bin/env python3
"""Resume-safe, Drive-backed retrieval of Candidate A accessions after Batch 1."""

import argparse
import csv
import datetime as dt
import gzip
import hashlib
import importlib.util
import json
import math
import os
import shutil
import tempfile
import uuid
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RESULT_FIELDS = [
    "accession", "status", "source_endpoint", "http_status",
    "downloaded_bytes", "request_attempt_count", "payload_sha256",
    "fasta_sha256", "retained_filename", "retained_bytes",
    "retained_sha256", "updated_at_utc", "error",
]
ATTEMPT_FIELDS = [
    "run_id", "recorded_at_utc", "accession", "source_endpoint",
    "request_url", "dns_result", "http_status", "downloaded_bytes",
    "payload_sha256", "fasta_sha256", "fasta_parse_result", "contigs",
    "total_bases", "n50", "gc_percent", "outcome", "error",
    "retry_number",
]
_PARSE_FASTA = None


class InsufficientDriveSpace(RuntimeError):
    pass


def utc_now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {path}")
        return list(reader)


def read_canonical_accessions(path, column):
    rows = read_csv(path)
    if not rows:
        raise ValueError("canonical accession list contains no rows")
    if column not in rows[0]:
        raise ValueError(f"canonical accession list lacks column {column!r}")
    validator = load_module(
        ROOT / "scripts/05_retrieve_candidate_a_batches.py",
        "candidate_batch_retriever_for_validation",
    ).validate_accession
    accessions = []
    seen = set()
    for row in rows:
        accession = (row.get(column) or "").strip()
        if not accession:
            raise ValueError("canonical accession list contains an empty accession")
        accession = validator(accession)
        if accession in seen:
            raise ValueError(f"canonical accession list contains duplicate {accession}")
        seen.add(accession)
        accessions.append(accession)
    if not accessions:
        raise ValueError("canonical accession list is empty")
    return accessions


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def atomic_write_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        newline="",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
        stream.flush()
        os.fsync(stream.fileno())
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def atomic_write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        dir=path.parent,
        prefix=f".{path.name}.",
        suffix=".tmp",
        delete=False,
    ) as stream:
        temporary = Path(stream.name)
        json.dump(value, stream, indent=2, sort_keys=True)
        stream.write("\n")
        stream.flush()
        os.fsync(stream.fileno())
    try:
        os.replace(temporary, path)
    finally:
        temporary.unlink(missing_ok=True)


def read_baseline(
    canonical_accessions,
    batch_manifest_path,
    results_path,
    inventory_path,
    fasta_dir,
):
    baseline_manifest = json.loads(Path(batch_manifest_path).read_text(encoding="utf-8"))
    batch_size = int(baseline_manifest["batch_size"])
    if baseline_manifest.get("batch_index") != 1 or batch_size != 25:
        raise ValueError("accepted Batch 1 manifest must describe the 25-accession first batch")
    expected = canonical_accessions[:batch_size]
    if baseline_manifest.get("batch_accessions") != expected:
        raise ValueError("Batch 1 manifest does not match the canonical accession-list prefix")

    baseline_results = read_csv(results_path)
    baseline_inventory = read_csv(inventory_path)
    if len(baseline_results) != batch_size:
        raise ValueError("accepted Batch 1 results must contain exactly 25 accession rows")
    result_by_accession = {row.get("accession", "").strip(): row for row in baseline_results}
    if len(result_by_accession) != len(baseline_results):
        raise ValueError("accepted Batch 1 results contain duplicate accessions")
    inventory_by_accession = {}
    for row in baseline_inventory:
        filename = (row.get("filename") or "").strip()
        if not filename.endswith(".fasta.gz"):
            raise ValueError(f"invalid Batch 1 inventory filename: {filename!r}")
        accession = filename[:-len(".fasta.gz")]
        if accession in inventory_by_accession:
            raise ValueError(f"duplicate Batch 1 inventory row: {accession}")
        inventory_by_accession[accession] = row
    expected_set = set(expected)
    if set(result_by_accession) != expected_set or set(inventory_by_accession) != expected_set:
        raise ValueError("accepted Batch 1 result/inventory accessions do not match the canonical prefix")

    for accession in expected:
        result = result_by_accession[accession]
        inventory = inventory_by_accession[accession]
        if (
            result.get("outcome") != "retrieved"
            or result.get("http_status") != "200"
            or result.get("fasta_parse_result") != "valid"
            or result.get("error")
        ):
            raise ValueError(f"accepted Batch 1 record is not a successful retrieval: {accession}")
        path = Path(fasta_dir) / inventory["filename"]
        verify_fasta_file(
            path,
            expected_file_size=int(inventory["byte_size"]),
            expected_file_sha256=inventory["sha256"],
            expected_fasta_sha256=result["fasta_sha256"],
        )
    return {
        "accessions": expected,
        "inventory": inventory_by_accession,
        "results": result_by_accession,
        "manifest": baseline_manifest,
    }


def fasta_parser():
    global _PARSE_FASTA
    if _PARSE_FASTA is None:
        _PARSE_FASTA = load_module(
            ROOT / "scripts/03_probe_assembly_retrieval.py",
            "assembly_probe_for_bulk_retrieval",
        ).parse_fasta
    return _PARSE_FASTA


def verify_fasta_file(
    path,
    expected_file_size=None,
    expected_file_sha256=None,
    expected_fasta_sha256=None,
):
    path = Path(path)
    if not path.is_file():
        raise ValueError(f"retained FASTA is missing: {path}")
    size = path.stat().st_size
    checksum = sha256_file(path)
    if size <= 0:
        raise ValueError(f"retained FASTA is empty: {path}")
    if expected_file_size is not None and size != expected_file_size:
        raise ValueError(f"retained FASTA size mismatch: {path}")
    if expected_file_sha256 and checksum != expected_file_sha256:
        raise ValueError(f"retained FASTA SHA-256 mismatch: {path}")
    with gzip.open(path, "rb") as stream:
        fasta = stream.read()
    if not fasta:
        raise ValueError(f"decompressed FASTA is empty: {path}")
    stats = fasta_parser()(fasta)
    fasta_checksum = hashlib.sha256(fasta).hexdigest()
    if expected_fasta_sha256 and fasta_checksum != expected_fasta_sha256:
        raise ValueError(f"decompressed FASTA SHA-256 mismatch: {path}")
    return {
        "retained_bytes": size,
        "retained_sha256": checksum,
        "fasta_sha256": fasta_checksum,
        "contigs": stats["contigs"],
    }


def load_state(path, fields):
    if not Path(path).is_file():
        return []
    rows = read_csv(path)
    latest = {}
    for row in rows:
        accession = (row.get("accession") or "").strip()
        if not accession:
            raise ValueError(f"state log contains a blank accession: {path}")
        latest[accession] = {field: row.get(field, "") for field in fields}
    return list(latest.values())


def run_bulk(
    accessions_file,
    accession_column,
    baseline_manifest_path,
    baseline_results_path,
    baseline_inventory_path,
    baseline_fasta_dir,
    drive_root,
    chunk_size=100,
    retry_count=5,
    backoff_seconds=1.0,
    throttle_seconds=1.0,
    timeout_seconds=30.0,
    safety_factor=2.0,
    reserve_bytes=0,
    retrieve_fn=None,
    disk_usage_fn=shutil.disk_usage,
):
    drive_root = Path(drive_root)
    if not drive_root.is_dir():
        raise ValueError(f"Drive root is not mounted or does not exist: {drive_root}")
    if chunk_size < 1 or retry_count < 1 or safety_factor < 1 or reserve_bytes < 0:
        raise ValueError("chunk/retry/safety/reserve values are out of range")
    if backoff_seconds < 0 or throttle_seconds < 0 or timeout_seconds <= 0:
        raise ValueError("retry, throttle, or timeout values are out of range")

    canonical = read_canonical_accessions(accessions_file, accession_column)
    baseline = read_baseline(
        canonical,
        baseline_manifest_path,
        baseline_results_path,
        baseline_inventory_path,
        baseline_fasta_dir,
    )
    baseline_accessions = set(baseline["accessions"])
    remaining = [accession for accession in canonical if accession not in baseline_accessions]
    mean_baseline_size = sum(
        int(row["byte_size"]) for row in baseline["inventory"].values()
    ) / len(baseline["inventory"])
    max_baseline_size = max(
        int(row["byte_size"]) for row in baseline["inventory"].values()
    )

    log_root = drive_root / "candidate_a_retrieval" / f"remaining-chunk-{chunk_size}"
    fasta_root = drive_root / "candidate_a_fastas" / "remaining"
    log_root.mkdir(parents=True, exist_ok=True)
    fasta_root.mkdir(parents=True, exist_ok=True)
    run_id = uuid.uuid4().hex
    retriever = load_module(
        ROOT / "scripts/05_retrieve_candidate_a_batches.py",
        "candidate_a_batch_retriever",
    )
    probe = retriever.load_probe_module()
    retrieve_fn = retrieve_fn or retriever.retrieve_one
    chunks = [
        remaining[offset : offset + chunk_size]
        for offset in range(0, len(remaining), chunk_size)
    ]
    run_manifest_path = log_root / "run_manifest.json"
    run_manifest = {
        "created_at_utc": utc_now(),
        "updated_at_utc": utc_now(),
        "run_id": run_id,
        "status": "running",
        "canonical_accession_count": len(canonical),
        "batch_1_preserved_count": len(baseline["accessions"]),
        "batch_1_accessions_excluded": baseline["accessions"],
        "remaining_accession_count": len(remaining),
        "chunk_size": chunk_size,
        "chunk_count": len(chunks),
        "retry_count_per_endpoint": retry_count,
        "safety_factor": safety_factor,
        "drive_reserve_bytes": reserve_bytes,
        "canonical_accession_list_sha256": sha256_file(accessions_file),
        "batch_1_manifest_sha256": sha256_file(baseline_manifest_path),
        "batch_1_results_sha256": sha256_file(baseline_results_path),
        "batch_1_inventory_sha256": sha256_file(baseline_inventory_path),
        "qc_performed": False,
        "taxonomic_verification_performed": False,
        "ast_genome_linkage_performed": False,
        "lineage_validation_performed": False,
    }
    atomic_write_json(run_manifest_path, run_manifest)

    skipped_this_run = 0
    skipped_accessions_this_run = []
    downloaded_bytes_this_run = 0
    storage_checks = []
    failure_messages = []
    verified_accessions = set()
    for chunk_number, accessions in enumerate(chunks, start=1):
        chunk_name = f"chunk-{chunk_number:03d}"
        chunk_log_dir = log_root / chunk_name
        chunk_fasta_dir = fasta_root / chunk_name
        chunk_log_dir.mkdir(parents=True, exist_ok=True)
        chunk_fasta_dir.mkdir(parents=True, exist_ok=True)
        status_path = chunk_log_dir / "accession_status.csv"
        attempts_path = chunk_log_dir / "endpoint_attempts.csv"
        manifest_path = chunk_log_dir / "chunk_manifest.json"
        statuses = load_state(status_path, RESULT_FIELDS)
        status_by_accession = {row["accession"]: row for row in statuses}
        attempt_rows = read_csv(attempts_path) if attempts_path.is_file() else []

        chunk_manifest = {
            "chunk": chunk_number,
            "chunk_accessions": accessions,
            "status": "running",
            "chunk_size": len(accessions),
            "available_bytes_before_chunk": None,
            "estimated_required_bytes": None,
            "safety_factor": safety_factor,
            "started_at_utc": utc_now(),
            "updated_at_utc": utc_now(),
            "successful": 0,
            "failed": 0,
            "retry_count_per_endpoint": retry_count,
            "backoff_seconds": backoff_seconds,
            "throttle_seconds": throttle_seconds,
            "timeout_seconds": timeout_seconds,
        }

        pending = []
        for accession in accessions:
            destination = chunk_fasta_dir / f"{accession}.fasta.gz"
            prior = status_by_accession.get(accession)
            if destination.exists():
                try:
                    checked = verify_fasta_file(
                        destination,
                        expected_file_size=(
                            int(prior["retained_bytes"])
                            if prior and prior.get("retained_bytes")
                            else None
                        ),
                        expected_file_sha256=(
                            prior.get("retained_sha256") if prior else None
                        ),
                        expected_fasta_sha256=(
                            prior.get("fasta_sha256") if prior else None
                        ),
                    )
                except (OSError, EOFError, ValueError) as error:
                    failure = {
                        "accession": accession,
                        "status": "failed",
                        "retained_filename": destination.name,
                        "retained_bytes": destination.stat().st_size,
                        "retained_sha256": sha256_file(destination),
                        "updated_at_utc": utc_now(),
                        "error": f"existing file preserved; integrity check failed: {error}",
                    }
                    status_by_accession[accession] = failure
                    statuses = list(status_by_accession.values())
                    atomic_write_csv(status_path, RESULT_FIELDS, statuses)
                    failure_messages.append(f"{accession}: {failure['error']}")
                    print(f"[{chunk_name}] FAILED (existing file preserved): {accession}", flush=True)
                    continue
                if prior and prior.get("status") == "retrieved":
                    skipped_this_run += 1
                    skipped_accessions_this_run.append(accession)
                else:
                    recovered = {
                        "accession": accession,
                        "status": "retrieved",
                        "source_endpoint": "recovered_existing_file",
                        "http_status": "",
                        "downloaded_bytes": "0",
                        "request_attempt_count": "0",
                        "payload_sha256": "",
                        "fasta_sha256": checked["fasta_sha256"],
                        "retained_filename": destination.name,
                        "retained_bytes": str(checked["retained_bytes"]),
                        "retained_sha256": checked["retained_sha256"],
                        "updated_at_utc": utc_now(),
                        "error": "",
                    }
                    status_by_accession[accession] = recovered
                    statuses = list(status_by_accession.values())
                    atomic_write_csv(status_path, RESULT_FIELDS, statuses)
                    skipped_this_run += 1
                    skipped_accessions_this_run.append(accession)
                verified_accessions.add(accession)
                continue
            pending.append(accession)

        chunk_manifest["successful"] = sum(
            row.get("status") == "retrieved" for row in status_by_accession.values()
            if row.get("accession") in set(accessions)
        )
        chunk_manifest["failed"] = sum(
            row.get("status") == "failed" for row in status_by_accession.values()
            if row.get("accession") in set(accessions)
        )
        chunk_manifest["updated_at_utc"] = utc_now()
        atomic_write_json(manifest_path, chunk_manifest)

        if pending:
            estimated_required = (
                math.ceil(max_baseline_size * len(pending) * safety_factor)
                + reserve_bytes
            )
            try:
                available = disk_usage_fn(drive_root).free
            except OSError as error:
                message = f"unable to read available Drive space: {error}"
                chunk_manifest.update({
                    "status": "storage_check_failed",
                    "error": message,
                    "updated_at_utc": utc_now(),
                })
                atomic_write_json(manifest_path, chunk_manifest)
                run_manifest.update({
                    "status": "storage_check_failed",
                    "updated_at_utc": utc_now(),
                    "last_chunk": chunk_number,
                    "estimated_required_bytes": estimated_required,
                    "storage_check_error": message,
                })
                atomic_write_json(run_manifest_path, run_manifest)
                raise InsufficientDriveSpace(message) from error
            chunk_manifest.update({
                "available_bytes_before_chunk": available,
                "estimated_required_bytes": estimated_required,
                "updated_at_utc": utc_now(),
            })
            storage_checks.append({
                "chunk": chunk_number,
                "available_bytes": available,
                "estimated_required_bytes": estimated_required,
            })
            atomic_write_json(manifest_path, chunk_manifest)
            if available < estimated_required:
                chunk_manifest["status"] = "storage_blocked"
                chunk_manifest["error"] = (
                    f"available {available} bytes is below required "
                    f"{estimated_required} bytes"
                )
                chunk_manifest["updated_at_utc"] = utc_now()
                atomic_write_json(manifest_path, chunk_manifest)
                run_manifest.update({
                    "status": "storage_blocked",
                    "updated_at_utc": utc_now(),
                    "last_chunk": chunk_number,
                    "available_bytes": available,
                    "estimated_required_bytes": estimated_required,
                })
                atomic_write_json(run_manifest_path, run_manifest)
                print(
                    f"STOP: Drive has {available} bytes available; "
                    f"{estimated_required} required before {chunk_name}.",
                    flush=True,
                )
                print(json.dumps({
                    "status": "storage_blocked",
                    "batch_1_preserved_and_excluded": len(baseline["accessions"]),
                    "successful_remaining_accessions": len(verified_accessions),
                    "failed_accessions_so_far": len(failure_messages),
                    "skipped_accessions_this_run": skipped_this_run,
                    "downloaded_payload_bytes_this_run": downloaded_bytes_this_run,
                    "available_bytes": available,
                    "estimated_required_bytes": estimated_required,
                    "estimated_remaining_storage_bytes": math.ceil(
                        (len(remaining) - len(verified_accessions)) * mean_baseline_size
                    ),
                }, indent=2, sort_keys=True), flush=True)
                raise InsufficientDriveSpace(chunk_manifest["error"])

        def persist_attempt(row):
            nonlocal downloaded_bytes_this_run
            persisted = {
                **row,
                "run_id": run_id,
                "recorded_at_utc": utc_now(),
            }
            attempt_rows.append(persisted)
            atomic_write_csv(attempts_path, ATTEMPT_FIELDS, attempt_rows)
            downloaded_bytes_this_run += int(row.get("downloaded_bytes") or 0)

        try:
            for accession in pending:
                in_progress = {
                    "accession": accession,
                    "status": "in_progress",
                    "updated_at_utc": utc_now(),
                    "error": "",
                }
                status_by_accession[accession] = in_progress
                statuses = list(status_by_accession.values())
                atomic_write_csv(status_path, RESULT_FIELDS, statuses)
                result, _new_attempts = retrieve_fn(
                    probe,
                    accession,
                    retry_count=retry_count,
                    backoff_seconds=backoff_seconds,
                    throttle_seconds=throttle_seconds,
                    timeout_seconds=timeout_seconds,
                    retain_dir=chunk_fasta_dir,
                    on_attempt=persist_attempt,
                )
                destination = chunk_fasta_dir / f"{accession}.fasta.gz"
                if result["outcome"] == "retrieved":
                    try:
                        checked = verify_fasta_file(
                            destination,
                            expected_fasta_sha256=result["fasta_sha256"],
                        )
                        status = "retrieved"
                        error = ""
                    except (OSError, EOFError, ValueError) as integrity_error:
                        checked = {}
                        status = "failed"
                        error = f"downloaded FASTA failed retained-file validation: {integrity_error}"
                        failure_messages.append(f"{accession}: {error}")
                else:
                    checked = {}
                    status = "failed"
                    error = result.get("error") or result["outcome"]
                    failure_messages.append(f"{accession}: {error}")
                new_row = {
                    "accession": accession,
                    "status": status,
                    "source_endpoint": result.get("source_endpoint", ""),
                    "http_status": result.get("http_status", ""),
                    "downloaded_bytes": result.get("downloaded_bytes", 0),
                    "request_attempt_count": sum(
                        row.get("accession") == accession for row in attempt_rows
                    ),
                    "payload_sha256": result.get("payload_sha256", ""),
                    "fasta_sha256": result.get("fasta_sha256", ""),
                    "retained_filename": destination.name if destination.exists() else "",
                    "retained_bytes": checked.get("retained_bytes", ""),
                    "retained_sha256": checked.get("retained_sha256", ""),
                    "updated_at_utc": utc_now(),
                    "error": error,
                }
                status_by_accession[accession] = new_row
                statuses = list(status_by_accession.values())
                atomic_write_csv(status_path, RESULT_FIELDS, statuses)
                chunk_manifest["successful"] = sum(
                    row.get("status") == "retrieved"
                    for row in status_by_accession.values()
                    if row.get("accession") in set(accessions)
                )
                chunk_manifest["failed"] = sum(
                    row.get("status") == "failed"
                    for row in status_by_accession.values()
                    if row.get("accession") in set(accessions)
                )
                chunk_manifest["updated_at_utc"] = utc_now()
                atomic_write_json(manifest_path, chunk_manifest)
                if status == "retrieved":
                    verified_accessions.add(accession)
                else:
                    verified_accessions.discard(accession)
                remaining_count = len(set(remaining) - verified_accessions)
                estimated_remaining = math.ceil(remaining_count * mean_baseline_size)
                print(
                    f"[{chunk_name}] {accession}: {status}; "
                    f"chunk {chunk_manifest['successful']}/{len(accessions)} successful; "
                    f"estimated remaining storage {estimated_remaining} bytes",
                    flush=True,
                )
        except KeyboardInterrupt:
            chunk_manifest["status"] = "interrupted"
            chunk_manifest["updated_at_utc"] = utc_now()
            atomic_write_json(manifest_path, chunk_manifest)
            run_manifest.update({
                "status": "interrupted",
                "updated_at_utc": utc_now(),
                "last_chunk": chunk_number,
            })
            atomic_write_json(run_manifest_path, run_manifest)
            raise

        chunk_failures = [
            row for row in status_by_accession.values()
            if row.get("accession") in set(accessions)
            and row.get("status") != "retrieved"
        ]
        chunk_manifest["status"] = "partial" if chunk_failures else "complete"
        chunk_manifest["updated_at_utc"] = utc_now()
        atomic_write_json(manifest_path, chunk_manifest)
        print(
            f"[{chunk_name}] {chunk_manifest['status']}: "
            f"{chunk_manifest['successful']} successful, "
            f"{chunk_manifest['failed']} failed, "
            f"{sum(accession in skipped_accessions_this_run for accession in accessions)} skipped",
            flush=True,
        )

    all_statuses = []
    for chunk_number in range(1, len(chunks) + 1):
        state_path = log_root / f"chunk-{chunk_number:03d}" / "accession_status.csv"
        if state_path.is_file():
            all_statuses.extend(read_csv(state_path))
    successful = verified_accessions | {
        row["accession"] for row in all_statuses
        if row.get("status") == "retrieved"
    }
    failed = sorted(
        row["accession"] for row in all_statuses if row.get("status") == "failed"
    )
    remaining_not_verified = sorted(set(remaining) - successful)
    all_attempt_rows = []
    for chunk_number in range(1, len(chunks) + 1):
        path = log_root / f"chunk-{chunk_number:03d}" / "endpoint_attempts.csv"
        if path.is_file():
            all_attempt_rows.extend(read_csv(path))
    all_downloaded = sum(int(row.get("downloaded_bytes") or 0) for row in all_attempt_rows)
    run_manifest.update({
        "status": "complete" if not remaining_not_verified else "partial",
        "updated_at_utc": utc_now(),
        "successful_remaining_accessions": len(successful),
        "failed_accessions": failed,
        "not_verified_accessions": remaining_not_verified,
        "skipped_accessions_this_run": skipped_this_run,
        "skipped_accession_ids_this_run": skipped_accessions_this_run,
        "downloaded_payload_bytes_this_run": downloaded_bytes_this_run,
        "downloaded_payload_bytes_all_runs": all_downloaded,
        "estimated_remaining_storage_bytes": math.ceil(
            len(remaining_not_verified) * mean_baseline_size
        ),
        "storage_checks": storage_checks,
    })
    atomic_write_json(run_manifest_path, run_manifest)
    report = {
        "status": run_manifest["status"],
        "batch_1_preserved_and_excluded": len(baseline["accessions"]),
        "remaining_accessions": len(remaining),
        "successful_remaining_accessions": len(successful),
        "failed_accessions": failed,
        "not_verified_accessions": remaining_not_verified,
        "skipped_accessions_this_run": skipped_this_run,
        "skipped_accession_ids_this_run": skipped_accessions_this_run,
        "downloaded_payload_bytes_this_run": downloaded_bytes_this_run,
        "downloaded_payload_bytes_all_runs": all_downloaded,
        "estimated_remaining_storage_bytes": run_manifest["estimated_remaining_storage_bytes"],
        "log_directory": str(log_root),
        "fasta_directory": str(fasta_root),
        "failure_messages": failure_messages,
    }
    print(json.dumps(report, indent=2, sort_keys=True), flush=True)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Resume-safe retrieval of every Candidate A accession after verified Batch 1."
    )
    parser.add_argument("--accessions-file", required=True)
    parser.add_argument("--accession-column", default="assembly_accession")
    parser.add_argument(
        "--baseline-manifest",
        default=str(ROOT / "results/candidate_a_retrieval/batch-01/run_manifest.json"),
    )
    parser.add_argument(
        "--baseline-results",
        default=str(ROOT / "results/candidate_a_retrieval/batch-01/accession_results.csv"),
    )
    parser.add_argument(
        "--baseline-inventory",
        default=str(ROOT / "results/candidate_a_retrieval/batch-01/fasta_inventory.csv"),
    )
    parser.add_argument("--baseline-fasta-dir", required=True)
    parser.add_argument("--drive-root", required=True)
    parser.add_argument("--chunk-size", type=int, default=100)
    parser.add_argument("--retry-count", type=int, default=5)
    parser.add_argument("--backoff-seconds", type=float, default=1.0)
    parser.add_argument("--throttle-seconds", type=float, default=1.0)
    parser.add_argument("--timeout-seconds", type=float, default=30.0)
    parser.add_argument("--safety-factor", type=float, default=2.0)
    parser.add_argument("--reserve-bytes", type=int, default=0)
    args = parser.parse_args(argv)
    try:
        report = run_bulk(
            accessions_file=args.accessions_file,
            accession_column=args.accession_column,
            baseline_manifest_path=args.baseline_manifest,
            baseline_results_path=args.baseline_results,
            baseline_inventory_path=args.baseline_inventory,
            baseline_fasta_dir=args.baseline_fasta_dir,
            drive_root=args.drive_root,
            chunk_size=args.chunk_size,
            retry_count=args.retry_count,
            backoff_seconds=args.backoff_seconds,
            throttle_seconds=args.throttle_seconds,
            timeout_seconds=args.timeout_seconds,
            safety_factor=args.safety_factor,
            reserve_bytes=args.reserve_bytes,
        )
    except InsufficientDriveSpace as error:
        print(f"Retrieval stopped safely: {error}")
        return 2
    return 0 if report["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
