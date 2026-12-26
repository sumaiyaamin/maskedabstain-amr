#!/usr/bin/env python3
"""Audit batch retrieval logs and retained FASTA inventory without downloading."""

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
FASTA_NAME_RE = re.compile(r"^(GCA_[0-9]+\.[0-9]+)\.fasta\.gz$")


def read_csv(path):
    with Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            raise ValueError(f"CSV has no header: {path}")
        return reader.fieldnames, list(reader)


def read_accessions(path, column):
    fields, rows = read_csv(path)
    if column not in fields:
        raise ValueError(f"accession list missing column {column!r}")
    accessions = [(row.get(column) or "").strip() for row in rows]
    accessions = [value for value in accessions if value]
    if len(accessions) != len(set(accessions)):
        raise ValueError("accession list contains duplicate accessions")
    return accessions


def sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def probe_parser():
    spec = importlib.util.spec_from_file_location(
        "assembly_probe", ROOT / "scripts/03_probe_assembly_retrieval.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.parse_fasta


def audit_batch(
    accession_list_path,
    accession_column,
    batch_manifest_path,
    accession_results_path,
    endpoint_attempts_path,
    fasta_inventory_path,
    retained_fasta_dir=None,
    source_bundle_sha256=None,
):
    candidate_accessions = read_accessions(accession_list_path, accession_column)
    batch_manifest = json.loads(Path(batch_manifest_path).read_text(encoding="utf-8"))
    batch_size = int(batch_manifest["batch_size"])
    batch_index = int(batch_manifest["batch_index"])
    if batch_size < 1 or batch_index < 1:
        raise ValueError("batch size and one-based batch index must be positive")
    start = (batch_index - 1) * batch_size
    expected = candidate_accessions[start : start + batch_size]
    declared = batch_manifest.get("batch_accessions", [])
    if expected != declared:
        raise ValueError("batch manifest accession order differs from candidate list slice")

    result_fields, results = read_csv(accession_results_path)
    required_result_fields = {
        "accession", "outcome", "http_status", "downloaded_bytes",
        "payload_sha256", "fasta_sha256", "fasta_parse_result", "error",
    }
    missing = required_result_fields.difference(result_fields)
    if missing:
        raise ValueError(f"accession results missing fields: {sorted(missing)}")
    result_accessions = [row["accession"].strip() for row in results]
    if len(result_accessions) != len(set(result_accessions)):
        raise ValueError("accession results contain duplicate accessions")
    if set(result_accessions) != set(expected):
        raise ValueError("accession result set does not match the declared batch")

    endpoint_fields, endpoint_attempts = read_csv(endpoint_attempts_path)
    required_attempt_fields = {"accession", "outcome", "http_status"}
    missing = required_attempt_fields.difference(endpoint_fields)
    if missing:
        raise ValueError(f"endpoint attempts missing fields: {sorted(missing)}")
    attempt_accessions = {row["accession"].strip() for row in endpoint_attempts}
    if attempt_accessions != set(expected):
        raise ValueError("endpoint attempts do not cover exactly the declared batch")

    _, inventory = read_csv(fasta_inventory_path)
    inventory_accessions = {}
    for row in inventory:
        match = FASTA_NAME_RE.fullmatch((row.get("filename") or "").strip())
        if not match:
            raise ValueError(f"invalid FASTA inventory filename: {row.get('filename')!r}")
        accession = match.group(1)
        if accession in inventory_accessions:
            raise ValueError(f"duplicate inventory accession: {accession}")
        try:
            byte_size = int(row["byte_size"])
        except (KeyError, TypeError, ValueError) as error:
            raise ValueError(f"invalid byte size for {accession}") from error
        checksum = (row.get("sha256") or "").strip()
        if byte_size <= 0 or not SHA256_RE.fullmatch(checksum):
            raise ValueError(f"invalid inventory size or SHA-256 for {accession}")
        inventory_accessions[accession] = {
            "filename": row["filename"],
            "byte_size": byte_size,
            "sha256": checksum.lower(),
        }
    if set(inventory_accessions) != set(expected):
        raise ValueError("retained FASTA inventory does not match the declared batch")

    failures = [
        row for row in results
        if row["outcome"] != "retrieved"
        or row["http_status"] != "200"
        or row["fasta_parse_result"] != "valid"
        or bool(row["error"])
        or not SHA256_RE.fullmatch(row["payload_sha256"])
        or not SHA256_RE.fullmatch(row["fasta_sha256"])
    ]
    endpoint_failures = [
        row for row in endpoint_attempts
        if row["outcome"] not in {"retrieved"}
    ]
    if failures:
        raise ValueError(
            "batch contains failed/incomplete accession results: "
            + ", ".join(row["accession"] for row in failures)
        )

    retained_payloads_verified = False
    retained_payload_checks = []
    if retained_fasta_dir is not None:
        directory = Path(retained_fasta_dir)
        parser = probe_parser()
        for accession, record in sorted(inventory_accessions.items()):
            payload_path = directory / record["filename"]
            if not payload_path.is_file():
                raise ValueError(f"retained FASTA is missing: {payload_path}")
            actual_size = payload_path.stat().st_size
            actual_sha = sha256_file(payload_path)
            if actual_size != record["byte_size"] or actual_sha != record["sha256"]:
                raise ValueError(f"retained FASTA inventory mismatch: {payload_path.name}")
            with gzip.open(payload_path, "rb") as stream:
                fasta = stream.read()
            stats = parser(fasta)
            result = next(row for row in results if row["accession"] == accession)
            if hashlib.sha256(fasta).hexdigest() != result["fasta_sha256"]:
                raise ValueError(f"FASTA checksum differs from retrieval log: {accession}")
            retained_payload_checks.append({
                "accession": accession,
                "file_bytes": actual_size,
                "file_sha256": actual_sha,
                "fasta_bytes": len(fasta),
                "fasta_parse": "valid",
                "parsed_contigs": stats["contigs"],
            })
        retained_payloads_verified = True

    total_downloaded = sum(int(row["downloaded_bytes"]) for row in results)
    total_retained = sum(item["byte_size"] for item in inventory_accessions.values())
    return {
        "audit_status": "passed",
        "batch_index": batch_index,
        "batch_size": batch_size,
        "candidate_accession_list_count": len(candidate_accessions),
        "batch_accessions_count": len(expected),
        "retrieved_accessions": len(results),
        "endpoint_attempt_rows": len(endpoint_attempts),
        "retained_inventory_rows": len(inventory),
        "accession_sets_reconciled": True,
        "successful_http_200": len(results),
        "valid_fasta_parse_logged": len(results),
        "accession_failures": len(failures),
        "endpoint_nonretrieved_attempts": len(endpoint_failures),
        "logged_errors": sum(bool(row["error"]) for row in results),
        "downloaded_payload_bytes": total_downloaded,
        "retained_compressed_fasta_bytes_inventory": total_retained,
        "mean_retained_fasta_bytes": total_retained / len(inventory_accessions),
        "minimum_retained_fasta_bytes": min(
            item["byte_size"] for item in inventory_accessions.values()
        ),
        "maximum_retained_fasta_bytes": max(
            item["byte_size"] for item in inventory_accessions.values()
        ),
        "retained_inventory_sha256_unique": len({
            item["sha256"] for item in inventory_accessions.values()
        }),
        "retained_fasta_payloads_present_and_verified": retained_payloads_verified,
        "retained_fasta_checks": retained_payload_checks,
        "qc_performed": bool(batch_manifest.get("qc_performed", False)),
        "qc_thresholds_applied": bool(batch_manifest.get("qc_thresholds_applied", False)),
        "candidate_accessions_sha256": sha256_file(accession_list_path),
        "batch_manifest_sha256": sha256_file(batch_manifest_path),
        "accession_results_sha256": sha256_file(accession_results_path),
        "endpoint_attempts_sha256": sha256_file(endpoint_attempts_path),
        "fasta_inventory_sha256": sha256_file(fasta_inventory_path),
        "source_bundle_sha256": source_bundle_sha256,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--accession-list", required=True)
    parser.add_argument("--accession-column", default="assembly_accession")
    parser.add_argument("--batch-manifest", required=True)
    parser.add_argument("--accession-results", required=True)
    parser.add_argument("--endpoint-attempts", required=True)
    parser.add_argument("--fasta-inventory", required=True)
    parser.add_argument("--retained-fasta-dir")
    parser.add_argument("--source-bundle-sha256")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    summary = audit_batch(
        accession_list_path=args.accession_list,
        accession_column=args.accession_column,
        batch_manifest_path=args.batch_manifest,
        accession_results_path=args.accession_results,
        endpoint_attempts_path=args.endpoint_attempts,
        fasta_inventory_path=args.fasta_inventory,
        retained_fasta_dir=args.retained_fasta_dir,
        source_bundle_sha256=args.source_bundle_sha256,
    )
    Path(args.output).write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
