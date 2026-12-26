#!/usr/bin/env python3
"""Controlled Candidate A assembly retrieval with resumable, accession-level batches."""

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import os
import pathlib
import socket
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from datetime import datetime, timezone


ROOT = pathlib.Path(__file__).resolve().parents[1]
MAX_RESPONSE_BYTES = 100 * 1024 * 1024
USER_AGENT = "maskedabstain-amr-candidate-a-retrieval/1.0"

ENDPOINTS = [
    (
        "NCBI Datasets v2",
        "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
        "{accession}/download?include_annotation_type=GENOME_FASTA",
    ),
    (
        "ENA Browser API",
        "https://www.ebi.ac.uk/ena/browser/api/fasta/{accession}?download=true",
    ),
]


def load_probe_module():
    spec = importlib.util.spec_from_file_location(
        "assembly_probe", ROOT / "scripts/03_probe_assembly_retrieval.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv_accessions(path, column):
    with pathlib.Path(path).open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames is None or column not in reader.fieldnames:
            raise ValueError(
                f"accession file lacks required column {column!r}; "
                f"found {reader.fieldnames}"
            )
        values = []
        seen = set()
        for row in reader:
            accession = (row.get(column) or "").strip()
            if accession and accession != GCA_PLACEHOLDER and accession not in seen:
                seen.add(accession)
                values.append(accession)
    if not values:
        raise ValueError("accession file contains no usable accession values")
    return values


# Kept separate so accidental placeholder values cannot enter a download URL.
GCA_PLACEHOLDER = ""


def validate_accession(accession):
    value = accession.strip()
    if not (value.startswith("GCA_") or value.startswith("GCF_") or value.startswith("ERA_")):
        raise ValueError(f"unexpected assembly accession format: {value!r}")
    return value


def read_limited(response):
    chunks = []
    size = 0
    content_length = response.headers.get("Content-Length")
    if content_length and content_length.isdigit() and int(content_length) > MAX_RESPONSE_BYTES:
        raise ValueError("response exceeds the 100 MiB limit")
    while True:
        chunk = response.read(64 * 1024)
        if not chunk:
            break
        size += len(chunk)
        if size > MAX_RESPONSE_BYTES:
            raise ValueError("response exceeds the 100 MiB limit")
        chunks.append(chunk)
    return b"".join(chunks)


def resolve_host(host):
    try:
        socket.getaddrinfo(host, 443, type=socket.SOCK_STREAM)
    except socket.gaierror as error:
        return "dns_error", str(error)
    return "resolved", ""


def retry_delay(attempt, base):
    return base * (2 ** max(0, attempt - 1))


def atomic_retain_fasta(retain_dir, accession, fasta):
    retain_dir = pathlib.Path(retain_dir)
    retain_dir.mkdir(parents=True, exist_ok=True)
    destination = retain_dir / f"{accession}.fasta.gz"
    if destination.exists():
        raise FileExistsError(f"refusing to overwrite existing FASTA: {destination}")
    with tempfile.NamedTemporaryFile(
        dir=retain_dir,
        prefix=f".{accession}.",
        suffix=".tmp",
        delete=False,
    ) as temporary_stream:
        temporary = pathlib.Path(temporary_stream.name)
    try:
        with temporary.open("wb") as raw_stream:
            with gzip.GzipFile(fileobj=raw_stream, mode="wb", compresslevel=6) as stream:
                stream.write(fasta)
            raw_stream.flush()
            os.fsync(raw_stream.fileno())
        if destination.exists():
            raise FileExistsError(f"refusing to overwrite existing FASTA: {destination}")
        temporary.replace(destination)
    finally:
        temporary.unlink(missing_ok=True)
    return sha256_file(destination)


def existing_successes(output_dir):
    path = pathlib.Path(output_dir) / "accession_results.csv"
    if not path.is_file():
        return set()
    successes = set()
    with path.open(newline="", encoding="utf-8") as stream:
        for row in csv.DictReader(stream):
            if row.get("outcome") == "retrieved":
                successes.add(row.get("accession", "").strip())
    return successes


def load_existing_attempts(output_dir):
    path = pathlib.Path(output_dir) / "endpoint_attempts.csv"
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def retrieve_one(probe, accession, retry_count, backoff_seconds, throttle_seconds,
                 timeout_seconds, retain_dir, opener=None, sleep_fn=time.sleep,
                 on_attempt=None):
    opener = opener or urllib.request.urlopen
    accession_attempts = []
    for endpoint_name, url_template in ENDPOINTS:
        host = urllib.parse.urlparse(url_template).hostname
        dns_status, dns_error = resolve_host(host)
        attempt = {
            "accession": accession,
            "source_endpoint": endpoint_name,
            "request_url": url_template.format(accession=accession),
            "dns_result": dns_status,
            "http_status": "",
            "downloaded_bytes": 0,
            "payload_sha256": "",
            "fasta_sha256": "",
            "fasta_parse_result": "not_attempted",
            "contigs": "",
            "total_bases": "",
            "n50": "",
            "gc_percent": "",
            "outcome": "dns_unavailable" if dns_status != "resolved" else "",
            "error": dns_error,
            "retry_number": 0,
        }
        if dns_status != "resolved":
            accession_attempts.append(attempt)
            if on_attempt:
                on_attempt(attempt.copy())
            continue

        for attempt_number in range(1, retry_count + 1):
            attempt = {
                **attempt,
                "http_status": "",
                "downloaded_bytes": 0,
                "payload_sha256": "",
                "fasta_sha256": "",
                "fasta_parse_result": "not_attempted",
                "contigs": "",
                "total_bases": "",
                "n50": "",
                "gc_percent": "",
                "outcome": "",
                "error": "",
                "retry_number": attempt_number,
            }
            if throttle_seconds > 0:
                sleep_fn(throttle_seconds)
            request = urllib.request.Request(
                attempt["request_url"],
                headers={
                    "User-Agent": USER_AGENT,
                    "Accept": "application/zip,application/octet-stream,text/plain,*/*",
                },
            )
            try:
                with opener(request, timeout=timeout_seconds) as response:
                    status = response.getcode()
                    attempt["http_status"] = status
                    if status != 200:
                        attempt["outcome"] = "http_error"
                        attempt["error"] = f"unexpected HTTP status {status}"
                        retryable = status == 429 or status >= 500
                    else:
                        payload = read_limited(response)
                        attempt["downloaded_bytes"] = len(payload)
                        attempt["payload_sha256"] = sha256_bytes(payload)
                        try:
                            fasta = probe.fasta_bytes_from_payload(endpoint_name, payload)
                            stats = probe.parse_fasta(fasta)
                            attempt["fasta_sha256"] = sha256_bytes(fasta)
                            attempt.update(stats)
                            attempt["fasta_parse_result"] = "valid"
                            attempt["outcome"] = "retrieved"
                            if retain_dir:
                                atomic_retain_fasta(retain_dir, accession, fasta)
                            retryable = False
                        except (ValueError, OSError, EOFError) as error:
                            attempt["fasta_parse_result"] = "failed"
                            attempt["outcome"] = "invalid_download"
                            attempt["error"] = str(error)
                            retryable = False
            except urllib.error.HTTPError as error:
                attempt["http_status"] = error.code
                attempt["outcome"] = "http_error"
                attempt["error"] = f"HTTP {error.code}: {error.reason}"
                retryable = error.code == 429 or error.code >= 500
            except (urllib.error.URLError, TimeoutError, socket.timeout, OSError) as error:
                attempt["outcome"] = "network_error"
                attempt["error"] = str(error)
                retryable = True

            accession_attempts.append(attempt.copy())
            if on_attempt:
                on_attempt(attempt.copy())
            if attempt["outcome"] == "retrieved":
                break
            if not retryable or attempt_number >= retry_count:
                break
            sleep_fn(retry_delay(attempt_number, backoff_seconds))

        if attempt["outcome"] == "retrieved":
            break

    successful = next(
        (attempt for attempt in accession_attempts if attempt["outcome"] == "retrieved"),
        None,
    )
    if successful:
        return {
            "accession": accession,
            "outcome": "retrieved",
            "source_endpoint": successful["source_endpoint"],
            "dns_result": successful["dns_result"],
            "http_status": successful["http_status"],
            "downloaded_bytes": successful["downloaded_bytes"],
            "payload_sha256": successful["payload_sha256"],
            "fasta_sha256": successful["fasta_sha256"],
            "fasta_parse_result": successful["fasta_parse_result"],
            "contigs": successful["contigs"],
            "total_bases": successful["total_bases"],
            "n50": successful["n50"],
            "gc_percent": successful["gc_percent"],
            "error": "",
        }, accession_attempts

    errors = "; ".join(
        attempt["error"] for attempt in accession_attempts if attempt["error"]
    )
    return {
        "accession": accession,
        "outcome": accession_attempts[-1]["outcome"] if accession_attempts else "not_attempted",
        "source_endpoint": "",
        "dns_result": "; ".join(
            f"{attempt['source_endpoint']}:{attempt['dns_result']}"
            for attempt in accession_attempts
        ),
        "http_status": "; ".join(
            str(attempt["http_status"])
            for attempt in accession_attempts
            if attempt["http_status"] != ""
        ),
        "downloaded_bytes": sum(
            attempt["downloaded_bytes"] for attempt in accession_attempts
        ),
        "payload_sha256": "",
        "fasta_sha256": "",
        "fasta_parse_result": "failed" if any(
            attempt["fasta_parse_result"] == "failed"
            for attempt in accession_attempts
        ) else "not_attempted",
        "contigs": "",
        "total_bases": "",
        "n50": "",
        "gc_percent": "",
        "error": errors,
    }, accession_attempts


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def current_commit():
    import subprocess
    completed = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return completed.stdout.strip() if completed.returncode == 0 else ""


def pilot_storage_estimate(pilot_csv):
    pilot_csv = pathlib.Path(pilot_csv)
    if not pilot_csv.is_file():
        return None
    with pilot_csv.open(newline="", encoding="utf-8") as stream:
        rows = [
            row for row in csv.DictReader(stream)
            if row.get("outcome") == "retrieved"
        ]
    if not rows:
        return None
    byte_values = [int(row["downloaded_bytes"]) for row in rows]
    mean = sum(byte_values) / len(byte_values)
    return {
        "pilot_accessions": len(rows),
        "pilot_download_bytes": sum(byte_values),
        "pilot_mean_download_bytes": round(mean, 2),
        "pilot_min_download_bytes": min(byte_values),
        "pilot_max_download_bytes": max(byte_values),
        "candidate_accession_count": 4093,
        "extrapolated_candidate_payload_bytes_mean": round(mean * 4093),
        "extrapolation_basis": "mean downloaded payload bytes from successful pilot accessions",
        "limitation": "Draft genome size variability and retained-FASTA format are not known; this is not a storage-reserved estimate.",
    }


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Retrieve one controlled Candidate A accession batch; no full download."
    )
    parser.add_argument("--accessions-file", required=True)
    parser.add_argument("--accession-column", default="assembly_accession")
    parser.add_argument("--batch-size", type=int, default=25)
    parser.add_argument("--batch-index", type=int, default=1)
    parser.add_argument("--output-dir")
    parser.add_argument("--retain-fasta-dir")
    parser.add_argument("--retry-count", type=int, default=5)
    parser.add_argument("--backoff-seconds", type=float, default=1.0)
    parser.add_argument("--throttle-seconds", type=float, default=0.25)
    parser.add_argument("--timeout-seconds", type=float, default=30.0)
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--estimate-only", action="store_true")
    parser.add_argument("--pilot-csv")
    args = parser.parse_args(argv)

    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    if args.batch_index < 1:
        parser.error("--batch-index is one-based and must be positive")
    if args.retry_count < 1:
        parser.error("--retry-count must be positive")
    if args.backoff_seconds < 0 or args.throttle_seconds < 0 or args.timeout_seconds <= 0:
        parser.error("retry/throttle values must be nonnegative and timeout positive")

    accessions = [
        validate_accession(accession)
        for accession in read_csv_accessions(args.accessions_file, args.accession_column)
    ]
    start = (args.batch_index - 1) * args.batch_size
    stop = min(start + args.batch_size, len(accessions))
    batch = accessions[start:stop]

    if args.estimate_only:
        estimate = pilot_storage_estimate(args.pilot_csv) if args.pilot_csv else None
        print(json.dumps({
            "accession_count": len(accessions),
            "batch_size": args.batch_size,
            "batch_count": (len(accessions) + args.batch_size - 1) // args.batch_size,
            "pilot_storage": estimate,
        }, indent=2, sort_keys=True))
        return 0
    if not batch:
        parser.error("requested batch is outside the accession list")
    if not args.output_dir:
        parser.error("--output-dir is required when executing a batch")

    output_dir = pathlib.Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    retain_dir = pathlib.Path(args.retain_fasta_dir) if args.retain_fasta_dir else None

    probe = load_probe_module()
    successful = existing_successes(output_dir) if args.resume else set()
    result_rows = []
    if args.resume:
        existing_path = output_dir / "accession_results.csv"
        if existing_path.is_file():
            with existing_path.open(newline="", encoding="utf-8") as stream:
                result_rows = list(csv.DictReader(stream))
    attempt_rows = load_existing_attempts(output_dir) if args.resume else []

    for accession in batch:
        if accession in successful:
            continue
        result, attempts = retrieve_one(
            probe,
            accession,
            retry_count=args.retry_count,
            backoff_seconds=args.backoff_seconds,
            throttle_seconds=args.throttle_seconds,
            timeout_seconds=args.timeout_seconds,
            retain_dir=retain_dir,
        )
        prior = {row["accession"]: row for row in result_rows}
        prior[accession] = result
        result_rows = [prior[key] for key in sorted(prior)]
        attempt_rows.extend(attempts)

    write_csv(
        output_dir / "accession_results.csv",
        [
            "accession", "outcome", "source_endpoint", "dns_result",
            "http_status", "downloaded_bytes", "payload_sha256",
            "fasta_sha256", "fasta_parse_result", "contigs", "total_bases",
            "n50", "gc_percent", "error",
        ],
        result_rows,
    )
    write_csv(
        output_dir / "endpoint_attempts.csv",
        [
            "accession", "source_endpoint", "request_url", "dns_result",
            "http_status", "downloaded_bytes", "payload_sha256",
            "fasta_sha256", "fasta_parse_result", "contigs", "total_bases",
            "n50", "gc_percent", "outcome", "error", "retry_number",
        ],
        attempt_rows,
    )

    retrieved = sum(row["outcome"] == "retrieved" for row in result_rows)
    manifest = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": "retrieved_all" if retrieved == len(result_rows) and result_rows else "partial",
        "repository_commit": current_commit(),
        "script_sha256": sha256_file(pathlib.Path(__file__)),
        "accessions_file": str(pathlib.Path(args.accessions_file)),
        "accession_count_in_file": len(accessions),
        "batch_index": args.batch_index,
        "batch_size": args.batch_size,
        "batch_accessions": batch,
        "retrieved_accessions": retrieved,
        "retried_accessions": args.retry_count,
        "retry_count": args.retry_count,
        "backoff_seconds": args.backoff_seconds,
        "throttle_seconds": args.throttle_seconds,
        "timeout_seconds": args.timeout_seconds,
        "retain_fasta": bool(retain_dir),
        "retain_fasta_dir": str(retain_dir) if retain_dir else "",
        "qc_performed": False,
        "qc_thresholds_applied": False,
    }
    (output_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "batch": f"{args.batch_index}/{(len(accessions)+args.batch_size-1)//args.batch_size}",
        "requested": len(batch),
        "retrieved": retrieved,
        "output_dir": str(output_dir),
    }, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
