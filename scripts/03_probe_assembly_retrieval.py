#!/usr/bin/env python3
"""Probe retrieval and FASTA parsing for the fixed 12-accession Stage 2 sample only."""

import argparse
import csv
import gzip
import hashlib
import http.client
import io
import json
import pathlib
import platform
import socket
import subprocess
import sys
import urllib.error
import urllib.request
import zipfile
from datetime import datetime, timezone


ROOT = pathlib.Path(__file__).resolve().parents[1]
MAX_DOWNLOAD_BYTES = 100 * 1024 * 1024
USER_AGENT = "maskedabstain-amr-stage2-probe/1.0"

SAMPLE = [
    {
        "accession": "GCA_003075555.1",
        "biosample_id": "SAMN07291521",
        "view_class_slots": "E. coli-ciprofloxacin A-R",
    },
    {
        "accession": "GCA_023869885.1",
        "biosample_id": "SAMN26308665",
        "view_class_slots": "E. coli-ciprofloxacin A-S; D-R",
    },
    {
        "accession": "GCA_049208285.1",
        "biosample_id": "SAMN47623301",
        "view_class_slots": "E. coli-ciprofloxacin B-R",
    },
    {
        "accession": "GCA_025831175.1",
        "biosample_id": "SAMN31087217",
        "view_class_slots": "E. coli-ciprofloxacin B-S",
    },
    {
        "accession": "GCA_023882925.1",
        "biosample_id": "SAMN26305165",
        "view_class_slots": "E. coli-ciprofloxacin C-R",
    },
    {
        "accession": "GCA_025528455.1",
        "biosample_id": "SAMN27524964",
        "view_class_slots": "E. coli-ciprofloxacin C-S; D-S",
    },
    {
        "accession": "GCA_022064425.1",
        "biosample_id": "SAMN06438248",
        "view_class_slots": "K. pneumoniae-meropenem A-R",
    },
    {
        "accession": "GCA_022067585.1",
        "biosample_id": "SAMN06438379",
        "view_class_slots": "K. pneumoniae-meropenem A-S",
    },
    {
        "accession": "GCA_043905385.1",
        "biosample_id": "SAMN43765577",
        "view_class_slots": "K. pneumoniae-meropenem B-R",
    },
    {
        "accession": "GCA_021918485.1",
        "biosample_id": "SAMEA8948573",
        "view_class_slots": "K. pneumoniae-meropenem B-S",
    },
    {
        "accession": "GCA_900509165.1",
        "biosample_id": "SAMEA3729873",
        "view_class_slots": "K. pneumoniae-meropenem C-R; D-R",
    },
    {
        "accession": "GCA_900515755.1",
        "biosample_id": "SAMEA3538659",
        "view_class_slots": "K. pneumoniae-meropenem C-S; D-S",
    },
]

ENDPOINTS = [
    {
        "name": "NCBI Datasets v2",
        "host": "api.ncbi.nlm.nih.gov",
        "url": (
            "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/"
            "{accession}/download?include_annotation_type=GENOME_FASTA"
        ),
    },
    {
        "name": "ENA Browser API",
        "host": "www.ebi.ac.uk",
        "url": "https://www.ebi.ac.uk/ena/browser/api/fasta/{accession}?download=true",
    },
]

ATTEMPT_FIELDS = [
    "accession",
    "biosample_id",
    "view_class_slots",
    "source_endpoint",
    "request_url",
    "dns_result",
    "http_status",
    "downloaded_bytes",
    "payload_sha256",
    "fasta_parse_result",
    "contigs",
    "total_bases",
    "n50",
    "gc_percent",
    "outcome",
    "error",
]

RESULT_FIELDS = [
    "accession",
    "biosample_id",
    "view_class_slots",
    "outcome",
    "source_endpoint",
    "dns_result",
    "http_status",
    "downloaded_bytes",
    "sha256",
    "fasta_sha256",
    "fasta_parse_result",
    "contigs",
    "total_bases",
    "n50",
    "gc_percent",
    "error",
]


class DownloadTooLarge(ValueError):
    def __init__(self, message, downloaded_bytes=0, payload=b""):
        super().__init__(message)
        self.downloaded_bytes = downloaded_bytes
        self.payload = payload


class IncompleteResponse(OSError):
    def __init__(self, original_error, payload):
        super().__init__(str(original_error))
        self.original_error = original_error
        self.payload = payload


def resolve_host(host):
    try:
        socket.getaddrinfo(host, 443, type=socket.SOCK_STREAM)
    except socket.gaierror as error:
        return {"result": "dns_error", "error": str(error)}
    return {"result": "resolved", "error": ""}


def parse_fasta(data):
    try:
        text = data.decode("ascii")
    except UnicodeDecodeError as error:
        raise ValueError("FASTA is not ASCII") from error

    lengths = []
    current_length = 0
    has_header = False
    gc_count = 0
    canonical_bases = 0

    for line_number, raw_line in enumerate(text.splitlines(), start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if len(line) == 1:
                raise ValueError(f"empty FASTA header on line {line_number}")
            if has_header:
                if current_length == 0:
                    raise ValueError("FASTA contains an empty sequence")
                lengths.append(current_length)
            has_header = True
            current_length = 0
            continue
        if not has_header:
            raise ValueError(f"sequence before FASTA header on line {line_number}")

        sequence = "".join(line.split()).upper()
        if any(base not in "ABCDEFGHIJKLMNOPQRSTUVWXYZ*.-" for base in sequence):
            raise ValueError(f"invalid sequence character on line {line_number}")
        current_length += len(sequence)
        gc_count += sequence.count("G") + sequence.count("C")
        canonical_bases += sum(sequence.count(base) for base in "ACGT")

    if not has_header:
        raise ValueError("no FASTA records found")
    if current_length == 0:
        raise ValueError("FASTA contains an empty sequence")
    lengths.append(current_length)

    total_bases = sum(lengths)
    half = (total_bases + 1) // 2
    cumulative = 0
    n50 = 0
    for length in sorted(lengths, reverse=True):
        cumulative += length
        if cumulative >= half:
            n50 = length
            break

    return {
        "contigs": len(lengths),
        "total_bases": total_bases,
        "n50": n50,
        "gc_percent": round(100 * gc_count / canonical_bases, 6)
        if canonical_bases
        else "",
    }


def fasta_bytes_from_payload(endpoint_name, payload):
    if endpoint_name == "NCBI Datasets v2":
        try:
            with zipfile.ZipFile(io.BytesIO(payload)) as archive:
                names = [
                    name
                    for name in archive.namelist()
                    if not name.endswith("/")
                    and name.lower().endswith((".fna", ".fa", ".fasta", ".fna.gz"))
                ]
                genomic = [
                    name for name in names if "genomic" in pathlib.PurePosixPath(name).name.lower()
                ]
                candidates = genomic if genomic else names
                if len(candidates) != 1:
                    raise ValueError(
                        f"expected one genome FASTA in NCBI archive; found {len(candidates)}"
                    )
                fasta = archive.read(candidates[0])
                if candidates[0].lower().endswith(".gz"):
                    fasta = gzip.decompress(fasta)
                return fasta
        except zipfile.BadZipFile as error:
            raise ValueError("NCBI response is not a ZIP archive") from error

    if payload.startswith(b"\x1f\x8b"):
        return gzip.decompress(payload)
    return payload


def read_limited(response):
    content_length = response.headers.get("Content-Length", "")
    if content_length.isdigit() and int(content_length) > MAX_DOWNLOAD_BYTES:
        raise DownloadTooLarge(
            f"Content-Length exceeds {MAX_DOWNLOAD_BYTES} byte per-accession limit"
        )

    chunks = []
    size = 0
    while True:
        try:
            chunk = response.read(64 * 1024)
        except (OSError, TimeoutError, http.client.HTTPException) as error:
            payload = b"".join(chunks) + getattr(error, "partial", b"")
            raise IncompleteResponse(error, payload) from error
        if not chunk:
            break
        size += len(chunk)
        if size > MAX_DOWNLOAD_BYTES:
            raise DownloadTooLarge(
                f"response exceeds {MAX_DOWNLOAD_BYTES} byte per-accession limit",
                downloaded_bytes=size,
                payload=b"".join(chunks) + chunk,
            )
        chunks.append(chunk)
    return b"".join(chunks)


def network_error_kind(error):
    reason = error.reason if isinstance(error, urllib.error.URLError) else error
    if isinstance(reason, socket.gaierror):
        return "dns_error"
    if isinstance(reason, (TimeoutError, socket.timeout)):
        return "timeout"
    return "network_error"


def current_commit():
    completed = subprocess.run(
        ["git", "rev-parse", "HEAD"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return completed.stdout.strip() if completed.returncode == 0 else ""


def worktree_dirty():
    completed = subprocess.run(
        ["git", "status", "--porcelain"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    )
    return bool(completed.stdout.strip()) if completed.returncode == 0 else None


def write_csv(path, fields, rows):
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def run_probe(
    output_dir,
    samples=SAMPLE,
    resolver=None,
    opener=None,
    timeout=30,
):
    resolver = resolver or resolve_host
    opener = opener or urllib.request.urlopen
    output_dir = pathlib.Path(output_dir)
    if output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(f"output directory is not empty: {output_dir}")
    output_dir.mkdir(parents=True, exist_ok=True)

    dns_results = {
        endpoint["name"]: resolver(endpoint["host"]) for endpoint in ENDPOINTS
    }
    endpoint_disabled = {}
    results = []
    attempts = []

    for sample in samples:
        accession_attempts = []
        for endpoint in ENDPOINTS:
            name = endpoint["name"]
            url = endpoint["url"].format(accession=sample["accession"])
            dns = dns_results[name]
            attempt = {
                **sample,
                "source_endpoint": name,
                "request_url": url,
                "dns_result": dns["result"],
                "http_status": "",
                "downloaded_bytes": 0,
                "payload_sha256": "",
                "fasta_parse_result": "not_attempted",
                "contigs": "",
                "total_bases": "",
                "n50": "",
                "gc_percent": "",
                "outcome": "",
                "error": dns["error"],
            }

            if dns["result"] != "resolved":
                attempt["outcome"] = "dns_unavailable"
                attempts.append(attempt)
                accession_attempts.append(attempt)
                continue
            if name in endpoint_disabled:
                attempt["outcome"] = "network_disabled"
                attempt["error"] = endpoint_disabled[name]
                attempts.append(attempt)
                accession_attempts.append(attempt)
                continue

            request = urllib.request.Request(
                url,
                headers={
                    "User-Agent": USER_AGENT,
                    "Accept": "application/zip,application/octet-stream,text/plain,*/*",
                },
            )
            try:
                with opener(request, timeout=timeout) as response:
                    attempt["http_status"] = response.getcode()
                    if response.getcode() != 200:
                        attempt["outcome"] = "http_error"
                        attempt["error"] = f"unexpected HTTP status {response.getcode()}"
                    else:
                        payload = read_limited(response)
                        attempt["downloaded_bytes"] = len(payload)
                        attempt["payload_sha256"] = hashlib.sha256(payload).hexdigest()
                        try:
                            fasta = fasta_bytes_from_payload(name, payload)
                            stats = parse_fasta(fasta)
                        except (ValueError, OSError, EOFError) as error:
                            attempt["fasta_parse_result"] = "failed"
                            attempt["outcome"] = "invalid_download"
                            attempt["error"] = str(error)
                        else:
                            attempt["fasta_parse_result"] = "valid"
                            attempt["fasta_sha256"] = hashlib.sha256(fasta).hexdigest()
                            attempt.update(stats)
                            attempt["outcome"] = "retrieved"
            except DownloadTooLarge as error:
                attempt["downloaded_bytes"] = error.downloaded_bytes
                attempt["payload_sha256"] = (
                    hashlib.sha256(error.payload).hexdigest()
                    if error.payload
                    else ""
                )
                attempt["outcome"] = "download_too_large"
                attempt["error"] = str(error)
            except IncompleteResponse as error:
                attempt["downloaded_bytes"] = len(error.payload)
                attempt["payload_sha256"] = (
                    hashlib.sha256(error.payload).hexdigest()
                    if error.payload
                    else ""
                )
                attempt["outcome"] = network_error_kind(error.original_error)
                attempt["error"] = str(error)
                endpoint_disabled[name] = attempt["error"]
            except urllib.error.HTTPError as error:
                attempt["http_status"] = error.code
                attempt["outcome"] = "http_error"
                attempt["error"] = f"HTTP {error.code}: {error.reason}"
                if error.code == 429 or error.code >= 500:
                    endpoint_disabled[name] = attempt["error"]
            except (urllib.error.URLError, TimeoutError, socket.timeout, OSError) as error:
                attempt["outcome"] = network_error_kind(error)
                attempt["error"] = str(error)
                endpoint_disabled[name] = attempt["error"]
            attempts.append(attempt)
            accession_attempts.append(attempt)
            if attempt["outcome"] == "retrieved":
                break

        successful = next(
            (attempt for attempt in accession_attempts if attempt["outcome"] == "retrieved"),
            None,
        )
        total_downloaded = sum(
            int(attempt["downloaded_bytes"]) for attempt in accession_attempts
        )
        http_statuses = [
            str(attempt["http_status"])
            for attempt in accession_attempts
            if attempt["http_status"] != ""
        ]
        if successful:
            outcome = "retrieved"
            error_text = ""
            dns_text = dns_results[successful["source_endpoint"]]["result"]
            source_endpoint = successful["source_endpoint"]
        else:
            dns_values = [value["result"] for value in dns_results.values()]
            outcome = (
                "dns_unavailable"
                if all(value != "resolved" for value in dns_values)
                else "not_retrieved"
            )
            error_text = "; ".join(
                attempt["error"]
                for attempt in accession_attempts
                if attempt["error"]
            )
            dns_text = "; ".join(
                f"{name}: {value['result']}"
                for name, value in dns_results.items()
            )
            source_endpoint = ""

        result = {
            **sample,
            "outcome": outcome,
            "source_endpoint": source_endpoint,
            "dns_result": dns_text,
            "http_status": http_statuses[-1] if http_statuses else "",
            "downloaded_bytes": total_downloaded,
            "sha256": successful["payload_sha256"] if successful else "",
            "fasta_sha256": successful.get("fasta_sha256", "") if successful else "",
            "fasta_parse_result": (
                "valid"
                if successful
                else (
                    "failed"
                    if any(
                        attempt["fasta_parse_result"] == "failed"
                        for attempt in accession_attempts
                    )
                    else "not_attempted"
                )
            ),
            "contigs": successful.get("contigs", "") if successful else "",
            "total_bases": successful.get("total_bases", "") if successful else "",
            "n50": successful.get("n50", "") if successful else "",
            "gc_percent": successful.get("gc_percent", "") if successful else "",
            "error": error_text,
        }
        results.append(result)

    write_csv(output_dir / "endpoint_attempts.csv", ATTEMPT_FIELDS, attempts)
    write_csv(output_dir / "accession_results.csv", RESULT_FIELDS, results)

    retrieved = sum(result["outcome"] == "retrieved" for result in results)
    if retrieved == len(results):
        run_status = "retrieved_all"
    elif retrieved:
        run_status = "partial"
    elif all(
        value["result"] != "resolved" for value in dns_results.values()
    ):
        run_status = "dns_unavailable"
    else:
        run_status = "not_retrieved"

    script_hash = hashlib.sha256(pathlib.Path(__file__).read_bytes()).hexdigest()
    manifest = {
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "status": run_status,
        "repository_commit": current_commit(),
        "worktree_dirty": worktree_dirty(),
        "retrieved_accessions": retrieved,
        "script_sha256": script_hash,
        "python_version": sys.version,
        "platform": platform.platform(),
        "sample_size": len(samples),
        "sample_accessions": [sample["accession"] for sample in samples],
        "endpoint_dns": dns_results,
        "maximum_response_bytes_per_accession": MAX_DOWNLOAD_BYTES,
        "qc_performed": False,
        "output_files": ["accession_results.csv", "endpoint_attempts.csv"],
    }
    (output_dir / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Probe the fixed 12-accession Stage 2 sample; does not run QC."
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        type=pathlib.Path,
        help="new or empty directory for CSV results and run manifest",
    )
    parser.add_argument("--timeout", type=float, default=30)
    args = parser.parse_args(argv)
    if args.timeout <= 0:
        parser.error("--timeout must be positive")

    manifest = run_probe(args.output_dir, timeout=args.timeout)
    print(
        f"Probe status: {manifest['status']}; "
        f"retrieved {manifest['retrieved_accessions']}/{manifest['sample_size']} accessions."
    )
    print(f"Results: {args.output_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
