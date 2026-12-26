import csv
import importlib.util
import io
import pathlib
import tempfile
import urllib.error
import zipfile
from unittest.mock import patch

import pytest


ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "candidate_batch",
    ROOT / "scripts/05_retrieve_candidate_a_batches.py",
)
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def synthetic_accessions_csv(path):
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["assembly_accession", "biosample_id"],
        )
        writer.writeheader()
        for index in range(1, 31):
            writer.writerow({
                "assembly_accession": f"GCA_{index:03d}.1",
                "biosample_id": f"BS{index}",
            })


def ncbi_zip(fasta=b">contig\nACGT\n"):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(
            "ncbi_dataset/data/GCA_001.1/GCA_001.1_genomic.fna",
            fasta,
        )
    return stream.getvalue()


class Response(io.BytesIO):
    headers = {}

    def getcode(self):
        return 200


def test_accession_list_is_unique_deduplicated_and_batchable(tmp_path):
    path = tmp_path / "assemblies.csv"
    synthetic_accessions_csv(path)
    accessions = mod.read_csv_accessions(path, "assembly_accession")
    assert len(accessions) == 30
    assert accessions[24] == "GCA_025.1"

    with path.open("a", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["assembly_accession", "biosample_id"],
        )
        writer.writerow({
            "assembly_accession": "GCA_001.1",
            "biosample_id": "duplicate",
        })
    assert mod.read_csv_accessions(path, "assembly_accession") == accessions


def test_unexpected_accession_format_is_rejected():
    with pytest.raises(ValueError, match="unexpected assembly accession format"):
        mod.validate_accession("SAMN123")


def test_pilot_storage_estimate_is_mean_based(tmp_path):
    pilot = tmp_path / "pilot.csv"
    with pilot.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=["accession", "outcome", "downloaded_bytes"],
        )
        writer.writeheader()
        writer.writerow({
            "accession": "GCA_001.1",
            "outcome": "retrieved",
            "downloaded_bytes": "100",
        })
        writer.writerow({
            "accession": "GCA_002.1",
            "outcome": "retrieved",
            "downloaded_bytes": "300",
        })
    estimate = mod.pilot_storage_estimate(pilot)
    assert estimate["pilot_download_bytes"] == 400
    assert estimate["pilot_mean_download_bytes"] == 200
    assert estimate["extrapolated_candidate_payload_bytes_mean"] == 818600
    assert "not a storage-reserved estimate" in estimate["limitation"]


def test_successful_mock_retrieval_records_checksums_and_retains_atomic_fasta(tmp_path):
    probe = mod.load_probe_module()
    payload = ncbi_zip()
    retain_dir = tmp_path / "fastas"

    def resolver(host):
        return "resolved", ""

    def opener(request, timeout):
        assert timeout == 30
        assert "api.ncbi.nlm.nih.gov" in request.full_url
        return Response(payload)

    with patch.object(mod, "resolve_host", resolver):
        result, attempts = mod.retrieve_one(
            probe,
            "GCA_001.1",
            retry_count=2,
            backoff_seconds=0,
            throttle_seconds=0,
            timeout_seconds=30,
            retain_dir=retain_dir,
            opener=opener,
            sleep_fn=lambda _seconds: None,
        )

    assert result["outcome"] == "retrieved"
    assert result["http_status"] == 200
    assert result["downloaded_bytes"] == len(payload)
    assert result["fasta_parse_result"] == "valid"
    assert result["contigs"] == 1
    assert (retain_dir / "GCA_001.1.fasta.gz").is_file()
    assert attempts[0]["payload_sha256"] == result["payload_sha256"]


def test_retryable_http_error_retries_then_reports_http_error():
    probe = mod.load_probe_module()
    def resolver(host):
        return "resolved", ""

    calls = []

    def opener(request, timeout):
        calls.append(timeout)
        raise urllib.error.HTTPError(
            request.full_url,
            503,
            "Service Unavailable",
            {},
            None,
        )

    with patch.object(mod, "resolve_host", resolver):
        result, attempts = mod.retrieve_one(
            probe,
            "GCA_001.1",
            retry_count=2,
            backoff_seconds=0,
            throttle_seconds=0,
            timeout_seconds=30,
            retain_dir=None,
            opener=opener,
            sleep_fn=lambda _seconds: None,
        )

    assert result["outcome"] == "http_error"
    assert len(calls) == 4
    assert len(attempts) == 4
    assert [row["retry_number"] for row in attempts] == [1, 2, 1, 2]


def test_estimate_only_does_not_retrieve(tmp_path):
    accession_file = tmp_path / "assemblies.csv"
    synthetic_accessions_csv(accession_file)
    returncode = mod.main([
        "--accessions-file", str(accession_file),
        "--accession-column", "assembly_accession",
        "--batch-size", "25",
        "--batch-index", "1",
        "--estimate-only",
        "--output-dir", str(tmp_path / "unused"),
    ])
    assert returncode == 0
