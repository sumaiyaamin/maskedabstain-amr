import csv
import hashlib
import importlib.util
import io
import pathlib
import zipfile

import pytest


ROOT = pathlib.Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "assembly_probe", ROOT / "scripts/03_probe_assembly_retrieval.py"
)
mod = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mod)


def fasta_bytes():
    return b">contig-1\nACGT\n>contig-2\nGGGNNN\n"


def zip_payload(fasta):
    stream = io.BytesIO()
    with zipfile.ZipFile(stream, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr(
            "ncbi_dataset/data/GCA_003075555.1/GCA_003075555.1_genomic.fna",
            fasta,
        )
    return stream.getvalue()


def test_parse_fasta_reports_basic_assembly_statistics():
    stats = mod.parse_fasta(fasta_bytes())
    assert stats == {
        "contigs": 2,
        "total_bases": 10,
        "n50": 6,
        "gc_percent": round(100 * 5 / 7, 6),
    }


@pytest.mark.parametrize(
    "fasta",
    [
        b"ACGT\n",
        b">empty\n>next\nACGT\n",
        b">bad\nACG1\n",
        b"not ascii: \xff\n",
    ],
)
def test_parse_fasta_rejects_malformed_records(fasta):
    with pytest.raises(ValueError):
        mod.parse_fasta(fasta)


def test_extract_ncbi_archive_fasta():
    fasta = fasta_bytes()
    assert mod.fasta_bytes_from_payload(
        "NCBI Datasets v2", zip_payload(fasta)
    ) == fasta
    with pytest.raises(ValueError, match="not a ZIP"):
        mod.fasta_bytes_from_payload("NCBI Datasets v2", b"not a zip")


def test_dns_failure_is_recorded_without_per_accession_network_retries(
    tmp_path, monkeypatch
):
    def resolver(_host):
        return {"result": "dns_error", "error": "temporary resolution failure"}

    def should_not_open(*_args, **_kwargs):
        pytest.fail("HTTP request must not be attempted after DNS preflight failure")

    monkeypatch.setattr(mod, "resolve_host", resolver)
    monkeypatch.setattr(mod.urllib.request, "urlopen", should_not_open)
    output = tmp_path / "probe"
    manifest = mod.run_probe(output, samples=mod.SAMPLE[:1])

    assert manifest["status"] == "dns_unavailable"
    with (output / "accession_results.csv").open(newline="") as source:
        result = next(csv.DictReader(source))
    assert result["outcome"] == "dns_unavailable"
    assert result["downloaded_bytes"] == "0"
    assert result["sha256"] == ""
    assert result["fasta_parse_result"] == "not_attempted"

    with (output / "endpoint_attempts.csv").open(newline="") as source:
        attempts = list(csv.DictReader(source))
    assert len(attempts) == 2
    assert {row["outcome"] for row in attempts} == {"dns_unavailable"}


def test_successful_ncbi_probe_records_payload_and_fasta_checksums(
    tmp_path, monkeypatch
):
    payload = zip_payload(fasta_bytes())

    class Response(io.BytesIO):
        headers = {}

        def getcode(self):
            return 200

    def resolver(_host):
        return {"result": "resolved", "error": ""}

    def opener(request, timeout):
        assert timeout == 30
        assert request.full_url.startswith(
            "https://api.ncbi.nlm.nih.gov/datasets/v2/"
        )
        return Response(payload)

    monkeypatch.setattr(mod, "resolve_host", resolver)
    monkeypatch.setattr(mod.urllib.request, "urlopen", opener)
    output = tmp_path / "probe"
    manifest = mod.run_probe(output, samples=mod.SAMPLE[:1])

    assert manifest["status"] == "retrieved_all"
    with (output / "accession_results.csv").open(newline="") as source:
        result = next(csv.DictReader(source))
    assert result["source_endpoint"] == "NCBI Datasets v2"
    assert result["http_status"] == "200"
    assert int(result["downloaded_bytes"]) == len(payload)
    assert result["sha256"] == hashlib.sha256(payload).hexdigest()
    assert result["fasta_sha256"] == hashlib.sha256(fasta_bytes()).hexdigest()
    assert result["fasta_parse_result"] == "valid"
    assert result["contigs"] == "2"
    assert result["total_bases"] == "10"
    assert result["n50"] == "6"

    with (output / "endpoint_attempts.csv").open(newline="") as source:
        attempts = list(csv.DictReader(source))
    assert len(attempts) == 1
    assert attempts[0]["outcome"] == "retrieved"


def test_invalid_ncbi_payload_falls_back_to_ena(tmp_path, monkeypatch):
    payloads = {
        "api.ncbi.nlm.nih.gov": b"not a zip",
        "www.ebi.ac.uk": fasta_bytes(),
    }

    class Response(io.BytesIO):
        headers = {}

        def getcode(self):
            return 200

    def resolver(_host):
        return {"result": "resolved", "error": ""}

    def opener(request, timeout):
        host = request.full_url.split("/")[2]
        return Response(payloads[host])

    monkeypatch.setattr(mod, "resolve_host", resolver)
    monkeypatch.setattr(mod.urllib.request, "urlopen", opener)
    output = tmp_path / "probe"
    manifest = mod.run_probe(output, samples=mod.SAMPLE[:1])

    assert manifest["status"] == "retrieved_all"
    with (output / "accession_results.csv").open(newline="") as source:
        result = next(csv.DictReader(source))
    assert result["source_endpoint"] == "ENA Browser API"
    assert result["downloaded_bytes"] == str(len(b"not a zip") + len(fasta_bytes()))
    assert result["fasta_parse_result"] == "valid"

    with (output / "endpoint_attempts.csv").open(newline="") as source:
        attempts = list(csv.DictReader(source))
    assert [attempt["outcome"] for attempt in attempts] == [
        "invalid_download",
        "retrieved",
    ]
