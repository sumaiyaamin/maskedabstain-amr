"""HELPER tests for download()/probe_size()/is_parquet() in scripts/01_inspect_amr_portal.py, against a LOCAL HTTP server.
These do not touch the EBI server and say nothing about whether EBI supports HEAD or Range (unverified from the authoring sandbox)."""
import importlib.util, pathlib, struct, threading, pytest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

ROOT = pathlib.Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("inspect_mod", ROOT / "scripts/01_inspect_amr_portal.py")
mod = importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)

BODY = b"PAR1" + bytes(range(256)) * 40 + struct.pack("<I", 100) + b"PAR1"     # fake but structurally plausible parquet bytes

def make_handler(mode):
    class H(BaseHTTPRequestHandler):
        def log_message(self, *a): pass
        def do_HEAD(self):
            if mode == "nohead": self.send_response(405); self.end_headers(); return
            self.send_response(200)
            if mode != "nolength": self.send_header("Content-Length", str(len(BODY)))
            self.end_headers()
        def do_GET(self):
            rng = self.headers.get("Range")
            if mode.startswith("badrange") and rng and rng == "bytes=0-0":       # probe request must still work
                self.send_response(206); self.send_header("Content-Range", f"bytes 0-0/{len(BODY)}"); self.send_header("Content-Length", "1")
                self.end_headers(); self.wfile.write(BODY[:1]); return
            if mode.startswith("badrange") and rng:
                have = int(rng.split("=")[1].split("-")[0])
                if mode == "badrange_start":        # claims to start at 0 and sends everything: appending would corrupt the file
                    self.send_response(206); self.send_header("Content-Range", f"bytes 0-{len(BODY)-1}/{len(BODY)}")
                    self.send_header("Content-Length", str(len(BODY))); self.end_headers(); self.wfile.write(BODY); return
                chunk = BODY[have:]
                self.send_response(206)
                if mode == "badrange_total":        # right start, wrong total
                    self.send_header("Content-Range", f"bytes {have}-{len(BODY)-1}/{len(BODY)+10}")
                elif mode == "badrange_length":     # Content-Length does not match the range span
                    self.send_header("Content-Range", f"bytes {have}-{len(BODY)-1}/{len(BODY)}")
                elif mode == "badrange_missing":    # 206 without Content-Range
                    pass
                self.send_header("Content-Length", str(len(chunk) - 3 if mode == "badrange_length" else len(chunk)))
                self.end_headers(); self.wfile.write(chunk); return
            if mode in ("normal", "nohead") and rng:
                start = int(rng.split("=")[1].split("-")[0]); end = len(BODY) - 1
                if "-" in rng and rng.split("-")[1]: end = int(rng.split("-")[1])
                chunk = BODY[start:end + 1]
                self.send_response(206); self.send_header("Content-Range", f"bytes {start}-{end}/{len(BODY)}")
                self.send_header("Content-Length", str(len(chunk))); self.end_headers(); self.wfile.write(chunk); return
            if mode == "truncated":
                self.send_response(200); self.send_header("Content-Length", str(len(BODY))); self.end_headers()
                self.wfile.write(BODY[:300]); self.wfile.flush(); self.close_connection = True; return
            self.send_response(200)
            if mode != "nolength": self.send_header("Content-Length", str(len(BODY)))
            self.end_headers(); self.wfile.write(BODY)
    return H

@pytest.fixture
def serve(monkeypatch):
    monkeypatch.setenv("NO_PROXY", "127.0.0.1,localhost"); monkeypatch.setenv("no_proxy", "127.0.0.1,localhost")
    servers = []
    def start(mode):
        srv = ThreadingHTTPServer(("127.0.0.1", 0), make_handler(mode)); servers.append(srv)
        threading.Thread(target=srv.serve_forever, daemon=True).start()
        return f"http://127.0.0.1:{srv.server_address[1]}/phenotype.parquet"
    yield start
    for s in servers: s.shutdown()

def test_is_parquet(tmp_path):
    good = tmp_path / "g"; good.write_bytes(BODY); assert mod.is_parquet(good)
    bad = tmp_path / "b"; bad.write_bytes(b"PAR1" + b"x" * 50 + b"PAR1"); assert not mod.is_parquet(bad)      # footer length garbage
    assert not mod.is_parquet(tmp_path / "missing")

def test_head_supported(serve, tmp_path):
    p, info = mod.download(serve("normal"), tmp_path / "f.parquet")
    assert info["content_length_source"] == "HEAD" and p.read_bytes() == BODY

def test_head_refused_falls_back_to_range(serve, tmp_path):
    p, info = mod.download(serve("nohead"), tmp_path / "f.parquet")
    assert info["content_length_source"] == "GET-Range" and p.read_bytes() == BODY

def test_no_content_length_is_documented_as_unknown(serve, tmp_path):
    p, info = mod.download(serve("nolength"), tmp_path / "f.parquet")
    assert info["content_length_source"] == "unknown" and info["expected_bytes"] is None and p.read_bytes() == BODY

def test_resume_from_partial(serve, tmp_path):
    url = serve("normal"); part = tmp_path / "f.parquet.part"; part.write_bytes(BODY[:500])
    p, info = mod.download(url, tmp_path / "f.parquet"); assert p.read_bytes() == BODY

def test_truncated_stream_is_rejected(serve, tmp_path):
    with pytest.raises(RuntimeError):
        mod.download(serve("truncated"), tmp_path / "f.parquet", retries=2)
    assert not (tmp_path / "f.parquet").exists()


@pytest.mark.parametrize("mode", ["badrange_start", "badrange_total", "badrange_length", "badrange_missing"])
def test_incorrect_content_range_is_not_appended(serve, tmp_path, mode):
    """A resume reply whose Content-Range is wrong must not be appended to the partial file; the download restarts and the result is exact."""
    part = tmp_path / "f.parquet.part"; part.write_bytes(BODY[:500])
    p, info = mod.download(serve(mode), tmp_path / "f.parquet")
    assert p.read_bytes() == BODY
    assert info["range_rejections"] >= 1

def test_check_content_range_unit():
    ok = lambda *a: mod.check_content_range(*a)[0]
    assert ok("bytes 500-999/1000", 500, 1000, "500")
    assert not ok("bytes 0-999/1000", 500, 1000, "1000")          # start != bytes on disk
    assert not ok("bytes 500-999/1010", 500, 1000, "500")         # total differs from the known total
    assert not ok("bytes 500-1000/1000", 500, 1000, None)         # end >= total
    assert not ok("bytes 500-999/1000", 500, 1000, "497")         # Content-Length != span
    assert not ok(None, 500, 1000, "500") and not ok("garbage", 0, None, None)
    assert ok("bytes 500-999/*", 500, None, None)                 # total unknown to the server is allowed
