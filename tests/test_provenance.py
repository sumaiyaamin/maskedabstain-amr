"""Manifest provenance helper: runs without duckdb (the script imports it lazily)."""
import hashlib, importlib.util, pathlib, re, shutil

ROOT = pathlib.Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts/01_inspect_amr_portal.py"


def load(path):
    spec = importlib.util.spec_from_file_location("inspect_mod", path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    return m


def test_provenance_in_checkout():
    p = load(SCRIPT).provenance()
    assert p["script_sha256"] == hashlib.sha256(SCRIPT.read_bytes()).hexdigest()
    assert p["pair_filter_mode"] == "exact_trim_lower_species_and_antibiotic_name"
    assert p["git_commit"] is None or re.fullmatch(r"[0-9a-f]{40}", p["git_commit"])
    assert p["git_dirty"] is None or isinstance(p["git_dirty"], bool)
    assert (p["git_commit"] is None) == (p["git_dirty"] is None)


def test_provenance_outside_git(tmp_path):
    copy = tmp_path / "script_copy.py"; shutil.copy(SCRIPT, copy)
    p = load(copy).provenance()
    assert p["git_commit"] is None and p["git_dirty"] is None      # not a git checkout: recorded as null, not guessed
    assert p["script_sha256"] == hashlib.sha256(copy.read_bytes()).hexdigest()
