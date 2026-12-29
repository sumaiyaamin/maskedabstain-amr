import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from maskedabstain import features as F, lineage as L, modeling as M, splits as S

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("run16", ROOT / "scripts" / "16_run_experiments.py")
run16 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run16)


# ---------- features ----------
def test_build_matrix_presence_dedup_and_audit():
    ent = pd.DataFrame({"acc": ["A1", "A2", "A3"]})
    lt = pd.DataFrame({"k": ["A1", "A1", "A1", "A2", "ZZ", ""], "f": ["gyrA_S83L", "gyrA_S83L", "blaCTX-M-15", "gyrA_S83L", "x", "y"]})
    X, names, audit = F.build_matrix(ent, lt, "acc", "k", "f")
    assert names == ["blaCTX-M-15", "gyrA_S83L"]
    assert X.tolist() == [[1, 1], [0, 1], [0, 0]]
    assert audit["no_rows_in_table"] == 1 and audit["table_rows_for_other_keys"] == 1
    with pytest.raises(ValueError):
        F.build_matrix(pd.DataFrame({"acc": ["A", "A"]}), lt, "acc", "k", "f")


def test_parse_amrfinder_tsv_tolerates_column_names():
    t = "Contig id\tElement symbol\tType\nc1\tgyrA_S83L\tAMR\nc2\tstx1\tVIRULENCE\n"
    assert F.parse_amrfinder_tsv(t) == {"gyrA_S83L", "stx1"}
    assert F.parse_amrfinder_tsv(t, types=["AMR"]) == {"gyrA_S83L"}
    with pytest.raises(KeyError):
        F.parse_amrfinder_tsv("a\tb\n1\t2\n")


# ---------- lineage ----------
def _block_matrix(n_per, k, within=0.002, between=0.04):
    n = n_per * k
    D = np.full((n, n), between, dtype=np.float32)
    for b in range(k):
        D[b * n_per:(b + 1) * n_per, b * n_per:(b + 1) * n_per] = within
    np.fill_diagonal(D, 0)
    return D


def test_cluster_recovers_blocks_and_threshold_rule_is_label_free():
    D = _block_matrix(10, 5)
    t, lab, diag = L.choose_threshold(D)
    assert len(set(lab)) == 5 and diag["largest_cluster_frac"] <= 0.30
    assert 0.002 <= t <= 0.03


def test_threshold_halves_when_one_cluster_dominates():
    D = np.full((20, 20), 0.01, dtype=np.float32)
    D[:15, :15] = 0.004
    np.fill_diagonal(D, 0)
    t, lab, diag = L.choose_threshold(D, max_frac=0.5)
    assert len(diag["tried"]) >= 2 and diag["largest_cluster_frac"] <= 0.75


def test_read_mash_triangle(tmp_path):
    p = tmp_path / "tri.txt"
    p.write_text("3\nA\nB\t0.1\nC\t0.2\t0.3\n")
    names, D = L.read_mash_triangle(p)
    assert names == ["A", "B", "C"] and np.isclose(D[0, 2], 0.2) and np.isclose(D[1, 2], 0.3) and D[2, 1] == D[1, 2]


# ---------- splits ----------
def test_grouped_split_has_no_group_leakage_and_keeps_balance():
    rng = np.random.default_rng(0)
    groups = np.repeat(np.arange(40), 10)
    y = (rng.random(400) < 0.3).astype(int)
    s = S.grouped_split(y, groups, seed=1)
    assert S.leakage_report(s, groups)["n_groups_in_multiple_splits"] == 0
    assert set(s) == {0, 1, 2}
    assert abs((s == 0).mean() - 0.6) < 0.1
    assert (S.grouped_split(y, groups, seed=1) == s).all()          # deterministic


def test_leakage_report_detects_leak():
    assert S.leakage_report(np.array([0, 1, 1]), np.array([7, 7, 8]))["n_groups_in_multiple_splits"] == 1


def test_merge_groups_by_key_unions_shared_isolates():
    g = S.merge_groups_by_key(np.array([0, 1, 2, 3]), ["x", "", "x", ""])
    assert g[0] == g[2] and len({g[1], g[3], g[0]}) == 3


def test_stratified_split_keeps_class_ratio():
    y = np.array([1] * 20 + [0] * 80)
    s = S.stratified_split(y, seed=3)
    for k in (0, 1, 2):
        assert abs(y[s == k].mean() - 0.2) < 0.06


# ---------- abstention / calibration ----------
def test_keep_mask_keeps_lowest_scores():
    k = M.keep_mask(np.array([0.9, 0.1, 0.5, 0.2]), 0.5)
    assert k.tolist() == [False, True, False, True]


def test_abstention_reduces_vme_when_scores_are_informative():
    y = np.array([1, 1, 1, 1, 0, 0, 0, 0])
    pred = np.array([0, 1, 1, 1, 0, 0, 0, 0])            # one R called S (VME)
    score = np.array([0.9, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1, 0.1])   # the error is the least confident
    rows = M.risk_coverage(y, pred, score, [1.0, 0.875])
    assert rows[0]["vme"] == 0.25 and rows[1]["vme"] == 0.0 and rows[1]["coverage"] == 0.875


def test_val_tuned_threshold_is_applied_unchanged_to_test():
    y_v = np.array([1, 1, 0, 0]); pred_v = np.array([1, 0, 0, 0]); s_v = np.array([0.1, 0.9, 0.1, 0.1])
    y_t = np.array([1, 1, 0, 0]); pred_t = np.array([1, 1, 0, 0]); s_t = np.array([0.2, 0.3, 0.1, 0.95])
    r = M.val_tuned_operating_points(y_v, pred_v, s_v, y_t, pred_t, s_t, [0.0])[0]
    assert r["feasible_on_validation"] and r["threshold"] == 0.1
    assert r["test_coverage"] == 0.25                       # only the score-0.1 item stays on test


def test_calibrator_improves_brier_on_overconfident_probs():
    rng = np.random.default_rng(0)
    p_true = rng.random(600)
    y = (rng.random(600) < p_true).astype(int)
    p_over = np.clip(p_true * 1.0, 0, 1) ** 3                # distorted
    cal, method, scores = M.choose_calibrator(p_over, y, seed=0)
    from sklearn.metrics import brier_score_loss
    assert brier_score_loss(y, cal(p_over)) < brier_score_loss(y, p_over)


def test_cluster_bootstrap_resamples_whole_groups():
    rng = np.random.default_rng(1)
    y = rng.integers(0, 2, 120)
    p = np.clip(y * 0.6 + rng.random(120) * 0.4, 0, 1)
    g = np.repeat(np.arange(12), 10)
    ci = M.cluster_bootstrap(y, p, {"confidence": M.confidence_uncertainty(p)}, g, [1.0, 0.8], 50, 0)
    assert ci["auroc"]["lo"] <= ci["auroc"]["hi"] and "vme|confidence|0.8" in ci


# ---------- end to end on synthetic data ----------
def _synthetic(tmp_path, n_per=30, k=12, seed=0):
    rng = np.random.default_rng(seed)
    n = n_per * k
    clusters = np.repeat(np.arange(k), n_per)
    gy = rng.random(n) < 0.35
    # lineage-correlated resistance mutation + noise genes
    lin_rate = rng.random(k) * 0.5 + 0.1
    y = (rng.random(n) < lin_rate[clusters]).astype(int)
    X = (rng.random((n, 30)) < 0.2).astype(np.uint8)
    X[:, 0] = np.where(rng.random(n) < 0.92, y, 1 - y)                    # gyrA-like signal
    ids = [f"SAMN{i:05d}" for i in range(n)]
    accs = [f"GCA_{i:09d}.1" for i in range(n)]
    D = _block_matrix(n_per, k)
    D = D + rng.random(D.shape).astype(np.float32) * 1e-4
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0)
    integ = pd.DataFrame({"BioSample_ID": ids, "assembly_accession": accs, "assembly_listed": "True",
                          "y_resistant_view_A": y.astype(str), "isolate": "", "isolate_string_n_biosamples": "0",
                          "measurement_type": np.where(rng.random(n) < 0.1, "no_measurement", "censored")})
    integ.to_csv(tmp_path / "integ.csv", index=False)
    F.save_matrix(tmp_path / "features.npz", X, ids, [f"feat{i}" if i else "gyrA_S83L" for i in range(30)])
    t, lab, _ = L.choose_threshold(D)
    np.savez_compressed(tmp_path / "mash.npz", names=np.array(accs), D=D, labels=lab)
    return tmp_path


def test_end_to_end_synthetic_run_produces_all_outputs_and_resumes(tmp_path):
    d = _synthetic(tmp_path)
    out = tmp_path / "run"
    args = ["--integration", str(d / "integ.csv"), "--features", str(d / "features.npz"),
            "--mash", str(d / "mash.npz"), "--out", str(out), "--bootstrap-reps", "20"]
    run16.main(args)
    for rel in ("split_assignments.csv", "final_comparison_all.csv", "reproducibility_manifest.json", "config_used.json"):
        assert (out / rel).exists()
    for variant in ("primary", "no_missing_mic"):
        for mode in ("lineage", "random"):
            base = out / variant / mode
            for rel in ("tables/model_comparison.csv", "tables/risk_coverage.csv", "tables/bootstrap_ci_final_model.json",
                        "predictions/test_predictions.csv", "figures/roc.png", "figures/pr.png", "figures/calibration.png",
                        "figures/risk_coverage_vme.png", "figures/confusion_lr.png", "tables/confusion_matrices.json",
                        "models/lr.joblib", "tables/sanity_lineage_label_only.json"):
                assert (base / rel).exists(), base / rel
    cmp_ = pd.read_csv(out / "final_comparison_all.csv")
    cal = cmp_[(cmp_.probabilities == "cal") & (cmp_["mode"] == "primary/lineage")].set_index("model")
    assert cal.loc["lr", "test_auroc"] > cal.loc["dummy", "test_auroc"] + 0.2     # real signal is learned
    assert abs(cal.loc["dummy", "test_auroc"] - 0.5) < 0.05
    man = json.loads((out / "reproducibility_manifest.json").read_text())
    assert man["leakage"]["lineage"]["n_groups_in_multiple_splits"] == 0
    rc = pd.read_csv(out / "primary" / "lineage" / "tables" / "risk_coverage.csv")
    assert {"confidence", "distance", "combined", "random"} <= set(rc.rule)
    # lineage-label-only model is not informative on unseen lineages
    sanity = json.loads((out / "primary" / "lineage" / "tables" / "sanity_lineage_label_only.json").read_text())
    assert sanity["n_test_groups_seen_in_train"] == 0
    # resume: same dir, same config -> reuses models, same outputs
    before = (out / "primary" / "lineage" / "models" / "rf.joblib").stat().st_mtime_ns
    run16.main(args)
    assert (out / "primary" / "lineage" / "models" / "rf.joblib").stat().st_mtime_ns == before
    # different config is refused
    with pytest.raises(SystemExit):
        run16.main(args[:-1] + ["30"] if False else args[:-2] + ["--bootstrap-reps", "30"])


def test_no_mash_falls_back_to_random_split_only(tmp_path):
    d = _synthetic(tmp_path)
    out = tmp_path / "run2"
    run16.main(["--integration", str(d / "integ.csv"), "--features", str(d / "features.npz"),
                "--out", str(out), "--bootstrap-reps", "10"])
    assert (out / "primary" / "random" / "tables" / "model_comparison.csv").exists()
    assert not (out / "primary" / "lineage").exists()


# ---------- Colab-facing scripts, exercised with stub executables ----------
def _load(name):
    s = importlib.util.spec_from_file_location(name, ROOT / "scripts" / f"{name}.py")
    m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m)
    return m


def _integ(tmp_path, accs):
    pd.DataFrame({"BioSample_ID": [f"S{i}" for i in range(len(accs))], "assembly_accession": accs,
                  "assembly_listed": "True", "y_resistant_view_A": ["1", "0", "1", "0"][: len(accs)]}).to_csv(tmp_path / "i.csv", index=False)
    return tmp_path / "i.csv"


def _fastas(tmp_path, accs):
    import gzip
    root = tmp_path / "fa" / "chunk-1"
    root.mkdir(parents=True)
    for a in accs:
        with gzip.open(root / f"{a}.fasta.gz", "wt") as f:
            f.write(">c1\nACGT\n")
    return tmp_path / "fa"


def test_amrfinder_runner_resumes_and_features_from_tsv(tmp_path):
    accs = ["GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1"]
    integ, fa = _integ(tmp_path, accs), _fastas(tmp_path, accs)
    stub = tmp_path / "amrfinder"
    stub.write_text("""#!/usr/bin/env python3
import sys
a=sys.argv[1:]
if a[0]=='--version': print('4.0.0'); sys.exit(0)
if a[0]=='--database_version': print('db-test'); sys.exit(0)
fna=a[a.index('-n')+1]; out=a[a.index('-o')+1]
assert '--organism' in a
name=fna.rsplit('/',1)[1]
open(out,'w').write('Contig id\\tElement symbol\\tType\\nc1\\t'+('gyrA_S83L' if '1.1' in name or '3.1' in name else 'blaTEM-1')+'\\tAMR\\n')
""")
    stub.chmod(0o755)
    run14 = _load("14_run_amrfinder")
    out = tmp_path / "amr"
    assert run14.main(["--integration", str(integ), "--fasta-root", str(fa), "--out", str(out), "--amrfinder-bin", str(stub), "--limit", "2"]) == 0
    assert len(list(out.glob("*.tsv"))) == 2
    assert run14.main(["--integration", str(integ), "--fasta-root", str(fa), "--out", str(out), "--amrfinder-bin", str(stub)]) == 0
    assert len(list(out.glob("*.tsv"))) == 4                                  # resumed, nothing rerun
    log = pd.read_csv(out / "run_log.csv")
    assert (log.status == "ok").sum() == 4 and log.accession.is_unique
    run13 = _load("13_build_feature_matrix")
    run13.main(["from-amrfinder", "--tsv-dir", str(out), "--integration", str(integ), "--out", str(tmp_path / "feat")])
    X, ids, names = F.load_matrix(tmp_path / "feat" / "features.npz")
    assert names == ["blaTEM-1", "gyrA_S83L"] and X.tolist() == [[0, 1], [1, 0], [0, 1], [1, 0]]
    with pytest.raises(SystemExit):                                           # no overwrite
        run13.main(["from-amrfinder", "--tsv-dir", str(out), "--integration", str(integ), "--out", str(tmp_path / "feat")])


def test_feature_build_refuses_low_coverage(tmp_path):
    accs = ["GCA_1.1", "GCA_2.1"]
    integ = _integ(tmp_path, accs)
    tsvs = tmp_path / "tsv"
    tsvs.mkdir()
    (tsvs / "GCA_1.1.tsv").write_text("Element symbol\tType\ngyrA_S83L\tAMR\n")
    run13 = _load("13_build_feature_matrix")
    with pytest.raises(SystemExit):
        run13.main(["from-amrfinder", "--tsv-dir", str(tsvs), "--integration", str(integ), "--out", str(tmp_path / "f")])
    assert not (tmp_path / "f").exists()


def test_from_table_csv_route(tmp_path):
    accs = ["GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1"]
    integ = _integ(tmp_path, accs)
    pd.DataFrame({"assembly_ID": ["GCA_1.1", "GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1", "GCA_9.9"],
                  "symbol": ["gyrA_S83L", "mdfA", "mdfA", "parC_S80I", "mdfA", "x"],
                  "kind": ["AMR", "AMR", "AMR", "AMR", "STRESS", "AMR"]}).to_csv(tmp_path / "g.csv", index=False)
    run13 = _load("13_build_feature_matrix")
    run13.main(["from-table", "--genotype", str(tmp_path / "g.csv"), "--key-column", "assembly_ID", "--key-type", "assembly",
                "--feature-column", "symbol", "--filter", "kind=AMR", "--integration", str(integ), "--out", str(tmp_path / "ft"),
                "--allow-low-coverage"])
    X, ids, names = F.load_matrix(tmp_path / "ft" / "features.npz")
    assert names == ["gyrA_S83L", "mdfA", "parC_S80I"]
    assert X.tolist() == [[1, 1, 0], [0, 1, 0], [0, 0, 1], [0, 0, 0]]        # STRESS row filtered out


def test_genotype_inspect_accumulator_flags_point_mutations():
    from maskedabstain import genotype_inspect as G
    det = G.detect_columns(["assembly_ID", "BioSample_ID", "gene_symbol", "element_type", "species"])
    assert det["key_candidates"] == ["assembly_ID", "BioSample_ID"] and det["symbol_candidates"] == ["gene_symbol", "element_type"]
    acc = G.Accumulator("assembly_ID", "gene_symbol", {"A1", "A2"}, "element_type")
    acc.update(pd.DataFrame({"assembly_ID": ["A1", "A1", "ZZ"], "gene_symbol": ["gyrA_S83L", "mdfA", "gyrB_x"],
                             "element_type": ["AMR", "AMR", "AMR"]}))
    r = acc.result()
    assert r["candidate_key_coverage"] == 0.5 and r["has_gyr_par_point_mutations"] and r["rows_for_candidate_keys"] == 2


def test_mash_script_with_stub(tmp_path):
    accs = ["GCA_1.1", "GCA_2.1", "GCA_3.1", "GCA_4.1"]
    integ, fa = _integ(tmp_path, accs), _fastas(tmp_path, accs)
    stub = tmp_path / "mash"
    stub.write_text("""#!/usr/bin/env python3
import sys
a=sys.argv[1:]
if a[0]=='sketch':
    open(a[a.index('-o')+1]+'.msh','w').write('x')
else:
    names=[l.strip() for l in open(a[-1].replace('sketch.msh','fasta_list.txt'))]
    print(len(names))
    for i,n in enumerate(names):
        print(n+''.join('\\t%.4f'%(0.001 if (i//2)==(j//2) else 0.04) for j in range(i)))
""")
    stub.chmod(0o755)
    run15 = _load("15_mash_lineage")
    out = tmp_path / "m"
    run15.main(["--integration", str(integ), "--fasta-root", str(fa), "--out", str(out), "--mash-bin", str(stub)])
    z = np.load(out / "mash_lineage.npz")
    assert list(z["names"]) == accs and z["D"].shape == (4, 4) and len(set(z["labels"])) == 2
    assert z["labels"][0] == z["labels"][1] and z["labels"][2] == z["labels"][3] and z["labels"][0] != z["labels"][2]
