"""One experiment mode: train/tune/calibrate/abstain/evaluate on a fixed split. Resumable per model."""
from __future__ import annotations

import json
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss, confusion_matrix,
                             roc_auc_score)

from . import modeling as M
from . import reporting as R
from .metrics import error_rates


def ece(y, p, bins=10):
    y, p = np.asarray(y), np.asarray(p)
    idx = np.clip(np.digitize(p, np.linspace(0, 1, bins + 1)[1:-1]), 0, bins - 1)
    return float(sum((idx == b).mean() * abs(y[idx == b].mean() - p[idx == b].mean()) for b in range(bins) if (idx == b).any()))


def _metrics(y, p):
    two = len(set(y)) > 1
    pred = (p >= 0.5).astype(int)
    tn, fp, fn, tp = confusion_matrix(y, pred, labels=[0, 1]).ravel()
    er = error_rates(y, pred)
    return {"auroc": roc_auc_score(y, p) if two else np.nan,
            "average_precision": average_precision_score(y, p) if two else np.nan,
            "brier": brier_score_loss(y, p), "ece10": ece(y, p),
            "tn": int(tn), "fp": int(fp), "fn": int(fn), "tp": int(tp),
            "vme": er["vme"], "me": er["me"], "categorical_agreement": er["categorical_agreement"]}


def _importance(name, model, feats):
    if name == "lr":
        return np.asarray(model.coef_).ravel()
    if hasattr(model, "feature_importances_"):
        return np.asarray(model.feature_importances_)
    return None


def run_mode(mode, ids, y, X, feat_names, split, groups, D, cfg, out_dir, log=print):
    """ids/y/X/split/groups aligned arrays. D = full distance matrix aligned with ids, or None."""
    out = Path(out_dir)
    for sub in ("models", "tables", "figures", "predictions"):
        (out / sub).mkdir(parents=True, exist_ok=True)
    seed = cfg["seed"]
    y = np.asarray(y).astype(int)
    split = np.asarray(split)
    tr, va, te = [np.where(split == s)[0] for s in (0, 1, 2)]
    log(f"[{mode}] n_train={len(tr)} n_val={len(va)} n_test={len(te)} "
        f"pos(train/val/test)={y[tr].sum()}/{y[va].sum()}/{y[te].sum()}")

    keep = np.where(X[tr].sum(axis=0) >= cfg["features"]["min_train_count"])[0]  # TRAIN-only filter
    Xk, fk = X[:, keep].astype(np.float32), [feat_names[i] for i in keep]
    pd.Series(fk, name="feature").to_csv(out / "tables" / "features_kept.csv", index=False)
    log(f"[{mode}] features kept (train count >= {cfg['features']['min_train_count']}): {len(fk)} / {len(feat_names)}")

    results, probs, fitted = [], {}, {}
    for name in cfg["models"]:
        mp = out / "models" / f"{name}.joblib"
        tp = out / "tables" / f"tuning_{name}.csv"
        if mp.exists() and tp.exists():
            model = joblib.load(mp)
            best = json.loads((out / "models" / f"{name}.best.json").read_text())
            log(f"[{mode}] {name}: resumed from {mp.name}")
        else:
            grid = cfg["grids"].get(name, M.DEFAULT_GRIDS[name])
            best, model, trials = M.tune(name, grid, Xk[tr], y[tr], Xk[va], y[va], seed)
            pd.DataFrame(trials).to_csv(tp, index=False)
            joblib.dump(model, mp)
            (out / "models" / f"{name}.best.json").write_text(json.dumps(best, default=str))
            log(f"[{mode}] {name}: tuned on validation, best={best}")
        fitted[name] = model
        pv, pt = M.proba(model, Xk[va]), M.proba(model, Xk[te])
        cal, cal_method, cal_scores = M.choose_calibrator(pv, y[va], seed)
        probs[name] = {"val_raw": pv, "test_raw": pt, "val_cal": cal(pv), "test_cal": cal(pt), "cal": cal_method}
        for kind in ("raw", "cal"):
            m = _metrics(y[te], probs[name][f"test_{kind}"])
            mv = _metrics(y[va], probs[name][f"val_{kind}"])
            results.append({"mode": mode, "model": name, "probabilities": kind, "calibrator": cal_method,
                            **{f"test_{k}": v for k, v in m.items()},
                            "val_auroc": mv["auroc"], "val_average_precision": mv["average_precision"]})
    res = pd.DataFrame(results)
    res.to_csv(out / "tables" / "model_comparison.csv", index=False)

    pr = pd.DataFrame({"BioSample_ID": np.asarray(ids)[te], "y_true": y[te]})
    for name in probs:
        pr[f"{name}_p_raw"], pr[f"{name}_p_cal"] = probs[name]["test_raw"], probs[name]["test_cal"]
    pr.to_csv(out / "predictions" / "test_predictions.csv", index=False)

    # confusion matrices (threshold 0.5, calibrated probabilities)
    cms = {}
    for name in probs:
        cm = confusion_matrix(y[te], (probs[name]["test_cal"] >= 0.5).astype(int), labels=[0, 1])
        cms[name] = cm.tolist()
        R.confusion_plot(cm, f"{mode}: {name}", out / "figures" / f"confusion_{name}.png")
    (out / "tables" / "confusion_matrices.json").write_text(json.dumps(cms))

    R.roc_pr({n: (y[te], probs[n]["test_cal"]) for n in probs}, out / "figures" / "roc.png", out / "figures" / "pr.png")
    R.calibration({f"{n} {k}": (y[te], probs[n][f"test_{k}"]) for n in probs if n != "dummy" for k in ("raw", "cal")},
                  out / "figures" / "calibration.png")
    for name in ("lr", "rf", "gb"):
        if name in fitted:
            imp = _importance(name, fitted[name], fk)
            if imp is not None and len(imp) == len(fk):
                pd.DataFrame({"feature": fk, "importance": imp}).sort_values("importance", key=np.abs, ascending=False)\
                    .to_csv(out / "tables" / f"feature_importance_{name}.csv", index=False)
                R.importance_plot(fk, imp, f"{mode}: {name} importance", out / "figures" / f"importance_{name}.png")

    # model selection on VALIDATION only (calibrated average precision); dummy excluded
    cand = res[(res.probabilities == "cal") & (res.model != "dummy")]
    final = cand.sort_values("val_average_precision", ascending=False).iloc[0]["model"]
    log(f"[{mode}] final model (validation AP): {final}")

    # abstention
    ab = cfg["abstention"]
    covs = ab["coverage_grid"]
    dv = dt = None
    if D is not None:
        dv, dt = D[np.ix_(va, tr)].min(axis=1), D[np.ix_(te, tr)].min(axis=1)
    summary_rules, op_rows, rc_all = {}, [], []
    for name in [n for n in probs if n != "dummy"]:
        pv, pt = probs[name]["val_cal"], probs[name]["test_cal"]
        uv, ut = M.confidence_uncertainty(pv), M.confidence_uncertainty(pt)
        predv, predt = (pv >= 0.5).astype(int), (pt >= 0.5).astype(int)
        alpha = M.tune_alpha(y[va], predv, uv, dv) if dv is not None else 0.5
        rules = M.Rules(uv, dv, alpha)
        sv, st = rules.scores(uv, dv), rules.scores(ut, dt)
        rc = {r: M.risk_coverage(y[te], predt, st[r], covs) for r in st}
        rnd = M.random_reference(y[te], predt, covs, ab["random_draws"], seed)
        for r, rows in rc.items():
            for row in rows:
                rc_all.append({"mode": mode, "model": name, "rule": r, "alpha": alpha if r == "combined" else np.nan, **row})
            for o in M.val_tuned_operating_points(y[va], predv, sv[r], y[te], predt, st[r], ab["vme_budget_grid"]):
                op_rows.append({"mode": mode, "model": name, "rule": r, **o})
        for row in rnd:
            rc_all.append({"mode": mode, "model": name, "rule": "random", **row})
        if name == final:
            R.risk_coverage_plot(rc, out / "figures" / "risk_coverage_vme.png", random_rows=rnd)
            R.risk_coverage_plot(rc, out / "figures" / "risk_coverage_selective_error.png",
                                 ylabel="Selective error rate", key="selective_error")
            summary_rules = {"scores_test": st, "alpha": alpha}
    pd.DataFrame(rc_all).to_csv(out / "tables" / "risk_coverage.csv", index=False)
    pd.DataFrame(op_rows).to_csv(out / "tables" / "val_tuned_operating_points.csv", index=False)

    # bootstrap CIs for the final model (cluster bootstrap over lineage groups / singletons)
    bt = M.cluster_bootstrap(y[te], probs[final]["test_cal"], summary_rules["scores_test"], np.asarray(groups)[te],
                             ab["bootstrap_coverages"], cfg["bootstrap_reps"], seed)
    (out / "tables" / "bootstrap_ci_final_model.json").write_text(json.dumps(bt, indent=1))

    # sanity: lineage-label-only model (should be near chance under a lineage-grouped split)
    g = np.asarray(groups)
    gtr = sorted(set(g[tr]))
    col = {k: i for i, k in enumerate(gtr)}

    def onehot(rows):
        A = np.zeros((len(rows), len(gtr)), dtype=np.float32)
        for r, i in enumerate(rows):
            if g[i] in col:
                A[r, col[g[i]]] = 1
        return A

    lo = LogisticRegression(max_iter=2000).fit(onehot(tr), y[tr])
    sanity = {"label_only_test_auroc": float(roc_auc_score(y[te], lo.predict_proba(onehot(te))[:, 1])) if len(set(y[te])) > 1 else None,
              "n_test_groups_seen_in_train": int(np.isin(g[te], gtr).sum())}
    (out / "tables" / "sanity_lineage_label_only.json").write_text(json.dumps(sanity))
    return {"final_model": final, "comparison": res, "sanity": sanity}
