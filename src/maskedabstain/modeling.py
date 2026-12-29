"""Models, tuning, calibration, abstention rules, risk-coverage and bootstrap (coursework pipeline).

Convention: y = 1 resistant (positive), 0 susceptible. Prediction = 1 if calibrated p >= 0.5.
VME = resistant called susceptible among *called* resistant isolates (maskedabstain.metrics).
"""
from __future__ import annotations

import math
import numpy as np
from scipy.stats import rankdata
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.isotonic import IsotonicRegression
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import ParameterGrid, StratifiedKFold

from .metrics import error_rates

try:  # optional
    from xgboost import XGBClassifier
except Exception:  # pragma: no cover
    XGBClassifier = None

DEFAULT_GRIDS = {
    "dummy": [{}],
    "lr": {"C": [0.01, 0.1, 1.0, 10.0], "class_weight": ["balanced", None]},
    "rf": {"n_estimators": [300], "max_depth": [None, 12], "min_samples_leaf": [1, 3]},
    "gb": {"n_estimators": [200, 400], "max_depth": [3, 5], "learning_rate": [0.05, 0.1]},
}


def gb_backend():
    return "xgboost" if XGBClassifier is not None else "sklearn_hist_gradient_boosting"


def make_model(name, params, seed, y_train=None):
    p = dict(params)
    if name == "dummy":
        return DummyClassifier(strategy="prior")
    if name == "lr":
        return LogisticRegression(max_iter=3000, solver="lbfgs", random_state=seed, **p)
    if name == "rf":
        return RandomForestClassifier(class_weight="balanced_subsample", n_jobs=-1, random_state=seed, **p)
    if name == "gb":
        if XGBClassifier is not None:
            spw = 1.0
            if y_train is not None and np.sum(y_train) > 0:
                spw = float((len(y_train) - np.sum(y_train)) / np.sum(y_train))
            return XGBClassifier(tree_method="hist", scale_pos_weight=spw, subsample=0.8,
                                 colsample_bytree=0.8, eval_metric="logloss", n_jobs=-1,
                                 random_state=seed, **p)
        return HistGradientBoostingClassifier(
            max_iter=p.get("n_estimators", 200), max_depth=p.get("max_depth", 3),
            learning_rate=p.get("learning_rate", 0.1), class_weight="balanced", random_state=seed)
    raise ValueError(name)


def proba(model, X):
    return model.predict_proba(X)[:, 1]


def tune(name, grid, Xtr, ytr, Xva, yva, seed):
    """Select hyperparameters on VALIDATION data only (average precision, ties by AUROC)."""
    trials, best, best_key = [], None, (-1, -1)
    for params in ParameterGrid(grid):
        m = make_model(name, params, seed, ytr).fit(Xtr, ytr)
        pv = proba(m, Xva)
        ap = average_precision_score(yva, pv) if len(set(yva)) > 1 else float("nan")
        auc = roc_auc_score(yva, pv) if len(set(yva)) > 1 else float("nan")
        trials.append({**params, "val_average_precision": ap, "val_roc_auc": auc})
        key = (-1 if math.isnan(ap) else ap, -1 if math.isnan(auc) else auc)
        if key > best_key:
            best_key, best = key, (params, m)
    return best[0], best[1], trials


# ---------------- calibration (post-hoc; separate from abstention) ----------------
class Calibrator:
    def __init__(self, method, model):
        self.method, self.model = method, model

    def __call__(self, p):
        p = np.clip(np.asarray(p, float), 1e-6, 1 - 1e-6)
        if self.method == "none":
            return p
        if self.method == "sigmoid":
            return self.model.predict_proba(np.log(p / (1 - p)).reshape(-1, 1))[:, 1]
        return np.clip(self.model.predict(p), 1e-6, 1 - 1e-6)


def _fit_cal(method, p, y):
    p = np.clip(p, 1e-6, 1 - 1e-6)
    if method == "sigmoid":
        return Calibrator("sigmoid", LogisticRegression(C=1e6, max_iter=1000).fit(np.log(p / (1 - p)).reshape(-1, 1), y))
    if method == "isotonic":
        return Calibrator("isotonic", IsotonicRegression(out_of_bounds="clip", y_min=0, y_max=1).fit(p, y))
    return Calibrator("none", None)


def choose_calibrator(p_val, y_val, seed=0, n_splits=5):
    """Pick none/sigmoid/isotonic by cross-validated Brier score ON VALIDATION data, refit on all of it."""
    p_val, y_val = np.asarray(p_val, float), np.asarray(y_val, int)
    scores = {}
    if min(np.bincount(y_val, minlength=2)) >= n_splits:
        skf = StratifiedKFold(n_splits, shuffle=True, random_state=seed)
        for method in ("none", "sigmoid", "isotonic"):
            out = np.zeros(len(y_val))
            for tr, te in skf.split(p_val, y_val):
                out[te] = _fit_cal(method, p_val[tr], y_val[tr])(p_val[te])
            scores[method] = float(brier_score_loss(y_val, out))
        best = min(scores, key=scores.get)
    else:
        best, scores = "sigmoid", {"note": "too few positives for CV; sigmoid used"}
    return _fit_cal(best, p_val, y_val), best, scores


# ---------------- abstention ----------------
class ECDF:
    def __init__(self, ref):
        self.ref = np.sort(np.asarray(ref, float))

    def __call__(self, x):
        return np.searchsorted(self.ref, np.asarray(x, float), side="right") / max(len(self.ref), 1)


def uncertainty_score(p):
    """Uncertainty u = 1 - max(p, 1-p) in [0, 0.5]. HIGHER u = LOWER confidence. The confidence-based
    abstention rule abstains on the highest-u isolates (rule name in outputs: "uncertainty")."""
    p = np.asarray(p, float)
    return 1.0 - np.maximum(p, 1 - p)


class Rules:
    """Abstention score builders. Higher score = abstain first. Rules: uncertainty (= 1 - confidence), distance
    (nearest-neighbour Mash distance to train), combined (weighted ECDF mix of the two). Fitted on validation."""

    def __init__(self, u_val, d_val=None, alpha=0.5):
        self.f_u = ECDF(u_val)
        self.f_d = ECDF(d_val) if d_val is not None else None
        self.alpha = alpha

    def scores(self, u, d=None):
        out = {"uncertainty": np.asarray(u, float)}
        if self.f_d is not None and d is not None:
            out["distance"] = np.asarray(d, float)
            out["combined"] = self.alpha * self.f_u(u) + (1 - self.alpha) * self.f_d(d)
        return out


def keep_mask(score, coverage):
    """Keep the `coverage` fraction with the lowest abstention score (ties broken by index)."""
    n = len(score)
    k = int(round(coverage * n))
    order = np.lexsort((np.arange(n), score))
    keep = np.zeros(n, bool)
    keep[order[:k]] = True
    return keep


def risk_coverage(y, pred, score, coverages):
    rows = []
    for c in coverages:
        keep = keep_mask(score, c)
        p = np.where(keep, pred, -1)
        r = error_rates(y, p)
        rows.append({"target_coverage": c, **r,
                     "selective_error": float(np.mean(pred[keep] != y[keep])) if keep.any() else float("nan")})
    return rows


def random_reference(y, pred, coverages, draws, seed):
    rng = np.random.default_rng(seed)
    rows = []
    for c in coverages:
        v = []
        for _ in range(draws):
            v.append(error_rates(y, np.where(keep_mask(rng.random(len(y)), c), pred, -1))["vme"])
        rows.append({"target_coverage": c, "vme": float(np.nanmean(v)) if not np.all(np.isnan(v)) else float("nan")})
    return rows


def tune_alpha(y_val, pred_val, u_val, d_val, grid=(0.0, 0.25, 0.5, 0.75, 1.0), coverages=(0.9, 0.8, 0.7, 0.6, 0.5)):
    """Choose the combination weight on validation: lowest mean selective error across coverages."""
    best, best_v = 0.5, float("inf")
    for a in grid:
        r = Rules(u_val, d_val, a).scores(u_val, d_val)["combined"]
        v = np.nanmean([x["selective_error"] for x in risk_coverage(y_val, pred_val, r, coverages)])
        if v < best_v:
            best, best_v = a, v
    return best


def val_tuned_operating_points(y_val, pred_val, s_val, y_te, pred_te, s_te, budgets):
    """For each VME budget: pick on validation the score threshold with the largest coverage whose VME
    is within budget, then apply that fixed threshold to the test set."""
    out = []
    cand = np.unique(s_val)
    for b in budgets:
        best_t = None
        for t in cand:  # abstain when score > t
            keep = s_val <= t
            r = error_rates(y_val, np.where(keep, pred_val, -1))
            if not np.isnan(r["vme"]) and r["vme"] <= b and (best_t is None or r["coverage"] > best_t[1]):
                best_t = (t, r["coverage"])
        if best_t is None:
            out.append({"vme_budget": b, "feasible_on_validation": False})
            continue
        r = error_rates(y_te, np.where(s_te <= best_t[0], pred_te, -1))
        out.append({"vme_budget": b, "feasible_on_validation": True, "threshold": float(best_t[0]),
                    "val_coverage": float(best_t[1]), "test_coverage": r["coverage"], "test_vme": r["vme"],
                    "test_me": r["me"], "n_resistant_called_test": r["n_resistant_called"]})
    return out


# ---------------- bootstrap ----------------
def cluster_bootstrap(y, p, scores, groups, coverages, reps, seed):
    """Resample whole groups (clusters) with replacement; recompute AUROC, AP and VME at each coverage."""
    y, p, groups = np.asarray(y), np.asarray(p), np.asarray(groups)
    ug = np.unique(groups)
    members = {g: np.where(groups == g)[0] for g in ug}
    rng = np.random.default_rng(seed)
    recs = []
    for _ in range(reps):
        idx = np.concatenate([members[g] for g in rng.choice(ug, size=len(ug), replace=True)])
        yb, pb = y[idx], p[idx]
        rec = {}
        if len(set(yb)) > 1:
            rec["auroc"] = roc_auc_score(yb, pb)
            rec["average_precision"] = average_precision_score(yb, pb)
        pred = (pb >= 0.5).astype(int)
        for name, s in scores.items():
            sb = np.asarray(s)[idx]
            for c in coverages:
                rec[f"vme|{name}|{c}"] = error_rates(yb, np.where(keep_mask(sb, c), pred, -1))["vme"]
        recs.append(rec)
    keys = sorted({k for r in recs for k in r})
    out = {}
    for k in keys:
        v = np.array([r.get(k, np.nan) for r in recs], float)
        v = v[~np.isnan(v)]
        out[k] = {"lo": float(np.percentile(v, 2.5)), "hi": float(np.percentile(v, 97.5)), "n_valid": int(len(v))} if len(v) else {}
    return out
