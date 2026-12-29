"""Figures for the coursework pipeline (matplotlib, Agg)."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from sklearn.metrics import precision_recall_curve, roc_curve  # noqa: E402


def _save(fig, path):
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def roc_pr(curves, out_roc, out_pr):
    """curves: {label: (y, p)}"""
    f1, a1 = plt.subplots(figsize=(5, 4))
    f2, a2 = plt.subplots(figsize=(5, 4))
    for k, (y, p) in curves.items():
        if len(set(y)) < 2:
            continue
        fpr, tpr, _ = roc_curve(y, p)
        pr, rc, _ = precision_recall_curve(y, p)
        a1.plot(fpr, tpr, label=k)
        a2.plot(rc, pr, label=k)
    a1.plot([0, 1], [0, 1], "k:", lw=0.8)
    a1.set(xlabel="False positive rate", ylabel="True positive rate", title="ROC (test)")
    a2.set(xlabel="Recall", ylabel="Precision", title="Precision-recall (test)")
    a1.legend(fontsize=7)
    a2.legend(fontsize=7)
    _save(f1, out_roc)
    _save(f2, out_pr)


def calibration(curves, out, bins=10):
    fig, ax = plt.subplots(figsize=(5, 4))
    for k, (y, p) in curves.items():
        y, p = np.asarray(y), np.asarray(p)
        edges = np.linspace(0, 1, bins + 1)
        idx = np.clip(np.digitize(p, edges[1:-1]), 0, bins - 1)
        xs, ys = [], []
        for b in range(bins):
            m = idx == b
            if m.sum() >= 5:
                xs.append(p[m].mean())
                ys.append(y[m].mean())
        ax.plot(xs, ys, "o-", ms=3, label=k)
    ax.plot([0, 1], [0, 1], "k:", lw=0.8)
    ax.set(xlabel="Predicted probability", ylabel="Observed resistant fraction", title="Calibration (test)")
    ax.legend(fontsize=7)
    _save(fig, out)


def risk_coverage_plot(rows_by_rule, out, ylabel="Very major error rate", key="vme", random_rows=None):
    fig, ax = plt.subplots(figsize=(5.5, 4))
    for rule, rows in rows_by_rule.items():
        ax.plot([r["target_coverage"] for r in rows], [r[key] for r in rows], "o-", ms=3,
                label={"uncertainty": "uncertainty (1-max(p,1-p))"}.get(rule, rule))
    if random_rows:
        ax.plot([r["target_coverage"] for r in random_rows], [r["vme"] for r in random_rows], "k--", label="random")
    ax.set(xlabel="Coverage (abstain on highest uncertainty / distance first)", ylabel=ylabel, title="Risk-coverage (test)")
    ax.invert_xaxis()
    ax.legend(fontsize=7)
    _save(fig, out)


def confusion_plot(cm, title, out):
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    ax.imshow(cm, cmap="Blues")
    for i in range(2):
        for j in range(2):
            ax.text(j, i, int(cm[i][j]), ha="center", va="center")
    ax.set(xticks=[0, 1], yticks=[0, 1], xticklabels=["pred S", "pred R"], yticklabels=["true S", "true R"], title=title)
    _save(fig, out)


def importance_plot(names, values, title, out, top=20):
    order = np.argsort(-np.abs(values))[:top][::-1]
    fig, ax = plt.subplots(figsize=(5.5, 5))
    ax.barh([names[i] for i in order], [values[i] for i in order])
    ax.set(title=title)
    ax.tick_params(axis="y", labelsize=7)
    _save(fig, out)
