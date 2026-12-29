"""Reproducible train/val/test splits with group-leakage checks."""
from __future__ import annotations

import numpy as np
import pandas as pd


def union_groups(n, pairs):
    """Union-find over indices; returns a group id per index."""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for a, b in pairs:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[max(ra, rb)] = min(ra, rb)
    return np.array([find(i) for i in range(n)])


def merge_groups_by_key(groups, keys):
    """Merge group ids that share a non-empty key (e.g. an isolate string shared across BioSamples)."""
    groups = np.asarray(groups)
    first, pairs = {}, []
    for i, k in enumerate(keys):
        if k in ("", None):
            continue
        if k in first:
            pairs.append((first[k], i))
        else:
            first[k] = i
    first_of_group = {}
    for i, g in enumerate(groups):
        if g in first_of_group:
            pairs.append((first_of_group[g], i))
        else:
            first_of_group[g] = i
    return union_groups(len(groups), pairs)


def grouped_split(y, groups, fractions=(0.6, 0.2, 0.2), seed=0):
    """Greedy, deterministic group-disjoint split balancing size and positive rate.

    Groups are processed largest first (ties shuffled by seed); each goes to the split with the
    largest combined size/positive deficit. Returns an int array of split ids (0=train,1=val,2=test).
    """
    y = np.asarray(y).astype(int)
    groups = np.asarray(groups)
    n, pos = len(y), y.sum()
    fr = np.asarray(fractions, dtype=float)
    rng = np.random.default_rng(seed)
    ids = np.unique(groups)
    order = rng.permutation(len(ids))
    ids = ids[order]
    sizes = np.array([(groups == g).sum() for g in ids])
    poss = np.array([y[groups == g].sum() for g in ids])
    idx = np.argsort(-sizes, kind="mergesort")
    cur_n, cur_p = np.zeros(3), np.zeros(3)
    out = np.zeros(n, dtype=int)
    for j in idx:
        deficit = (fr * n - cur_n) / (fr * n) + (fr * pos - cur_p) / np.maximum(fr * pos, 1)
        s = int(np.argmax(deficit))
        out[groups == ids[j]] = s
        cur_n[s] += sizes[j]
        cur_p[s] += poss[j]
    return out


def stratified_split(y, fractions=(0.6, 0.2, 0.2), seed=0):
    """Sample-level stratified split (the reproducible fallback when lineage is unavailable)."""
    y = np.asarray(y).astype(int)
    rng = np.random.default_rng(seed)
    out = np.zeros(len(y), dtype=int)
    for c in (0, 1):
        idx = rng.permutation(np.where(y == c)[0])
        n = len(idx)
        a = int(round(fractions[0] * n))
        b = a + int(round(fractions[1] * n))
        out[idx[a:b]] = 1
        out[idx[b:]] = 2
    return out


def leakage_report(split, groups):
    """Number of groups appearing in more than one split (must be 0 for a lineage-aware split)."""
    df = pd.DataFrame({"s": split, "g": groups})
    multi = df.groupby("g")["s"].nunique()
    return {"n_groups": int(multi.size), "n_groups_in_multiple_splits": int((multi > 1).sum()),
            "sizes": {int(k): int(v) for k, v in df["s"].value_counts().sort_index().items()}}
