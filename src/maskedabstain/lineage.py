"""Mash-based lineage clustering and distances. Label-free: no phenotype is read here."""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform


def read_mash_triangle(path):
    """Parse `mash triangle` (lower-triangular PHYLIP). Returns (names, full float32 matrix)."""
    with open(path) as f:
        n = int(f.readline().strip())
        names, D = [], np.zeros((n, n), dtype=np.float32)
        for i in range(n):
            parts = f.readline().rstrip("\n").split("\t")
            names.append(parts[0])
            if i:
                D[i, :i] = np.asarray(parts[1:1 + i], dtype=np.float32)
    D = D + D.T
    return names, D


def cluster(D, threshold):
    """Average-linkage (UPGMA) flat clusters at a distance threshold (avoids single-linkage chaining)."""
    if D.shape[0] < 2:
        return np.ones(D.shape[0], dtype=int)
    Z = linkage(squareform(D.astype(np.float64), checks=False), method="average")
    return fcluster(Z, t=threshold, criterion="distance")


def choose_threshold(D, lo=0.002, hi=0.03, max_frac=0.30):
    """Label-free threshold rule, fixed in advance:
    start at the 95th percentile of nearest-neighbour distances (clipped to [lo, hi]); halve until the
    largest cluster holds <= max_frac of genomes or the threshold falls below lo.
    Returns (threshold, labels, diagnostics)."""
    n = D.shape[0]
    M = D.astype(np.float64).copy()
    np.fill_diagonal(M, np.inf)
    nn = M.min(axis=1)
    t = float(np.clip(np.percentile(nn, 95), lo, hi))
    tried = []
    while True:
        lab = cluster(D, t)
        sizes = np.bincount(lab)[1:] if lab.min() == 1 else np.bincount(lab)
        frac = float(sizes.max() / n)
        tried.append((t, int(len(sizes)), frac))
        if frac <= max_frac or t / 2 < lo:
            break
        t /= 2
    diag = {"nn_dist_percentiles": {str(q): float(np.percentile(nn, q)) for q in (5, 25, 50, 75, 95, 99)},
            "tried": tried, "n_clusters": int(len(sizes)), "largest_cluster_frac": frac,
            "n_singletons": int((sizes == 1).sum()), "threshold": t}
    return t, lab, diag


def nn_distance_to_set(D, query_idx, ref_idx):
    """Minimum distance from each query genome to any reference genome (self excluded by disjointness)."""
    sub = D[np.ix_(query_idx, ref_idx)]
    return sub.min(axis=1)
