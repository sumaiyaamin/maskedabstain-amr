"""Presence/absence feature matrix from a long AMR genotype table (no label use)."""
from __future__ import annotations

import io
import numpy as np
import pandas as pd

SYMBOL_COLS = ("Element symbol", "Gene symbol")
TYPE_COLS = ("Type", "Element type")


def parse_amrfinder_tsv(text_or_path, types=None):
    """Return the set of feature symbols in one AMRFinderPlus TSV (tolerant to 3.x column names)."""
    if isinstance(text_or_path, (str, bytes)) and "\n" in str(text_or_path)[:5000]:
        df = pd.read_csv(io.StringIO(text_or_path), sep="\t", dtype=str)
    else:
        df = pd.read_csv(text_or_path, sep="\t", dtype=str)
    sym = next((c for c in SYMBOL_COLS if c in df.columns), None)
    if sym is None:
        raise KeyError(f"no symbol column among {SYMBOL_COLS}; got {list(df.columns)}")
    if types is not None:
        tcol = next((c for c in TYPE_COLS if c in df.columns), None)
        if tcol is None:
            raise KeyError("types filter requested but no type column")
        df = df[df[tcol].isin(types)]
    return set(df[sym].dropna().str.strip()) - {""}


def build_matrix(entities: pd.DataFrame, long_table: pd.DataFrame, entity_key: str, table_key: str,
                 feature_col: str):
    """entities: one row per modelling unit (has entity_key). long_table: rows (table_key, feature_col).

    Returns (X uint8 [n_entities, n_features], feature_names, audit). Entities with no rows in the
    table get an all-zero row and are counted in the audit as `no_rows_in_table` (genome with no hits
    is indistinguishable from a missing annotation; the caller must decide).
    Duplicate (key, feature) rows collapse to presence. Nothing is dropped.
    """
    ent_keys = entities[entity_key].astype(str).str.strip().tolist()
    if len(set(ent_keys)) != len(ent_keys):
        raise ValueError("entity keys must be unique")
    lt = long_table[[table_key, feature_col]].dropna().copy()
    lt[table_key] = lt[table_key].astype(str).str.strip()
    lt[feature_col] = lt[feature_col].astype(str).str.strip()
    lt = lt[(lt[table_key] != "") & (lt[feature_col] != "")]
    keyset = set(ent_keys)
    in_scope = lt[lt[table_key].isin(keyset)].drop_duplicates()
    names = sorted(in_scope[feature_col].unique())
    col = {n: i for i, n in enumerate(names)}
    row = {k: i for i, k in enumerate(ent_keys)}
    X = np.zeros((len(ent_keys), len(names)), dtype=np.uint8)
    for k, f in zip(in_scope[table_key], in_scope[feature_col]):
        X[row[k], col[f]] = 1
    have = set(in_scope[table_key])
    audit = {
        "n_entities": len(ent_keys),
        "n_entities_with_rows": len(have),
        "no_rows_in_table": len(keyset - have),
        "n_features": len(names),
        "table_rows": int(len(long_table)),
        "table_rows_for_other_keys": int(len(lt) - len(lt[lt[table_key].isin(keyset)])),
    }
    return X, names, audit


def save_matrix(path, X, entity_ids, feature_names):
    np.savez_compressed(path, X=X, entity_ids=np.asarray(entity_ids, dtype=str),
                        feature_names=np.asarray(feature_names, dtype=str))


def load_matrix(path):
    z = np.load(path, allow_pickle=False)
    return z["X"], list(z["entity_ids"]), list(z["feature_names"])
