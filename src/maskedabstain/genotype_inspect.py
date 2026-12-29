"""Schema/coverage inspection of an AMR genotype table (pure pandas logic; no I/O)."""
from __future__ import annotations

import re
from collections import Counter

import pandas as pd

POINT_RE = re.compile(r"^(gyr[AB]|par[CE])[_-]")


def detect_columns(columns):
    cols = list(columns)
    low = {c: c.lower() for c in cols}
    return {
        "key_candidates": [c for c in cols if "assembly" in low[c] or "biosample" in low[c]],
        "symbol_candidates": [c for c in cols if any(t in low[c] for t in ("symbol", "gene", "element", "determinant"))],
        "type_candidates": [c for c in cols if any(t in low[c] for t in ("type", "subtype", "category", "class"))],
        "species_candidates": [c for c in cols if "species" in low[c] or "organism" in low[c]],
    }


class Accumulator:
    """Streams chunks; tracks coverage of the Candidate A keys and which symbols they carry."""

    def __init__(self, key_col, symbol_col, candidate_keys, type_col=None):
        self.key_col, self.symbol_col, self.type_col = key_col, symbol_col, type_col
        self.cand = set(candidate_keys)
        self.rows = self.rows_cand = 0
        self.seen = set()
        self.symbols = Counter()
        self.types = Counter()
        self.point_keys = set()

    def update(self, df: pd.DataFrame):
        self.rows += len(df)
        keys = df[self.key_col].astype(str).str.strip()
        sub = df[keys.isin(self.cand)]
        self.rows_cand += len(sub)
        k = keys[sub.index]
        self.seen |= set(k)
        sym = sub[self.symbol_col].astype(str).str.strip()
        self.symbols.update(sym)
        if self.type_col:
            self.types.update(sub[self.type_col].astype(str))
        self.point_keys |= set(k[sym.map(lambda s: bool(POINT_RE.match(s)))])

    def result(self):
        n = len(self.cand)
        return {
            "key_column": self.key_col, "symbol_column": self.symbol_col, "type_column": self.type_col,
            "table_rows_scanned": self.rows, "rows_for_candidate_keys": self.rows_cand,
            "candidate_keys": n, "candidate_keys_with_rows": len(self.seen),
            "candidate_key_coverage": (len(self.seen) / n) if n else None,
            "distinct_symbols_in_candidate_rows": len(self.symbols),
            "top_symbols": self.symbols.most_common(25),
            "type_counts": dict(self.types.most_common(20)),
            "candidate_keys_with_gyr_par_point_mutation": len(self.point_keys),
            "has_gyr_par_point_mutations": bool(self.point_keys),
        }
