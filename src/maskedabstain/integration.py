"""Deterministic, inspection-grade integration of Candidate A inputs.

Joins the committed Candidate A BioSample manifest (view A: raw
``resistance_phenotype`` on CLSI-labelled rows), the committed all-pair-rows
extract, the unique-assembly manifest and optional external tables.

Rules (docs/INTEGRATION_PLAN.md):
- Nothing is recoded, deduplicated, dropped or imputed. Original label strings are
  kept; ``y_resistant_view_A`` is a convenience 1/0 derived only from the exact
  strings "resistant"/"susceptible" and is NOT a D-010 decision.
- Censored and exact MIC records stay distinguishable (``measurement_type``).
- Matching is by explicit accession keys; unmatched, duplicated and conflicting
  records are counted and reported, never resolved.
- ``isolate_string_n_biosamples`` is a leakage-risk FLAG for later grouping, not a
  deduplication.
- No genome QC status is asserted. Retrieval evidence is attached only where a
  row-level record is supplied.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

CENSORED_SIGNS = {"<", "<=", ">", ">="}
EXACT_SIGNS = {"=", "=="}
MISSING_TOKENS = {"", "(missing)", "(null)", "<null>", "nan", "none"}
MULTI_TOKEN = "(multiple_values)"
LABELS_BINARY = {"resistant": 1, "susceptible": 0}


def _norm(value) -> str:
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return ""
    return str(value).strip().lower()


def measurement_type(sign, value, units) -> str:
    """exact | censored | no_measurement | multiple_values | other_sign."""
    s = str(sign).strip()
    if s == MULTI_TOKEN or str(value).strip() == MULTI_TOKEN or str(units).strip() == MULTI_TOKEN:
        return "multiple_values"
    if _norm(sign) in MISSING_TOKENS and _norm(value) in MISSING_TOKENS:
        return "no_measurement"
    if s in EXACT_SIGNS:
        return "exact"
    if s in CENSORED_SIGNS:
        return "censored"
    if _norm(sign) in MISSING_TOKENS:
        return "no_sign"
    return "other_sign"


def rederive_view_a(all_rows: pd.DataFrame) -> pd.DataFrame:
    """Re-derive view-A binary-eligible BioSamples from the all-pair-rows extract.

    A BioSample qualifies when it has >=1 row with trimmed/lowercased
    ``ast_standard == clsi`` and a non-empty raw label, all such non-empty labels
    agree, and the label is exactly resistant or susceptible (D-014).
    """
    df = all_rows.copy()
    df["_std"] = df["ast_standard"].map(_norm)
    df["_lab"] = df["resistance_phenotype"].map(_norm)
    sub = df[(df["_std"] == "clsi") & (df["_lab"] != "")]
    g = sub.groupby("BioSample_ID")["_lab"].agg(lambda s: sorted(set(s)))
    consistent = g[g.map(len) == 1].map(lambda v: v[0])
    out = consistent[consistent.isin(LABELS_BINARY)]
    return out.rename("label_rederived").reset_index().sort_values("BioSample_ID")


def cross_standard_conflicts(all_rows: pd.DataFrame, eligible_ids) -> pd.DataFrame:
    """For eligible BioSamples, report non-CLSI rows whose raw label differs.

    Informational only. These BioSamples are NOT removed or relabelled.
    """
    df = all_rows[all_rows["BioSample_ID"].isin(set(eligible_ids))].copy()
    df["_std"] = df["ast_standard"].map(_norm)
    df["_lab"] = df["resistance_phenotype"].map(_norm)
    clsi = df[(df["_std"] == "clsi") & (df["_lab"] != "")].groupby("BioSample_ID")["_lab"].first()
    other = df[(df["_std"] != "clsi") & (df["_lab"] != "")].copy()
    other["_clsi_label"] = other["BioSample_ID"].map(clsi)
    other = other[other["_lab"] != other["_clsi_label"]]
    return (
        other.groupby("BioSample_ID")
        .agg(
            n_other_rows_disagreeing=("_lab", "size"),
            other_standards=("_std", lambda s: ";".join(sorted(set(s)))),
            other_labels=("_lab", lambda s: ";".join(sorted(set(s)))),
        )
        .reset_index()
    )


def build_integrated(
    manifest: pd.DataFrame,
    all_rows: pd.DataFrame,
    unique_assemblies: pd.DataFrame,
    retrieval_rows: pd.DataFrame | None = None,
) -> pd.DataFrame:
    m = manifest.copy()
    m["BioSample_ID"] = m["BioSample_ID"].astype(str).str.strip()
    m = m.sort_values("BioSample_ID", kind="mergesort").reset_index(drop=True)

    out = pd.DataFrame({"BioSample_ID": m["BioSample_ID"]})
    out["label_original"] = m["resistance_phenotype"]
    out["label_view"] = m["phenotype_view"]
    out["y_resistant_view_A"] = out["label_original"].map(lambda v: LABELS_BINARY.get(_norm(v), np.nan))

    # genome side: explicit accession keys only
    acc = m["assembly_accessions"].astype(str).str.strip()
    out["assembly_accession"] = acc.where(~acc.str.lower().isin(MISSING_TOKENS), "")
    out["assembly_accession_count"] = pd.to_numeric(m["assembly_accession_count"], errors="coerce")
    out["assembly_listed"] = m["assembly_listed"].astype(str).str.lower().eq("true")
    out["linkage_status"] = m["linkage_status"]

    ua = unique_assemblies.rename(columns={"assembly_accession": "assembly_accession"})
    ua = ua[["assembly_accession", "biosample_count", "mapping_class"]]
    out = out.merge(ua, on="assembly_accession", how="left", validate="m:1")
    out["in_unique_assembly_manifest"] = out["mapping_class"].notna()

    if retrieval_rows is not None and len(retrieval_rows):
        r = retrieval_rows.drop_duplicates("accession", keep="first")[
            ["accession", "outcome", "http_status", "payload_sha256", "fasta_sha256", "fasta_parse_result"]
        ].rename(
            columns={
                "accession": "assembly_accession",
                "outcome": "retrieval_row_outcome",
                "http_status": "retrieval_http_status",
                "payload_sha256": "retrieval_payload_sha256",
                "fasta_sha256": "retrieval_fasta_sha256",
                "fasta_parse_result": "retrieval_fasta_parse_result",
            }
        )
        out = out.merge(r, on="assembly_accession", how="left")
        out["retrieval_row_level_evidence"] = out["retrieval_row_outcome"].notna()
    else:
        out["retrieval_row_level_evidence"] = False

    # measurement provenance (kept as recorded; never replaced by an exact MIC)
    out["mic_value"] = m["MIC_measurement"]
    out["mic_sign"] = m["MIC_measurement_sign"]
    out["mic_units"] = m["MIC_units"]
    out["measurement_type"] = [
        measurement_type(s, v, u)
        for s, v, u in zip(m["MIC_measurement_sign"], m["MIC_measurement"], m["MIC_units"])
    ]
    out["is_censored_measurement"] = out["measurement_type"].eq("censored")

    for col in [
        "AST_standard", "country", "ISO_country_code", "geographical_region", "publication",
        "database", "laboratory_typing_method", "platform", "collection_year", "isolate",
        "isolation_source_category", "SRA_accession", "pair_row_count", "CLSI_view_row_count",
    ]:
        out[col] = m[col]

    # leakage-risk flag (NOT deduplication): isolate strings shared across BioSamples
    iso = all_rows[["BioSample_ID", "isolate"]].copy()
    iso["_iso"] = iso["isolate"].map(_norm)
    iso = iso[~iso["_iso"].isin(MISSING_TOKENS)].drop_duplicates(["BioSample_ID", "_iso"])
    counts = iso.groupby("_iso")["BioSample_ID"].nunique().rename("isolate_string_n_biosamples")
    iso = iso.merge(counts, left_on="_iso", right_index=True)
    per_bs = iso.groupby("BioSample_ID")["isolate_string_n_biosamples"].max()
    out["isolate_string_n_biosamples"] = out["BioSample_ID"].map(per_bs).fillna(0).astype(int)

    conflicts = cross_standard_conflicts(all_rows, out["BioSample_ID"])
    out = out.merge(conflicts, on="BioSample_ID", how="left")
    out["n_other_rows_disagreeing"] = out["n_other_rows_disagreeing"].fillna(0).astype(int)
    return out


def match_gene_table(integrated: pd.DataFrame, genes: pd.DataFrame, key_col: str, key_type: str):
    """Match an external gene/feature table by an explicit key. Returns (integrated, audit).

    key_type: 'assembly' (compare with assembly_accession) or 'biosample'.
    Rows are never dropped or deduplicated; counts are reported.
    """
    if key_type not in {"assembly", "biosample"}:
        raise ValueError("key_type must be 'assembly' or 'biosample'")
    if key_col not in genes.columns:
        raise KeyError(f"gene table has no column {key_col!r}")
    ref = "assembly_accession" if key_type == "assembly" else "BioSample_ID"
    keys = genes[key_col].astype(str).str.strip()
    nonempty = keys[keys != ""]
    n_by_key = nonempty.value_counts()
    ours = integrated[ref].astype(str)
    ours_nonempty = ours[ours != ""]
    out = integrated.copy()
    out["gene_table_n_rows"] = ours.map(n_by_key).fillna(0).astype(int)
    out["gene_table_matched"] = out["gene_table_n_rows"] > 0
    audit = {
        "key_column": key_col,
        "key_type": key_type,
        "gene_table_rows": int(len(genes)),
        "gene_table_rows_with_empty_key": int((keys == "").sum()),
        "gene_table_distinct_keys": int(n_by_key.size),
        "integrated_biosamples": int(len(out)),
        "integrated_with_nonempty_key": int(len(ours_nonempty)),
        "integrated_biosamples_matched": int(out["gene_table_matched"].sum()),
        "integrated_biosamples_unmatched_with_key": int(
            ((~out["gene_table_matched"]) & (ours != "")).sum()
        ),
        "gene_table_keys_not_in_candidate_a": int((~n_by_key.index.isin(set(ours_nonempty))).sum()),
        "gene_table_rows_not_in_candidate_a": int(
            n_by_key[~n_by_key.index.isin(set(ours_nonempty))].sum()
        ),
    }
    return out, audit


def integration_audit(integrated: pd.DataFrame, rederived: pd.DataFrame, unique_assemblies: pd.DataFrame) -> dict:
    ids = set(integrated["BioSample_ID"])
    rd = set(rederived["BioSample_ID"])
    lab = integrated.set_index("BioSample_ID")["label_original"].map(_norm)
    rd_lab = rederived.set_index("BioSample_ID")["label_rederived"]
    common = sorted(ids & rd)
    mismatch = int((lab.loc[common] != rd_lab.loc[common]).sum()) if common else 0
    listed = integrated[integrated["assembly_listed"]]
    ua_ids = set(unique_assemblies["assembly_accession"])
    own_acc = set(listed["assembly_accession"])
    return {
        "n_integrated_biosamples": int(len(integrated)),
        "n_unique_biosample_ids": int(integrated["BioSample_ID"].nunique()),
        "n_resistant": int((integrated["y_resistant_view_A"] == 1).sum()),
        "n_susceptible": int((integrated["y_resistant_view_A"] == 0).sum()),
        "n_label_not_binary": int(integrated["y_resistant_view_A"].isna().sum()),
        "n_assembly_listed": int(len(listed)),
        "n_assembly_listed_resistant": int((listed["y_resistant_view_A"] == 1).sum()),
        "n_assembly_listed_susceptible": int((listed["y_resistant_view_A"] == 0).sum()),
        "n_missing_assembly": int((~integrated["assembly_listed"]).sum()),
        "n_duplicate_assembly_accessions_among_listed": int(listed["assembly_accession"].duplicated().sum()),
        "n_listed_not_in_unique_assembly_manifest": int(len(own_acc - ua_ids)),
        "n_unique_assembly_manifest_not_in_integrated": int(len(ua_ids - own_acc)),
        "n_unique_assembly_manifest_non_one_to_one": int((unique_assemblies["mapping_class"] != "one_to_one").sum()),
        "reconciliation_rederived_view_a_n": int(len(rederived)),
        "reconciliation_only_in_manifest": int(len(ids - rd)),
        "reconciliation_only_in_rederived": int(len(rd - ids)),
        "reconciliation_label_mismatches": mismatch,
        "measurement_type_counts": {k: int(v) for k, v in integrated["measurement_type"].value_counts().items()},
        "measurement_type_by_label": {
            f"{t}|{l}": int(n)
            for (t, l), n in integrated.groupby(["measurement_type", "label_original"]).size().items()
        },
        "n_with_row_level_retrieval_evidence": int(integrated["retrieval_row_level_evidence"].sum()),
        "n_biosamples_with_other_rows_disagreeing_label": int((integrated["n_other_rows_disagreeing"] > 0).sum()),
        "n_biosamples_isolate_string_shared": int((integrated["isolate_string_n_biosamples"] > 1).sum()),
        "n_isolate_metadata_missing": int(integrated["isolate"].astype(str).str.lower().isin(MISSING_TOKENS).sum()),
        "missing_by_field": {
            c: int(integrated[c].astype(str).str.lower().isin(MISSING_TOKENS | {MULTI_TOKEN}).sum())
            for c in ["country", "publication", "database", "laboratory_typing_method", "platform", "collection_year"]
        },
        "qc_status": "NOT_RUN (explicitly authorized no-QC-gate decision; no genome is claimed QC-passed)",
    }
