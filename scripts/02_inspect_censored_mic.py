"""Inspection-only analysis of four ciprofloxacin MIC categories and phenotype views."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import pathlib
import platform
import subprocess
import sys
import html
from datetime import datetime, timezone
from decimal import Decimal, InvalidOperation


CATEGORIES = ("le_0.5", "exact_0.5", "le_1", "exact_1")
SPECIES = "Escherichia coli"
ANTIBIOTIC = "ciprofloxacin"
LABELS = ("resistance_phenotype", "Updated_phenotype_CLSI", "Updated_phenotype_EUCAST")
METADATA = (
    "ast_standard",
    "laboratory_typing_method",
    "platform",
    "database",
    "collection_year",
    "AMR_associated_publications",
)
CORE_MATCH = METADATA[:4] + ("AMR_associated_publications",)
VIEWS = (
    ("A_resistance_phenotype_CLSI_rows", "resistance_phenotype", "clsi"),
    ("B_resistance_phenotype_EUCAST_rows", "resistance_phenotype", "eucast"),
    ("C_Updated_phenotype_CLSI", "Updated_phenotype_CLSI", None),
    ("D_Updated_phenotype_EUCAST", "Updated_phenotype_EUCAST", None),
)
REQUIRED = {
    "BioSample_ID",
    "assembly_ID",
    "species",
    "antibiotic_name",
    "measurement",
    "measurement_sign",
    "measurement_units",
    *LABELS,
    *METADATA,
}


def _missing(value) -> bool:
    if value is None:
        return True
    try:
        import pandas as pd

        result = pd.isna(value)
        return bool(result)
    except (TypeError, ValueError):
        pass
    return False


def normalize(value) -> str:
    """Normalize only for grouping/comparison; original values remain unchanged."""
    if _missing(value):
        return "(NULL)"
    value = str(value).strip()
    return value.lower() if value else "(empty)"


def classify_measurement(sign, measurement, units) -> str | None:
    """Return one exact reported category; do not infer an unreported MIC."""
    if normalize(units) != "mg/l":
        return None
    operator = normalize(sign).replace("≤", "<=").replace("＝", "=")
    if operator == "=":
        operator = "=="
    try:
        number = Decimal(str(measurement).strip())
    except (InvalidOperation, TypeError, ValueError):
        return None
    if not number.is_finite():
        return None
    if operator == "<=" and number == Decimal("0.5"):
        return "le_0.5"
    if operator == "<=" and number == Decimal("1"):
        return "le_1"
    if operator == "==" and number == Decimal("0.5"):
        return "exact_0.5"
    if operator == "==" and number == Decimal("1"):
        return "exact_1"
    return None


def _measurement_exclusion_reason(sign, measurement, units) -> str:
    if normalize(measurement) in ("(NULL)", "(empty)"):
        return "missing_measurement"
    try:
        number = Decimal(str(measurement).strip())
    except (InvalidOperation, TypeError, ValueError):
        return "malformed_measurement"
    if not number.is_finite():
        return "malformed_measurement"
    normalized_units = normalize(units)
    if normalized_units in ("(NULL)", "(empty)"):
        return "missing_units"
    if normalized_units != "mg/l":
        return "non_mg_l_units"
    operator = normalize(sign).replace("≤", "<=").replace("＝", "=")
    if operator not in ("=", "==", "<", "<=", ">", ">=", "≥"):
        return "missing_or_unsupported_operator"
    return "valid_mg_l_observation_outside_four_categories"


def _exclusion_summary(frame):
    excluded = frame[frame["measurement_category"].isna()]
    rows = []
    for reason, group in excluded.groupby("measurement_exclusion_reason", sort=True):
        rows.append(
            {
                "reason": reason,
                "n_observations": len(group),
                "n_distinct_biosamples": group["BioSample_ID"].nunique(dropna=True),
                "n_rows_missing_biosample_id": int(group["BioSample_ID"].isna().sum()),
            }
        )
    import pandas as pd

    return pd.DataFrame(
        rows,
        columns=(
            "reason",
            "n_observations",
            "n_distinct_biosamples",
            "n_rows_missing_biosample_id",
        ),
    )


def _rate(numerator: int, denominator: int) -> float | None:
    return round(numerator / denominator, 6) if denominator else None


def _label_counts(frame, field: str, prefix: str) -> dict:
    values = frame[field].map(normalize)
    out = {}
    for label in ("resistant", "intermediate", "susceptible"):
        out[f"{prefix}_{label}"] = int((values == label).sum())
    out[f"{prefix}_other"] = int((~values.isin((*("resistant", "intermediate", "susceptible"), "(NULL)", "(empty)"))).sum())
    out[f"{prefix}_missing"] = int(values.isin(("(NULL)", "(empty)")).sum())
    return out


def _discordance(frame, updated: str, prefix: str) -> dict:
    raw = frame["resistance_phenotype"].map(normalize)
    revised = frame[updated].map(normalize)
    compared = ~(raw.isin(("(NULL)", "(empty)")) | revised.isin(("(NULL)", "(empty)")))
    disagreement = compared & (raw != revised)
    n_compared = int(compared.sum())
    n_disagree = int(disagreement.sum())
    return {
        f"{prefix}_compared": n_compared,
        f"{prefix}_compared_biosamples": int(
            frame.loc[compared, "BioSample_ID"].nunique(dropna=True)
        ),
        f"{prefix}_disagreements": n_disagree,
        f"{prefix}_disagreeing_biosamples": int(
            frame.loc[disagreement, "BioSample_ID"].nunique(dropna=True)
        ),
        f"{prefix}_disagreement_rate": _rate(n_disagree, n_compared),
    }


def _category_rows(frame, category):
    return frame[frame["measurement_category"] == category]


def _count_table(frame):
    rows = []
    biosamples_with_assembly = set(
        frame.loc[frame["_assembly_listed"], "BioSample_ID"].dropna()
    )
    assemblies_by_biosample = (
        frame[frame["BioSample_ID"].notna() & frame["_assembly_listed"]]
        .groupby("BioSample_ID")["assembly_ID"]
        .agg(lambda values: set(values.dropna()))
        .to_dict()
    )
    for category in CATEGORIES:
        part = _category_rows(frame, category)
        biosamples = set(part["BioSample_ID"].dropna())
        assembly_biosamples = biosamples & biosamples_with_assembly
        assemblies = {
            assembly
            for biosample in biosamples
            for assembly in assemblies_by_biosample.get(biosample, set())
        }
        row = {
            "category": category,
            "n_observations": len(part),
            "n_distinct_biosamples": len(biosamples),
            "n_rows_missing_biosample_id": int(part["BioSample_ID"].isna().sum()),
            "n_distinct_assembly_accessions": len(assemblies),
            "n_assembly_listed_biosamples": len(assembly_biosamples),
        }
        for field, prefix in (
            ("resistance_phenotype", "raw"),
            ("Updated_phenotype_CLSI", "updated_clsi"),
            ("Updated_phenotype_EUCAST", "updated_eucast"),
        ):
            row.update(_label_counts(part, field, prefix))
        row.update(_discordance(part, "Updated_phenotype_CLSI", "raw_vs_updated_clsi"))
        row.update(_discordance(part, "Updated_phenotype_EUCAST", "raw_vs_updated_eucast"))
        rows.append(row)
    import pandas as pd

    return pd.DataFrame(rows)


def _operator_summary(frame, mic_only=False):
    import pandas as pd

    rows = []
    scope = "mg_l_only" if mic_only else "all_reported_units"
    if mic_only:
        frame = frame[frame["measurement_units"].map(normalize) == "mg/l"]
    operators = frame["measurement_sign"].map(normalize)
    all_group = "all_mg_l_rows" if mic_only else "all_rows"
    groups = (
        (all_group, frame.index.to_series().map(lambda _: True)),
        ("exact_operator", operators.isin(("=", "=="))),
        ("censored_operator", operators.isin(("<", "<=", "≤", ">", ">=", "≥"))),
        ("other_or_missing_operator", ~operators.isin(("=", "==", "<", "<=", "≤", ">", ">=", "≥"))),
    )
    assemblies_by_biosample = (
        frame[frame["BioSample_ID"].notna() & frame["_assembly_listed"]]
        .groupby("BioSample_ID")["assembly_ID"]
        .agg(lambda values: set(values.dropna()))
        .to_dict()
    )
    for group_name, mask in groups:
        part = frame.loc[mask].copy()
        biosamples = set(part["BioSample_ID"].dropna())
        row = {
            "operator_group": group_name,
            "measurement_scope": scope,
            "n_observations": len(part),
            "n_distinct_biosamples": len(biosamples),
            "n_rows_missing_biosample_id": int(part["BioSample_ID"].isna().sum()),
            "n_assembly_listed_biosamples": sum(
                bool(assemblies_by_biosample.get(biosample)) for biosample in biosamples
            ),
        }
        for field, prefix in (
            ("resistance_phenotype", "raw"),
            ("Updated_phenotype_CLSI", "updated_clsi"),
            ("Updated_phenotype_EUCAST", "updated_eucast"),
        ):
            row.update(_label_counts(part, field, prefix))
        row.update(_discordance(part, "Updated_phenotype_CLSI", "raw_vs_updated_clsi"))
        row.update(_discordance(part, "Updated_phenotype_EUCAST", "raw_vs_updated_eucast"))
        rows.append(row)
    return pd.DataFrame(rows)


def _metadata_tables(frame):
    rows, missing_rows = [], []
    for category in CATEGORIES:
        part = _category_rows(frame, category)
        for field in METADATA:
            values = part[field].map(normalize)
            for value, group in part.groupby(values, sort=True, dropna=False):
                row = {
                    "category": category,
                    "metadata_field": field,
                    "metadata_value": value,
                    "n_observations": len(group),
                    "n_distinct_biosamples": group["BioSample_ID"].nunique(dropna=True),
                }
                for name, prefix in (
                    ("resistance_phenotype", "raw"),
                    ("Updated_phenotype_CLSI", "updated_clsi"),
                    ("Updated_phenotype_EUCAST", "updated_eucast"),
                ):
                    row.update(_label_counts(group, name, prefix))
                row.update(_discordance(group, "Updated_phenotype_CLSI", "raw_vs_updated_clsi"))
                row.update(_discordance(group, "Updated_phenotype_EUCAST", "raw_vs_updated_eucast"))
                rows.append(row)
            missing = part[values.isin(("(NULL)", "(empty)"))]
            missing_rows.append(
                {
                    "category": category,
                    "metadata_field": field,
                    "n_missing_observations": len(missing),
                    "n_biosamples_with_missing_metadata": missing["BioSample_ID"].nunique(dropna=True),
                }
            )
    import pandas as pd

    return pd.DataFrame(rows), pd.DataFrame(missing_rows)


def _overlap_table(frame):
    category_samples = {
        category: set(_category_rows(frame, category)["BioSample_ID"].dropna())
        for category in CATEGORIES
    }
    rows = []
    for index, first in enumerate(CATEGORIES):
        for second in CATEGORIES[index + 1 :]:
            rows.append(
                {
                    "category_a": first,
                    "category_b": second,
                    "n_biosamples_a": len(category_samples[first]),
                    "n_biosamples_b": len(category_samples[second]),
                    "n_biosamples_in_both": len(category_samples[first] & category_samples[second]),
                }
            )
    import pandas as pd

    return pd.DataFrame(rows)


def _view_tables(frame):
    import pandas as pd

    assembly_by_sample = (
        frame.dropna(subset=["BioSample_ID"])
        .groupby("BioSample_ID")["_assembly_listed"]
        .any()
        .to_dict()
    )
    details, summaries = [], []
    for view_name, label_field, required_standard in VIEWS:
        rows = frame
        if required_standard is not None:
            rows = rows[rows["ast_standard"].map(normalize) == required_standard]
        rows = rows[~rows[label_field].map(normalize).isin(("(NULL)", "(empty)"))]
        rows = rows.dropna(subset=["BioSample_ID"])
        by_sample = {}
        for biosample, group in rows.groupby("BioSample_ID", sort=False):
            labels = sorted(set(group[label_field].map(normalize)))
            measurement_types = sorted(set(group["measurement_category"].fillna("other_or_uncategorized")))
            status = "conflicting" if len(labels) > 1 else labels[0]
            by_sample[biosample] = {
                "labels": labels,
                "status": status,
                "measurement_types": measurement_types,
                "n_labelled_observations": len(group),
                "assembly_listed": bool(assembly_by_sample.get(biosample, False)),
            }
        for category in CATEGORIES:
            selected = [
                (biosample, info)
                for biosample, info in by_sample.items()
                if category in info["measurement_types"]
            ]
            row = {
                "view": view_name,
                "category": category,
                "n_biosamples": len(selected),
                "n_assembly_listed_biosamples": sum(info["assembly_listed"] for _, info in selected),
                "n_biosamples_with_multiple_labelled_observations": sum(
                    info["n_labelled_observations"] > 1 for _, info in selected
                ),
                "n_biosamples_with_mixed_measurement_categories": sum(
                    len(info["measurement_types"]) > 1 for _, info in selected
                ),
                "n_conflicting_biosamples": sum(info["status"] == "conflicting" for _, info in selected),
            }
            for label in ("resistant", "intermediate", "susceptible"):
                row[f"n_{label}_biosamples"] = sum(info["status"] == label for _, info in selected)
            row["n_other_consistent_biosamples"] = sum(
                info["status"] not in ("conflicting", "resistant", "intermediate", "susceptible")
                for _, info in selected
            )
            summaries.append(row)
            for biosample, info in selected:
                details.append(
                    {
                        "view": view_name,
                        "category": category,
                        "BioSample_ID": biosample,
                        "label_status": info["status"],
                        "labels_normalized": "|".join(info["labels"]),
                        "n_labelled_observations": info["n_labelled_observations"],
                        "measurement_categories": "|".join(info["measurement_types"]),
                        "has_mixed_measurement_categories": len(info["measurement_types"]) > 1,
                        "assembly_listed": info["assembly_listed"],
                    }
                )
    return pd.DataFrame(summaries), pd.DataFrame(details)


def _view_overall(frame):
    import pandas as pd

    assembly_by_sample = (
        frame.dropna(subset=["BioSample_ID"])
        .groupby("BioSample_ID")["_assembly_listed"]
        .any()
        .to_dict()
    )
    summaries = []
    for view_name, label_field, required_standard in VIEWS:
        rows = frame
        if required_standard is not None:
            rows = rows[rows["ast_standard"].map(normalize) == required_standard]
        labelled = rows[
            ~rows[label_field].map(normalize).isin(("(NULL)", "(empty)"))
        ].dropna(subset=["BioSample_ID"])
        sample_status = {}
        for biosample, group in labelled.groupby("BioSample_ID", sort=False):
            labels = set(group[label_field].map(normalize))
            sample_status[biosample] = (
                "conflicting" if len(labels) > 1 else next(iter(labels))
            )
        row = {
            "view": view_name,
            "label_field": label_field,
            "n_view_observations": len(rows),
            "n_view_biosamples": rows["BioSample_ID"].nunique(dropna=True),
            "n_labelled_biosamples": len(sample_status),
            "n_conflicting_biosamples": sum(
                status == "conflicting" for status in sample_status.values()
            ),
            "n_consistent_biosamples": sum(
                status != "conflicting" for status in sample_status.values()
            ),
        }
        row["n_binary_eligible_biosamples"] = sum(
            status in ("resistant", "susceptible")
            for status in sample_status.values()
        )
        for label in ("resistant", "intermediate", "susceptible"):
            samples = [
                sample for sample, status in sample_status.items() if status == label
            ]
            row[f"n_{label}_biosamples"] = len(samples)
            row[f"n_{label}_assembly_listed_biosamples"] = sum(
                bool(assembly_by_sample.get(sample)) for sample in samples
            )
        row["n_binary_assembly_listed_biosamples"] = sum(
            bool(assembly_by_sample.get(sample))
            for sample, status in sample_status.items()
            if status in ("resistant", "susceptible")
        )
        summaries.append(row)
    return pd.DataFrame(summaries)


def _view_operator_summary(frame):
    import pandas as pd

    assembly_by_sample = (
        frame.dropna(subset=["BioSample_ID"])
        .groupby("BioSample_ID")["_assembly_listed"]
        .any()
        .to_dict()
    )
    summaries = []
    for view_name, label_field, required_standard in VIEWS:
        rows = frame
        if required_standard is not None:
            rows = rows[rows["ast_standard"].map(normalize) == required_standard]
        rows = rows[
            ~rows[label_field].map(normalize).isin(("(NULL)", "(empty)"))
        ].dropna(subset=["BioSample_ID"])
        for biosample, group in rows.groupby("BioSample_ID", sort=False):
            labels = set(group[label_field].map(normalize))
            mic_rows = group[group["measurement_units"].map(normalize) == "mg/l"]
            signs = mic_rows["measurement_sign"].map(normalize)
            n_exact = int(signs.isin(("=", "==")).sum())
            n_censored = int(signs.isin(("<", "<=", "≤", ">", ">=", "≥")).sum())
            n_mic_rows = len(mic_rows)
            n_target = int(
                mic_rows["measurement_category"].isin(("le_0.5", "le_1")).sum()
            )
            n_labelled_rows = len(group)
            measurement_type = (
                "censored_only"
                if n_censored > 0 and n_exact == 0
                else "censored_and_exact"
                if n_censored > 0 and n_exact > 0
                else "exact_only"
                if n_exact > 0
                else "other_or_missing_mic_operator"
                if n_mic_rows > 0
                else "no_mg_l_measurement"
            )
            target_exposure = (
                "all_labelled_rows_are_le05_le1"
                if n_target == n_labelled_rows
                else "all_mic_rows_are_le05_le1_with_non_mic_rows"
                if n_target > 0 and n_target == n_mic_rows
                else "some_labelled_rows_are_le05_le1"
                if n_target > 0
                else "none"
            )
            summaries.append(
                {
                    "view": view_name,
                    "BioSample_ID": biosample,
                    "label_status": (
                        "conflicting" if len(labels) > 1 else next(iter(labels))
                    ),
                    "measurement_type": measurement_type,
                    "target_interval_exposure": target_exposure,
                    "n_labelled_observations": n_labelled_rows,
                    "n_mg_l_observations": n_mic_rows,
                    "n_exact_mg_l_observations": n_exact,
                    "n_censored_mg_l_observations": n_censored,
                    "assembly_listed": bool(assembly_by_sample.get(biosample, False)),
                }
            )
    detail = pd.DataFrame(summaries)
    if detail.empty:
        return pd.DataFrame(
            columns=[
                "view",
                "measurement_type",
                "target_interval_exposure",
                "label_status",
                "n_biosamples",
                "n_assembly_listed",
                "n_labelled_observations",
                "n_biosamples_with_multiple_labelled_observations",
            ]
        )
    return (
        detail.groupby(
            ["view", "measurement_type", "target_interval_exposure", "label_status"],
            dropna=False,
            sort=True,
        )
        .agg(
            n_biosamples=("BioSample_ID", "nunique"),
            n_assembly_listed=("assembly_listed", "sum"),
            n_labelled_observations=("n_labelled_observations", "sum"),
            n_mg_l_observations=("n_mg_l_observations", "sum"),
            n_exact_mg_l_observations=("n_exact_mg_l_observations", "sum"),
            n_censored_mg_l_observations=("n_censored_mg_l_observations", "sum"),
            n_biosamples_with_multiple_labelled_observations=(
                "n_labelled_observations",
                lambda counts: int((counts > 1).sum()),
            ),
        )
        .reset_index()
    )


def _group_outcomes(frame, label):
    values = frame[label].map(normalize)
    result = {}
    for value in ("resistant", "intermediate", "susceptible"):
        result[value] = int((values == value).sum())
    denominator = int((~values.isin(("(NULL)", "(empty)"))).sum())
    result["n_labelled"] = denominator
    result["resistant_rate_among_labelled"] = _rate(result["resistant"], denominator)
    return result


def _matched_tables(frame):
    import pandas as pd

    comparisons = (
        ("le_0.5_vs_exact_0.5", "le_0.5", "exact_0.5"),
        ("le_1_vs_exact_1", "le_1", "exact_1"),
    )
    schemes = (
        ("ast_standard_and_method", ("ast_standard", "laboratory_typing_method")),
        (
            "standard_method_platform",
            ("ast_standard", "laboratory_typing_method", "platform"),
        ),
        (
            "standard_method_platform_database",
            ("ast_standard", "laboratory_typing_method", "platform", "database"),
        ),
        ("platform_only", ("platform",)),
        ("database_only", ("database",)),
        ("publication_only", ("AMR_associated_publications",)),
        ("core_metadata", CORE_MATCH),
        ("core_metadata_plus_year", CORE_MATCH + ("collection_year",)),
    )
    detail_rows, summary_rows = [], []
    for comparison, left_category, right_category in comparisons:
        for scheme_name, metadata_fields in schemes:
            relevant = frame[frame["measurement_category"].isin((left_category, right_category))]
            valid = relevant[
                relevant[list(metadata_fields)]
                .apply(lambda column: column.map(normalize).isin(("(NULL)", "(empty)")))
                .sum(axis=1)
                .eq(0)
            ]
            valid = valid.copy()
            valid["_match_key"] = list(
                zip(*(valid[field].map(normalize) for field in metadata_fields))
            )
            buckets = {}
            for key, group in valid.groupby("_match_key", sort=True, dropna=False):
                for category, category_group in group.groupby("measurement_category", sort=True):
                    buckets.setdefault(key, {})[category] = category_group
            matched_keys = [
                key for key, values in buckets.items()
                if left_category in values and right_category in values
            ]
            rate_differences = []
            total_category_rows = {left_category: 0, right_category: 0}
            all_valid_category_rows = {
                category: int((valid["measurement_category"] == category).sum())
                for category in (left_category, right_category)
            }
            left_only_groups = sum(
                left_category in values and right_category not in values
                for values in buckets.values()
            )
            right_only_groups = sum(
                right_category in values and left_category not in values
                for values in buckets.values()
            )
            for key in matched_keys:
                for category in (left_category, right_category):
                    group = buckets[key][category]
                    outcomes = _group_outcomes(group, "Updated_phenotype_EUCAST")
                    raw_outcomes = _group_outcomes(group, "resistance_phenotype")
                    row = {
                        "comparison": comparison,
                        "matching_scheme": scheme_name,
                        "category": category,
                        "n_observations": len(group),
                        "n_distinct_biosamples": group["BioSample_ID"].nunique(dropna=True),
                        **{f"match_{field}": value for field, value in zip(metadata_fields, key)},
                        **{f"updated_eucast_{name}": value for name, value in outcomes.items()},
                        **{f"raw_{name}": value for name, value in raw_outcomes.items()},
                    }
                    detail_rows.append(row)
                    total_category_rows[category] += len(group)
                left = _group_outcomes(buckets[key][left_category], "Updated_phenotype_EUCAST")
                right = _group_outcomes(buckets[key][right_category], "Updated_phenotype_EUCAST")
                if left["resistant_rate_among_labelled"] is not None and right["resistant_rate_among_labelled"] is not None:
                    rate_differences.append(
                        right["resistant_rate_among_labelled"] - left["resistant_rate_among_labelled"]
                    )
            summary_rows.append(
                {
                    "comparison": comparison,
                    "matching_scheme": scheme_name,
                    "matching_fields": "|".join(metadata_fields),
                    "n_common_groups": len(matched_keys),
                    f"n_{left_category}_observations_in_common_groups": total_category_rows[left_category],
                    f"n_{right_category}_observations_in_common_groups": total_category_rows[right_category],
                    f"n_{left_category}_observations_without_matched_stratum": (
                        all_valid_category_rows[left_category] - total_category_rows[left_category]
                    ),
                    f"n_{right_category}_observations_without_matched_stratum": (
                        all_valid_category_rows[right_category] - total_category_rows[right_category]
                    ),
                    "n_left_only_groups": left_only_groups,
                    "n_right_only_groups": right_only_groups,
                    "n_rows_excluded_for_missing_match_metadata": len(relevant) - len(valid),
                    "mean_group_difference_updated_eucast_resistant_rate_right_minus_left": (
                        round(sum(rate_differences) / len(rate_differences), 6) if rate_differences else None
                    ),
                    "groups_with_comparable_updated_eucast_rates": len(rate_differences),
                    "interpretation": "descriptive matched-strata comparison; not causal",
                }
            )
    return pd.DataFrame(detail_rows), pd.DataFrame(summary_rows)


def analyze(frame):
    import pandas as pd

    missing_columns = sorted(REQUIRED - set(frame.columns))
    if missing_columns:
        raise ValueError(f"Input parquet is missing required columns: {', '.join(missing_columns)}")
    rows = frame.copy()
    rows["measurement_category"] = [
        classify_measurement(sign, measurement, units)
        for sign, measurement, units in zip(
            rows["measurement_sign"], rows["measurement"], rows["measurement_units"]
        )
    ]
    rows["measurement_exclusion_reason"] = [
        None
        if not pd.isna(category)
        else _measurement_exclusion_reason(sign, measurement, units)
        for category, sign, measurement, units in zip(
            rows["measurement_category"],
            rows["measurement_sign"],
            rows["measurement"],
            rows["measurement_units"],
        )
    ]
    rows["_assembly_listed"] = [
        not _missing(value) and str(value).strip() != "" for value in rows["assembly_ID"]
    ]
    metadata_stratification, metadata_missingness = _metadata_tables(rows)
    view_summary, view_detail = _view_tables(rows)
    matched_detail, matched_summary = _matched_tables(rows)
    return {
        "category_counts": _count_table(rows),
        "measurement_exclusion_summary": _exclusion_summary(rows),
        "operator_summary": _operator_summary(rows),
        "mic_operator_summary": _operator_summary(rows, mic_only=True),
        "metadata_stratification": metadata_stratification,
        "metadata_missingness": metadata_missingness,
        "biosample_overlap": _overlap_table(rows),
        "view_summary": view_summary,
        "view_biosample_detail": view_detail,
        "view_overall": _view_overall(rows),
        "view_operator_summary": _view_operator_summary(rows),
        "matched_group_detail": matched_detail,
        "matched_group_summary": matched_summary,
        "classified_rows": rows[rows["measurement_category"].notna()].copy(),
        "pair_rows": rows,
    }


def _write_figures(result, out):
    category_rows = result["category_counts"].to_dict(orient="records")
    colors = {
        "resistant": "#b2182b",
        "intermediate": "#fdae61",
        "susceptible": "#1a9850",
        "other_or_missing": "#bdbdbd",
    }
    width, left, bar_width, row_height = 1100, 300, 600, 38
    height = 115 + len(category_rows) * 2 * row_height
    pieces = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<style>text{font-family:Arial,sans-serif;font-size:14px}.title{font-size:20px;font-weight:bold}.small{font-size:12px}</style>',
        '<text x="20" y="30" class="title">Raw and updated EUCAST labels by MIC category</text>',
        '<text x="20" y="52" class="small">Counts are observations; each bar uses its category row count as denominator.</text>',
    ]
    legend_x = left
    for label, color in colors.items():
        pieces.append(f'<rect x="{legend_x}" y="66" width="12" height="12" fill="{color}"/>')
        pieces.append(f'<text x="{legend_x + 18}" y="77">{html.escape(label.replace("_", " "))}</text>')
        legend_x += 175
    row_y = 105
    for category in CATEGORIES:
        record = next(row for row in category_rows if row["category"] == category)
        denominator = int(record["n_observations"])
        for prefix, label in (("raw", "Raw phenotype"), ("updated_eucast", "Updated EUCAST")):
            counts = [
                int(record.get(f"{prefix}_{label_name}", 0) or 0)
                for label_name in ("resistant", "intermediate", "susceptible")
            ]
            counts.append(
                max(0, denominator - sum(counts))
            )
            pieces.append(
                f'<text x="20" y="{row_y + 17}">{html.escape(category)} — {label}</text>'
            )
            x = left
            for count, (label_name, color) in zip(
                counts, (*[(name, colors[name]) for name in ("resistant", "intermediate", "susceptible")], ("other/missing", colors["other_or_missing"]))
            ):
                if count:
                    segment_width = bar_width * count / denominator if denominator else 0
                    pieces.append(
                        f'<rect x="{x:.2f}" y="{row_y}" width="{segment_width:.2f}" height="22" fill="{color}">'
                        f'<title>{html.escape(label_name)}: {count} / {denominator}</title></rect>'
                    )
                    x += segment_width
            pieces.append(
                f'<text x="{left + bar_width + 12}" y="{row_y + 17}" class="small">{denominator}</text>'
            )
            row_y += row_height
    pieces.append("</svg>")
    (out / "mic_category_raw_vs_updated_eucast.svg").write_text("\n".join(pieces) + "\n")

    view_rows = result["view_summary"].to_dict(orient="records")
    width, left, bar_width, row_height = 1100, 480, 520, 30
    height = 100 + len(view_rows) * row_height
    pieces = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<style>text{font-family:Arial,sans-serif;font-size:12px}.title{font-size:20px;font-weight:bold}</style>',
        '<text x="20" y="30" class="title">Binary phenotype labels by view and MIC category</text>',
        '<text x="20" y="52">Resistant and susceptible BioSamples only; assembly listing is not genome QC.</text>',
    ]
    max_value = max(
        (
            int(row["n_resistant_biosamples"])
            + int(row["n_susceptible_biosamples"])
            for row in view_rows
        ),
        default=1,
    ) or 1
    y = 75
    for row in view_rows:
        label = f'{row["view"]} | {row["category"]}'
        pieces.append(f'<text x="20" y="{y + 13}">{html.escape(label)}</text>')
        total = 0
        for name, color in (("n_resistant_biosamples", colors["resistant"]), ("n_susceptible_biosamples", colors["susceptible"])):
            count = int(row[name])
            segment_width = bar_width * count / max_value
            if count:
                pieces.append(
                    f'<rect x="{left + total:.2f}" y="{y}" width="{segment_width:.2f}" height="18" fill="{color}">'
                    f'<title>{name}: {count}</title></rect>'
                )
                total += segment_width
        pieces.append(f'<text x="{left + total + 8:.2f}" y="{y + 13}">{int(row["n_resistant_biosamples"]) + int(row["n_susceptible_biosamples"])}</text>')
        y += row_height
    pieces.append("</svg>")
    (out / "phenotype_view_binary_counts.svg").write_text("\n".join(pieces) + "\n")


def _sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _json_safe(value):
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, list):
        return [_json_safe(item) for item in value]
    return value


def _git_value(*args):
    try:
        return subprocess.check_output(
            ["git", *args], cwd=pathlib.Path(__file__).resolve().parents[1], text=True
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _optional_command(*args):
    try:
        return subprocess.check_output(list(args), text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def _portable_command(command, input_path, out):
    input_resolved = input_path.resolve()
    output_resolved = out.resolve()
    portable = []
    for value in command:
        candidate = pathlib.Path(value)
        if candidate.is_absolute():
            resolved = candidate.resolve()
            if resolved == input_resolved:
                value = input_path.name
            elif resolved == output_resolved:
                value = out.name
            else:
                value = candidate.name
        portable.append(value)
    return portable


def _write_outputs(result, out, input_path, pair, command):
    out.mkdir(parents=True, exist_ok=False)
    names = {
        "category_counts": "category_counts.csv",
        "measurement_exclusion_summary": "measurement_exclusion_summary.csv",
        "operator_summary": "disagreement_by_operator.csv",
        "mic_operator_summary": "disagreement_by_mic_operator.csv",
        "metadata_stratification": "metadata_stratification.csv",
        "metadata_missingness": "metadata_missingness.csv",
        "biosample_overlap": "biosample_overlap.csv",
        "view_summary": "views_by_category.csv",
        "view_biosample_detail": "view_biosample_detail.csv",
        "view_overall": "views_overall.csv",
        "view_operator_summary": "views_by_operator.csv",
        "matched_group_detail": "matched_group_details.csv",
        "matched_group_summary": "matched_group_summary.csv",
        "classified_rows": "classified_measurement_rows.csv",
    }
    written = {}
    for key, filename in names.items():
        result[key].to_csv(out / filename, index=False)
        written[filename] = len(result[key])
    _write_figures(result, out)
    figure_names = (
        "mic_category_raw_vs_updated_eucast.svg",
        "phenotype_view_binary_counts.svg",
    )
    output_hashes = {
        filename: _sha256(out / filename)
        for filename in (*names.values(), *figure_names)
    }
    import duckdb
    import pandas as pd

    summary = {
        "pair": pair,
        "category_counts": result["category_counts"].to_dict(orient="records"),
        "measurement_exclusion_summary": result[
            "measurement_exclusion_summary"
        ].to_dict(orient="records"),
        "operator_summary": result["operator_summary"].to_dict(orient="records"),
        "mic_operator_summary": result["mic_operator_summary"].to_dict(orient="records"),
        "biosample_overlap": result["biosample_overlap"].to_dict(orient="records"),
        "view_summary": result["view_summary"].to_dict(orient="records"),
        "view_overall": result["view_overall"].to_dict(orient="records"),
        "view_operator_summary": result["view_operator_summary"].to_dict(orient="records"),
        "matched_group_summary": result["matched_group_summary"].to_dict(orient="records"),
        "outputs_and_row_counts": written,
        "output_sha256": output_hashes,
        "manifest": {
            "input_path": input_path.name,
            "input_path_scope": "external user-provided input; filesystem location omitted",
            "input_bytes": input_path.stat().st_size,
            "input_sha256": _sha256(input_path),
            "source_commit": _git_value("rev-parse", "HEAD"),
            "source_branch": _git_value("branch", "--show-current"),
            "worktree_dirty": bool(_git_value("status", "--porcelain")),
            "script_path": pathlib.Path(__file__).resolve().relative_to(
                pathlib.Path(__file__).resolve().parents[1]
            ).as_posix(),
            "script_sha256": _sha256(pathlib.Path(__file__).resolve()),
            "command": _portable_command(command, input_path, out),
            "executed_at_utc": datetime.now(timezone.utc).isoformat(),
            "python": platform.python_version(),
            "duckdb": duckdb.__version__,
            "pandas": pd.__version__,
            "r_version": _optional_command("Rscript", "--version"),
            "AMR_R_package_version": _optional_command(
                "Rscript",
                "-e",
                "if (requireNamespace('AMR', quietly=TRUE)) cat(as.character(packageVersion('AMR'))) else cat('not-installed')",
            ),
        },
    }
    (out / "manifest.json").write_text(
        json.dumps(summary["manifest"], indent=2, allow_nan=False) + "\n"
    )
    (out / "summary.json").write_text(
        json.dumps(_json_safe(summary), indent=2, default=str, allow_nan=False) + "\n"
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parquet", required=True, help="local AMR Portal phenotype.parquet")
    parser.add_argument("--out", required=True, help="new output directory; existing directories are never overwritten")
    args = parser.parse_args(argv)
    input_path = pathlib.Path(args.parquet)
    if not input_path.is_file():
        parser.error(f"input parquet does not exist: {input_path}")
    out = pathlib.Path(args.out)
    if out.exists():
        parser.error(f"output directory already exists; choose a new path: {out}")

    import duckdb

    escaped_path = input_path.resolve().as_posix().replace("'", "''")
    connection = duckdb.connect()
    pair_rows = connection.execute(
        f"""SELECT * FROM read_parquet('{escaped_path}')
            WHERE lower(trim(CAST(species AS VARCHAR))) = lower(trim(?))
              AND lower(trim(CAST(antibiotic_name AS VARCHAR))) = lower(trim(?))""",
        [SPECIES, ANTIBIOTIC],
    ).fetchdf()
    result = analyze(pair_rows)
    _write_outputs(
        result,
        out,
        input_path,
        {"species": SPECIES, "antibiotic": ANTIBIOTIC},
        sys.argv,
    )
    print(f"Wrote inspection-only tables to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
