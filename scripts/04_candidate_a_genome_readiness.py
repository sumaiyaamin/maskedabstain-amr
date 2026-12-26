#!/usr/bin/env python3
"""Candidate A (E. coli-ciprofloxacin, raw resistance_phenotype, CLSI rows)."""

import argparse
import hashlib
import json
from pathlib import Path

import duckdb
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


PROBE_ACCESSIONS = {
    "GCA_003075555.1",
    "GCA_023869885.1",
    "GCA_049208285.1",
    "GCA_025831175.1",
    "GCA_023882925.1",
    "GCA_025528455.1",
    "GCA_022064425.1",
    "GCA_022067585.1",
    "GCA_043905385.1",
    "GCA_021918485.1",
    "GCA_900509165.1",
    "GCA_900515755.1",
}


def normalized_text(series):
    return series.map(
        lambda value: (
            str(value).strip().lower()
            if pd.notna(value) and str(value).strip() != ""
            else ""
        )
    )


def collapsed(values):
    distinct = sorted({str(value).strip() for value in values.dropna() if str(value).strip()})
    if not distinct:
        return "(missing)"
    if len(distinct) == 1:
        return distinct[0]
    return "(multiple_values)"


def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def build_candidate_a(parquet_path):
    con = duckdb.connect()
    frame = con.execute(
        """
        SELECT *
        FROM read_parquet(?)
        WHERE lower(trim(species)) = 'escherichia coli'
          AND lower(trim(antibiotic_name)) = 'ciprofloxacin'
        """,
        [str(parquet_path)],
    ).fetchdf()
    con.close()
    required = {
        "BioSample_ID",
        "SRA_accession",
        "assembly_ID",
        "collection_year",
        "ISO_country_code",
        "isolate",
        "isolation_source",
        "isolation_source_category",
        "AMR_associated_publications",
        "ast_standard",
        "laboratory_typing_method",
        "measurement",
        "measurement_sign",
        "measurement_units",
        "platform",
        "resistance_phenotype",
        "species",
        "antibiotic_name",
        "country",
        "geographical_region",
    }
    missing = sorted(required.difference(frame.columns))
    if missing:
        raise ValueError(f"missing required columns: {', '.join(missing)}")

    species = normalized_text(frame["species"])
    antibiotic = normalized_text(frame["antibiotic_name"])
    pair = frame[(species == "escherichia coli") & (antibiotic == "ciprofloxacin")].copy()
    pair["_standard_normalized"] = normalized_text(pair["ast_standard"])
    pair["_resistance_normalized"] = normalized_text(pair["resistance_phenotype"])
    view_a_rows = pair[
        (pair["_standard_normalized"] == "clsi")
        & pair["_resistance_normalized"].isin(["resistant", "susceptible"])
    ].copy()

    eligible = {}
    view_a_all = pair[pair["_standard_normalized"] == "clsi"].copy()
    for biosample_id, group in view_a_all.groupby("BioSample_ID", dropna=False):
        if pd.isna(biosample_id) or str(biosample_id).strip() == "":
            continue
        labels = sorted(set(
            value for value in normalized_text(group["resistance_phenotype"]).tolist()
            if value
        ))
        if len(labels) == 1 and labels[0] in {"resistant", "susceptible"}:
            eligible[str(biosample_id)] = labels[0]

    eligible_ids = set(eligible)
    eligible_pair_rows = pair[pair["BioSample_ID"].isin(eligible_ids)].copy()
    assembly_map = (
        eligible_pair_rows[eligible_pair_rows["assembly_ID"].notna()
                           & normalized_text(eligible_pair_rows["assembly_ID"]).ne("")]
        .groupby("BioSample_ID")["assembly_ID"]
        .agg(lambda values: sorted({str(value).strip() for value in values if str(value).strip()}))
    )

    manifests = []
    for biosample_id in sorted(eligible_ids):
        rows = pair[pair["BioSample_ID"] == biosample_id]
        assemblies = sorted(
            assembly_map.get(biosample_id, [])
        )
        manifests.append({
            "BioSample_ID": biosample_id,
            "phenotype_view": "A_resistance_phenotype_CLSI",
            "resistance_phenotype": eligible[biosample_id],
            "assembly_accessions": "|".join(assemblies),
            "assembly_accession_count": len(assemblies),
            "assembly_listed": bool(assemblies),
            "AST_standard": collapsed(rows["ast_standard"]),
            "MIC_measurement": collapsed(rows["measurement"]),
            "MIC_measurement_sign": collapsed(rows["measurement_sign"]),
            "MIC_units": collapsed(rows["measurement_units"]),
            "country": collapsed(rows["country"]),
            "ISO_country_code": collapsed(rows["ISO_country_code"]),
            "geographical_region": collapsed(rows["geographical_region"]),
            "publication": collapsed(rows["AMR_associated_publications"]),
            "database": collapsed(rows["database"]) if "database" in rows else "(missing)",
            "laboratory_typing_method": collapsed(rows["laboratory_typing_method"]),
            "platform": collapsed(rows["platform"]),
            "collection_year": collapsed(rows["collection_year"]),
            "isolate": collapsed(rows["isolate"]),
            "isolation_source": collapsed(rows["isolation_source"]),
            "isolation_source_category": collapsed(rows["isolation_source_category"]),
            "SRA_accession": collapsed(rows["SRA_accession"]),
            "pair_row_count": len(rows),
            "CLSI_view_row_count": len(rows[normalized_text(rows["ast_standard"]) == "clsi"]),
            "in_12_genome_probe": bool(set(assemblies).intersection(PROBE_ACCESSIONS)),
            "probe_accessions": "|".join(sorted(set(assemblies).intersection(PROBE_ACCESSIONS))),
            "linkage_status": (
                "ambiguous_missing_biosample" if not biosample_id
                else "assembly_and_isolate_metadata_available"
                if assemblies and collapsed(rows["isolate"]) not in {"(missing)", "(multiple_values)"}
                else "assembly_listed_isolate_metadata_missing_or_ambiguous"
                if assemblies
                else "missing_assembly_accession"
            ),
        })

    manifest = pd.DataFrame(manifests)
    resistant = sum(value == "resistant" for value in eligible.values())
    susceptible = sum(value == "susceptible" for value in eligible.values())
    assembly_linked = int(manifest["assembly_listed"].sum()) if not manifest.empty else 0
    assembly_resistant = int((manifest["assembly_listed"] & (manifest["resistance_phenotype"] == "resistant")).sum()) if not manifest.empty else 0
    assembly_susceptible = int((manifest["assembly_listed"] & (manifest["resistance_phenotype"] == "susceptible")).sum()) if not manifest.empty else 0

    assembly_to_biosamples = {}
    for _, row in manifest.iterrows():
        for accession in row["assembly_accessions"].split("|") if row["assembly_accessions"] else []:
            assembly_to_biosamples.setdefault(accession, set()).add(row["BioSample_ID"])
    repeated_assemblies = {accession: sorted(ids) for accession, ids in assembly_to_biosamples.items() if len(ids) > 1}
    many_to_one = manifest[manifest["assembly_accession_count"] > 1]
    repeated_biosample_rows = eligible_pair_rows.groupby("BioSample_ID").size()
    repeated_biosamples = int((repeated_biosample_rows > 1).sum())
    pair_repeated_biosample_rows = pair.groupby("BioSample_ID").size()
    pair_repeated_biosamples = int((pair_repeated_biosample_rows > 1).sum())

    repeated_isolate_pairs = (
        pair[pair["isolate"].notna() & normalized_text(pair["isolate"]).ne("")]
        .groupby("isolate")["BioSample_ID"]
        .agg(lambda values: sorted({str(value) for value in values if pd.notna(value)}))
    )
    repeated_isolate_ids = {
        isolate: biosamples
        for isolate, biosamples in repeated_isolate_pairs.items()
        if len(biosamples) > 1
    }
    repeated_isolate_biosamples = {
        biosample
        for biosamples in repeated_isolate_ids.values()
        for biosample in biosamples
    }

    repeated_sra_pairs = (
        pair[pair["SRA_accession"].notna() & normalized_text(pair["SRA_accession"]).ne("")]
        .groupby("SRA_accession")["BioSample_ID"]
        .agg(lambda values: sorted({str(value) for value in values if pd.notna(value)}))
    )
    repeated_sra_ids = {
        accession: biosamples
        for accession, biosamples in repeated_sra_pairs.items()
        if len(biosamples) > 1
    }
    repeated_sra_biosamples = {
        biosample
        for biosamples in repeated_sra_ids.values()
        for biosample in biosamples
    }

    assembly_rows = []
    for accession, biosamples in sorted(assembly_to_biosamples.items()):
        resistant_count = sum(eligible[str(biosample)] == "resistant" for biosample in biosamples)
        susceptible_count = sum(eligible[str(biosample)] == "susceptible" for biosample in biosamples)
        assembly_rows.append({
            "assembly_accession": accession,
            "biosample_count": len(biosamples),
            "biosample_ids": "|".join(sorted(biosamples)),
            "resistant_biosamples": resistant_count,
            "susceptible_biosamples": susceptible_count,
            "in_12_genome_probe": accession in PROBE_ACCESSIONS,
            "mapping_class": "many_to_one" if len(biosamples) > 1 else "one_to_one",
        })
    assembly_list = pd.DataFrame(assembly_rows)

    probe_overlap = manifest[manifest["in_12_genome_probe"]].copy()
    probe_rows = probe_overlap[
        ["BioSample_ID", "assembly_accessions", "resistance_phenotype",
         "probe_accessions", "linkage_status"]
    ] if not probe_overlap.empty else pd.DataFrame(columns=[
        "BioSample_ID", "assembly_accessions", "resistance_phenotype",
        "probe_accessions", "linkage_status"
    ])

    ambiguous = manifest[
        (manifest["linkage_status"] != "assembly_and_isolate_metadata_available")
        & manifest["assembly_listed"]
    ] if not manifest.empty else pd.DataFrame(columns=["BioSample_ID"])

    summary = {
        "candidate": "A",
        "organism": "Escherichia coli",
        "antibiotic": "ciprofloxacin",
        "phenotype_view": "A",
        "label_field": "resistance_phenotype",
        "ast_standard_filter": "trimmed lowercase exact match: clsi",
        "species_filter": "trimmed lowercase exact match: escherichia coli",
        "antibiotic_filter": "trimmed lowercase exact match: ciprofloxacin",
        "source_rows": len(pair),
        "source_biosamples": int(pair["BioSample_ID"].nunique(dropna=True)),
        "total_eligible_biosamples": len(eligible),
        "resistant_biosamples": resistant,
        "susceptible_biosamples": susceptible,
        "assembly_linked_eligible_biosamples": assembly_linked,
        "assembly_linked_resistant_biosamples": assembly_resistant,
        "assembly_linked_susceptible_biosamples": assembly_susceptible,
        "missing_assembly_accessions": len(eligible) - assembly_linked,
        "unique_assembly_accessions": len(assembly_to_biosamples),
        "eligible_biosamples_with_multiple_rows": repeated_biosamples,
        "pair_biosamples_with_multiple_rows": pair_repeated_biosamples,
        "repeated_pair_isolate_identifiers": len(repeated_isolate_ids),
        "pair_biosamples_with_repeated_isolate_identifiers": len(repeated_isolate_biosamples),
        "repeated_sra_accessions_linking_multiple_biosamples": len(repeated_sra_ids),
        "biosamples_linked_by_repeated_sra_accessions": len(repeated_sra_biosamples),
        "eligible_biosamples_with_multiple_assemblies": int((manifest["assembly_accession_count"] > 1).sum()) if not manifest.empty else 0,
        "assembly_accessions_linked_to_multiple_biosamples": len(repeated_assemblies),
        "biosample_assembly_one_to_many_count": int((many_to_one["assembly_accession_count"] > 1).sum()) if not many_to_one.empty else 0,
        "ambiguous_or_incomplete_linkage_assembly_linked_biosamples": len(ambiguous),
        "probe_12_unique_accessions": len(PROBE_ACCESSIONS),
        "probe_accessions_overlapping_candidate_a": int(assembly_list["in_12_genome_probe"].sum()) if not assembly_list.empty else 0,
        "probe_biosamples_overlapping_candidate_a": len(probe_overlap),
        "retrieved_fasta_files_present": False,
        "retrieved_fasta_count": 0,
        "qc_performed": False,
        "lineage_analysis_performed": False,
        "lineage_feasibility_established": False,
        "scientific_boundaries": [
            "No label recoding or phenotype inference",
            "No EUCAST records mixed with Candidate A",
            "Assembly listing is not proof of genome-AST identity",
            "No arbitrary QC thresholds applied",
            "No full genome download",
            "No lineage clustering or model experiment",
        ],
    }

    return pair, view_a_rows, manifest, assembly_list, probe_rows, summary


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--release", default="2026-07")
    parser.add_argument("--parquet", required=True)
    parser.add_argument("--out", default="results/candidate_a_genome_readiness")
    args = parser.parse_args()

    parquet = Path(args.parquet)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    pair, view_a_rows, manifest, assembly_list, probe_rows, summary = build_candidate_a(parquet)

    manifest.to_csv(out / "candidate_a_biosample_manifest.csv", index=False)
    assembly_list.to_csv(out / "candidate_a_unique_assemblies.csv", index=False)
    probe_rows.to_csv(out / "candidate_a_12_probe_overlap.csv", index=False)

    keep = [
        "BioSample_ID", "SRA_accession", "assembly_ID", "collection_year",
        "ISO_country_code", "country", "geographical_region", "isolate",
        "isolation_source", "isolation_source_category",
        "AMR_associated_publications", "database", "laboratory_typing_method",
        "ast_standard", "measurement", "measurement_sign",
        "measurement_units", "platform", "resistance_phenotype",
        "species", "antibiotic_name", "_standard_normalized",
        "_resistance_normalized",
    ]
    pair[keep].to_csv(out / "candidate_a_all_pair_rows.csv", index=False)
    view_a_rows[keep].to_csv(out / "candidate_a_view_a_binary_rows.csv", index=False)

    summary["release"] = args.release
    summary["source_parquet"] = str(parquet)
    summary["source_sha256"] = sha256(parquet)
    summary["source_size_bytes"] = parquet.stat().st_size
    colab_probe_dir = ROOT / "results/stage2_assembly_probe_2026-12-26_colab"
    colab_manifest_path = colab_probe_dir / "run_manifest.json"
    colab_accessions_path = colab_probe_dir / "accession_results.csv"
    if colab_manifest_path.is_file() and colab_accessions_path.is_file():
        colab_manifest = json.loads(colab_manifest_path.read_text())
        colab_rows = pd.read_csv(colab_accessions_path)
        summary["colab_12_probe_status"] = colab_manifest.get("status")
        summary["colab_12_probe_retrieved_accessions"] = int(
            colab_manifest.get("retrieved_accessions", 0)
        )
        summary["colab_12_probe_http_200"] = int(
            (colab_rows["http_status"] == 200).sum()
        )
        summary["colab_12_probe_valid_fasta"] = int(
            (colab_rows["fasta_parse_result"] == "valid").sum()
        )
        summary["colab_12_probe_downloaded_bytes"] = int(
            colab_rows["downloaded_bytes"].fillna(0).sum()
        )
        summary["colab_12_probe_qc_performed"] = bool(
            colab_manifest.get("qc_performed", False)
        )
        summary["colab_12_probe_archive_sha256"] = (
            "0cccbda6afd2b567c93daa82f40e2e0f88d99859f9dd94d9280ebf8e927118ad"
        )
    summary["outputs"] = {
        "biosample_manifest": "candidate_a_biosample_manifest.csv",
        "unique_assembly_manifest": "candidate_a_unique_assemblies.csv",
        "probe_overlap": "candidate_a_12_probe_overlap.csv",
        "all_pair_rows": "candidate_a_all_pair_rows.csv",
        "view_a_binary_rows": "candidate_a_view_a_binary_rows.csv",
        "summary": "summary.json",
    }
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
