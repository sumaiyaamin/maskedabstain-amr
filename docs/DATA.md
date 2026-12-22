# Data

## Primary source: EMBL-EBI AMR Portal  (verified from the portal's own documentation, 22 Dec 2026)
- Views as Apache parquet under `https://ftp.ebi.ac.uk/pub/databases/amr_portal/releases/<release>/`
  (`phenotype.parquet`, `genotype.parquet`, `phenotype_genotype_merged.parquet`); latest release shown: 2026-07.
- Per-assembly AMRFinderPlus TSV and GFF annotation under `.../amr_portal/genomes/` (indexed by assembly accession).
- Merge key in the merged view: `BioSample_ID` + `assembly_ID` + `antibiotic_ontology`.
- Useful columns: `species`, `antibiotic_name`, `resistance_phenotype`, `ast_standard`, `laboratory_typing_method`,
  `measurement`/`measurement_sign` (MIC), `collection_year`, `country`, `geographical_region`, `AMR_associated_publications`,
  `isolation_source_category`.
- Licence: CC-BY 4.0 (stated in the CABBAGE paper, PMC13501133, which describes the compiled database behind the portal).
- Scale (from that paper): >170,000 sequenced isolates, >1.7 million genome–phenotype pairs across WHO priority pathogens.
  **Counts for our two pairs are NOT yet known** – run `scripts/01_download_amr_portal.py --inspect`.

## Known risks (check before modelling)
1. **Pooled sources** – phenotypes come from many studies/labs; labels differ by method, standard (CLSI/EUCAST) and breakpoint
   version. Report per-`ast_standard`; do not mix silently. Keep `AMR_associated_publications` as a study ID for blocked checks.
2. **Genotype = AMRFinderPlus presence/absence**, which carries almost no lineage information. A lineage distance therefore
   needs the genomes themselves (Mash on assemblies) or MLST – gene-content Jaccard over AMR genes alone is a weak proxy.
3. **Assemblies**: the portal's genome folders hold GFF + AMRFinderPlus TSV; whether the GFF embeds sequence is UNVERIFIED.
   Fallback: fetch FASTA by `assembly_ID` (GCA_...) from NCBI/ENA.
4. **Geography/time**: `country`, `collection_year` are nullable; the share missing for our pairs is unknown.
5. **Class balance**: unknown until inspected; ciprofloxacin in *E. coli* and meropenem in *K. pneumoniae* may both be skewed.

## Secondary / external sources (all UNVERIFIED for our use – check access, licence, phenotype method first)
- **BV-BRC** AMR phenotypes (documented at bv-brc.org/docs/data_protocols/antimicrobial_resistance.html) – overlaps heavily with
  the portal; use only to cross-check labels, not as an "independent" set.
- **NCBI Pathogen Detection AST** (Isolates Browser) – same overlap caveat.
- **Independent cohort** idea: a single-centre/national surveillance collection with its own lab (e.g. the Norwegian *E. coli*
  bloodstream collection, Gladstone et al., Lancet Microbe 2021, doi:10.1016/S2666-5247(21)00031-8). Whether its AST data and
  accessions are public and usable is UNVERIFIED.
- Until an independent cohort is confirmed, "external population" = **held-out country/region within the portal**.

## Update 2026-12-22
- Inspection uses `phenotype.parquet` with DISTINCT BioSample_ID (the merged view has one row per gene hit x phenotype).
- Country holdout = provisional geographic proxy only (D-002). Overlap with BV-BRC/NCBI sources used by published studies (e.g. Neupane 2026, PredKlebAMR) must be checked before calling any set external.
- Counts for both pairs are UNKNOWN until the user runs the inspect script; nothing has been downloaded.
