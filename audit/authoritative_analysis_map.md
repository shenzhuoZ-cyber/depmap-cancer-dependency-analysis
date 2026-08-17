# Authoritative Analysis Map

This map identifies, for each scientific stage, which historical source is
authoritative, which sources it supersedes, and any remaining ambiguity.
Authority was determined from explicit reports, closeout files, corrected
analyses, validation records, final candidate tables, status/run records, and
documented cohort definitions — timestamps were used only as supporting
evidence.

| scientific_stage | authoritative_source | superseded_sources | reason | remaining_ambiguity |
| --- | --- | --- | --- | --- |
| Data acquisition | <GENERAL_DEPMAP_SOURCE> local DepMap Public 26Q1 files + `depmap_direct_download_manifest.csv`, `depmap_downloaded_release_notes.csv`, `depmap_data_manifest.yaml` | `previous_non_26Q1_downloads_from_codex_20260706` (quarantined) | 26Q1 documented in manifests; non-26Q1 downloads explicitly quarantined | Portal re-download blocked; release identity relies on project records, not a fresh checksum |
| Initial MSI -> WRN scan | <HISTORICAL_PHASE1_SOURCE> (initial generation only) | none | Run manifest + report retained | MSS proxy labels not independently confirmed; superseded for IDH2 by the corrected audit |
| IDH2 -> WRN sensitivity | <GENERAL_DEPMAP_SOURCE>\idh2_wrn_msi_confounding_outputs (report + tables) | phase1_outputs as the sole evidence for IDH2 | Added MSI/hypermutation/MMR filtering and regression models; final status "inconclusive_low_sample_or_missing_data" | Scan p-value (2.72e-22) vs report Welch p (0.0227) differ; report Welch comparison used publicly |
| Mutation anchors | `build_mutation_anchors.py` + `mutation_anchor_table_strict.csv` (five-layer filter) | `mutation_anchor_table_exploratory.csv` (exploratory flag) | Strict table = final cohort; exploratory flag documented as separate | Hotspot list is a hand-curated regex set |
| Genome-wide dependency scan | `driver_context_dependency_scan` outputs (report, QC, scan results) | none | Final scan outputs retained with QC | Generating script not retained in source tree; exact test implementation not fully reconstructable |
| Axis-flow cell-line table | `axis_flow_table_source_verified` (v3) | `axis_flow_table_deduplicated` (v1), `axis_flow_table_exact_cell_values` (v2) | v3 verified byte-level against sources (0/300 mismatches per sampled field) | None major |
| Candidate tiers | `full_depmap_tier1/2/3_*.csv` (source-verified) | `3.multi_threshold_results` score 1-5 framework | Tier framework replaced multi-threshold scoring; source-verified run report retained | `soft_ranked` file empty (planned, not populated) |
| ARID1A status definition | `build_arid1a_status_table.py` + `arid1a_status_table.csv` | none | Explicit rule choices documented in script header | CNV-based loss explicitly disabled; ambiguity category includes missense-only |
| ARID1A dependency case study | `5.ARID1A/phase3` retiered final hits + `final_manuscript_outputs/final_due_diligence_report.md` + `final_evidence_tier_table.csv` | `phase3_final_ranked_hits.csv` (pre-retier) | Retiering, leave-one-out, and evidence-tier table constitute the closeout | ARID2 is Tier 1 by automated criteria but interpreted as borderline in the due-diligence report |
| Cancer-type interactions | `phase4_cancer_type_stratified` + `final_phase4_interaction_rank3_to15_scan.csv` | none | Interaction FDR table + final rank scan retained | HDAC1 x Ovary is tentative (literature tension) |
| Differential co-dependency network | `phase5` summary (null) | none | Explicit null result with FDR methodology | None |
| SWI/SNF chromatin atlas | none (REVIEW_REQUIRED) | n/a | `6.SWI/chromatin_atlas` uses different cohorts (no lineage filter) and different tiering; documented but not public | Interpretive conflict with the ARID1A case-study cohort definitions |
| Independent parallel pipeline | `9.Machine_vs_Blueprint` stage2D closure report | n/a | Independent pipeline reproduced ARID1B only; branch closed `CLOSED_NO_NOVEL_GENERALIZABLE_TARGET` | None |

## Remaining ambiguity summary

1. DepMap release verification is based on local records rather than a fresh
   checksummed download.
2. The driver-context scan script is not retained; its p-value convention
   differs from later transparent Welch comparisons.
3. ARID2's interpretation (Tier 1 by automated criteria vs borderline in the
   due-diligence report) requires human judgment; the public repo presents the
   conservative interpretation.
4. MSS proxy labels in the phase-1 WRN generation were not independently
   confirmed.
