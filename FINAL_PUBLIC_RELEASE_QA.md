# Final Public Release QA

## Source discovery

- Source projects identified: <ORIGINAL_PROJECT_ROOT>\4.step1 (primary DepMap data and
  final pipeline); <ORIGINAL_PROJECT_ROOT>\5.ARID1A (authoritative ARID1A case study);
  <ORIGINAL_PROJECT_ROOT>\6.SWI (related SWI/SNF exploratory atlas, audited only);
  <ORIGINAL_PROJECT_ROOT>\1.phase1_outputs (superseded MSI->WRN generation, documented);
  <ORIGINAL_PROJECT_ROOT>\2.extract_endometrial (exploratory code, excluded);
  <ORIGINAL_PROJECT_ROOT>\3.multi_threshold_results (superseded scoring, audited only);
  <ORIGINAL_PROJECT_ROOT>\9.Machine_vs_Blueprint (independent validation, documented).
- Excluded: <ORIGINAL_PROJECT_ROOT>\10.ARID1A_Distal_Regulatory_Rewiring (empty);
  <ORIGINAL_PROJECT_ROOT>\GitHub_Portfolio\arid1a-chromatin-rewiring (unrelated project,
  not touched).

## Authoritative analysis

- Final cohort definition: five-layer strict mutation anchors for the primary
  scan; ARID1A loss/WT/ambiguous/missing for the case study (829-model
  lineage-complete cohort: 126 loss, 703 WT).
- Final statistical model: Welch/Mann-Whitney + BH-FDR + Cohen's d + lineage-
  adjusted OLS + lineage-stratified consistency (case study); genome-wide
  anchor scan with lineage-adjusted effects and pan-essential penalty.
- Final candidate framework: source-verified tier1/2/3 (primary scan); retiered
  Tier 1/2/3 + positive-control-trend + not-prioritized (ARID1A case study).

## Files

- Scanned: 2,770 files across 7 selected source projects (inventory in
  `audit/full_file_inventory.tsv`).
- Retained (public): documentation, compact result tables, 6 figures, 9
  scripts + shared modules, tests, license/citation/manifest files.
- Refactored: five-layer anchor logic and ARID1A case-study statistics into
  portable scripts; no thresholds or cohort rules changed.
- Summarized: driver scan, axis-flow tiers, sensitivity audits, phase-4/5
  results.
- Excluded: all raw DepMap matrices, sqlite stores, non-26Q1 quarantined
  downloads, exploratory clustering branches, multi-threshold scoring outputs,
  publication-internal files, and the SWI/SNF atlas outputs.

## Data

- DepMap release: DepMap Public 26Q1 (local access 2026-06-20; release verified
  from project manifests/download records; fresh download blocked by portal
  verification).
- Datasets used: see `data/dataset_manifest.tsv`.
- Raw/full matrices excluded: yes, all full matrices and large integrated
  stores are excluded.

## Scientific findings

- Strongest robust results: ARID1A-loss -> ARID1B (lineage-adjusted, 12/12
  lineage-consistent); BRD2; known-positive-control self-dependencies (BRAF,
  NRAS).
- Attenuated results: IDH2 -> WRN after MSI/hypermutation filtering; BRCA2 ->
  TIMM17A after MSI filtering.
- Null/negative results: EZH2/KEAP1/GFPT1 positive-control trends fail FDR;
  phase-5 co-dependency network null (0/4,851); ARID2 borderline; HDAC1 x
  Ovary tentative.

## Confounding

- Lineage adjustment: applied in both analyses; lineage-stratified consistency
  in the case study.
- Expression/CNV adjustment: WRN HC3 model; anchor-scan covariates with
  documented coverage (expression 991 models; CNV 220 models; ~21-22% of
  axis-flow rows); no overclaim of adjustment where absent.
- Other controls: mutation burden, MSI, hypermutation, pan-essentiality.

## Statistical integrity

- FDR: BH-FDR applied per stage; q-values reported with raw p.
- Effect size: Cohen's d, deltas, betas with SE.
- Sample-size checks: anchors with MUT n < 5 excluded; small-group caveats
  documented (IDH2 n = 3 after filtering).
- Units: models, genes, gene x genotype comparisons, lineages — tracked in
  `results/result_provenance.tsv`.

## Reproducibility

- Scripts 01-09 written with portable paths and CLI arguments; lightweight
  tests executed (cohort exclusivity, FDR range, uniqueness, path portability,
  absence of machine paths, absence of large matrices, README/result
  consistency).
- Summary tables generated from authoritative outputs by
  `scripts/09_generate_summary.py` and verified by tests.

## Security

- Credentials/API keys/tokens/emails: none found in public files.
- Local paths: zero machine-specific absolute paths remain; audit tables use
  neutral identifiers (<GENERAL_DEPMAP_SOURCE>, <ARID1A_CASE_STUDY_SOURCE>,
  <INDEPENDENT_VALIDATION_SOURCE>, etc.) and executable scripts use relative
  paths or neutral identifiers.
- Large files: no source matrices or >1 MB data files retained.
- Restricted data: none; all data are public DepMap data.

## Manual review items

- Author identity fields in `CITATION.cff` are completed with Shen Zhuo; ORCID
  is omitted because none was provided. Confirm the `repository-code` URL after
  the GitHub repository is created.
- Have the DepMap terms-of-use attribution wording reviewed by the author or
  legal counsel before public release (this repository does not invent license
  terms).
- Confirm the ARID2 phrasing ("did not meet the prespecified FDR threshold;
  source evidence tier: borderline_not_significant") is acceptable.

## Final status

HUMAN_GATES_PASS_RELEASE_AUTHORIZED
