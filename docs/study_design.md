# Study Design

## 1. Objective

Evaluate whether specific cancer genomic backgrounds are associated with
selective gene dependencies in DepMap cell-line models, and test whether the
associations persist after controlling for cancer lineage and molecular
confounders (expression, copy number, mutation burden, MSI status) and after
multiple-testing correction.

## 2. Data

DepMap Public 26Q1:

- CRISPRGeneEffect.csv (Chronos gene-effect scores; more negative = stronger
  dependency).
- CRISPRGeneDependency.csv (dependency probability scale; used in early
  phase-1 outputs only).
- CRISPRInferredCommonEssentials.csv (common-essential flags).
- Model.csv (2,154 model records; lineage and primary-disease annotations).
- OmicsSomaticMutations.csv (1,172,688 mutation records).
- OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv (expression).
- OmicsCNGeneMC_WES.csv (gene-level copy number; model-condition level).

No DepMap matrix is redistributed in this repository.

## 3. Population

Human cancer cell-line models with CRISPR gene-effect data (1,208 models with
CRISPR data; 18,531 dependency genes; 17,931 eligible genes after
common-essential/exclusion filtering in the phase-1 scan). The ARID1A case
study uses the 829 models with complete ARID1A status, CRISPR, and lineage
data (126 ARID1A-loss, 703 WT).

## 4. Exposures (genotypes)

- Primary scan: 109 tested anchor features (known hotspots, LOF anchors,
  functional damaging candidates) plus 6 pathway-level alteration features,
  defined by the five-layer mutation-anchor filter.
- Case study: ARID1A loss-of-function vs strict wild type.

## 5. Outcome

CRISPR gene-effect (dependency) per gene; dependency strength is
`-gene_effect` where the historical analysis used strength (e.g., the anchor
scan and the WRN sensitivity analyses).

## 6. Primary vs sensitivity analyses

- **Primary (anchor scan)**: per-anchor, per-gene MUT-vs-WT dependency
  comparison with BH-FDR, lineage-adjusted effect, and pan-essential penalty.
- **Primary (case study)**: ARID1A-loss vs WT per-gene Welch/Mann-Whitney,
  BH-FDR, Cohen's d, lineage-adjusted OLS, lineage-stratified consistency.
- **Sensitivity**: leave-one-out, MSI/hypermutation/MMR filtering, cancer-type
  interactions, differential co-dependency network, positive/negative controls,
  independent parallel-pipeline comparison.

## 7. Cohort-definition rules

Defined before any dependency analysis and frozen as the authoritative
definitions; see `docs/cohort_definition.md`.

## 8. Statistical integrity

Units are explicitly tracked (models, genes, gene x genotype comparisons,
lineages). Every number reported in the README appears in
`results/result_provenance.tsv` with its source file and columns.
