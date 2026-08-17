# Analysis Frameworks

This repository deliberately integrates evidence from more than one historical
analysis. The frameworks differ in cohort definition, statistical model, and
candidate logic. This document makes those differences explicit so that no
reader infers a single identical pipeline produced every reported association.
Classifications were verified against authoritative source records
(`audit/authoritative_analysis_map.md`).

## A. General genotype-associated dependency framework

| Field | Value |
| --- | --- |
| framework | `GENERAL_DEPMAP_SOURCE` (mutation-anchor dependency scan) |
| scientific_question | Are specific cancer genotypes associated with selective gene dependencies in DepMap models? |
| cohort_definition | MUT = models carrying a qualifying strict five-layer anchor (known hotspot, LOF, or functional damaging candidate); WT = models without a qualifying variant for that anchor; anchors tested only with MUT n >= 5 |
| statistical_model | Per-anchor x per-gene Welch / Mann-Whitney comparisons, BH-FDR, Cohen's d / dependency-strength shift, lineage-adjusted effect, mutation-burden covariate where available, pan-essential penalty |
| results_included | Anchor-scan hits (e.g., BRAF V600E -> BRAF/MAP2K1, NRAS Q61 -> NRAS); source-verified tier 1/2/3 candidate counts |
| role_in_public_repository | PRIMARY framework; positive controls and candidate-tier summary |

## B. Focused ARID1A-loss case study

| Field | Value |
| --- | --- |
| framework | `ARID1A_CASE_STUDY_SOURCE` (ARID1A-loss dependency case study) |
| scientific_question | Do chromatin-regulator dependencies differ between ARID1A-loss and strict-WT DepMap models, after lineage control? |
| cohort_definition | ARID1A loss = baseline LOF mutation evidence; WT = strict wild type; ambiguous/missing excluded; final lineage-complete cohort n = 829 (126 loss, 703 WT) |
| statistical_model | Welch + Mann-Whitney, Cohen's d, BH-FDR; lineage-adjusted OLS (genotype + lineage dummies); lineage-stratified consistency; cancer-type interaction models; Fisher-z differential correlation network (phase 5) |
| results_included | ARID1B, BRD2, ARID2 (tier 1); EZH2, KEAP1, GFPT1 (positive-control trends); phase-4 interactions (BRD4 x Breast validated control; HDAC1 x Ovary tentative); phase-5 null network |
| role_in_public_repository | CASE_STUDY / flagship result; negative findings retained |

## C. Independent, historical, or superseded frameworks

| Field | Value |
| --- | --- |
| framework | `HISTORICAL_PHASE1_SOURCE` (MSI -> WRN initial scan) |
| scientific_question | Is WRN dependency associated with MSI background? |
| cohort_definition | MSI-positive models (n = 75) vs non-MSI/MSS proxy (n = 1,133) |
| statistical_model | Welch + BH-FDR; lineage + WRN expression + CNV adjusted model (HC3) |
| results_included | WRN rank 1 of 17,931 eligible genes; adjusted beta -0.6969 (95% CI -1.1205..-0.2734) |
| role_in_public_repository | HISTORICAL_SUPERSEDED; initial evidence only (MSS proxy caveat); superseded for IDH2 by the corrected sensitivity audit |

| Field | Value |
| --- | --- |
| framework | `INDEPENDENT_VALIDATION_SOURCE` (Machine_vs_Blueprint stage 2D dependency branch) |
| scientific_question | Independent re-evaluation of genotype-associated dependencies with adjusted and lineage-specific models |
| cohort_definition | DepMap models with expression metadata; genotype labels from the same mutation data (independent implementation) |
| statistical_model | Unadjusted / adjusted / lineage-specific dependency effects; leave-one-lineage-out |
| results_included | Only ARID1B reached adjusted-FDR significance; branch closed with no novel generalizable target |
| role_in_public_repository | INDEPENDENT_VALIDATION / negative evidence |

| Field | Value |
| --- | --- |
| framework | `HISTORICAL_MULTI_THRESHOLD_SOURCE` (multi-threshold candidate scoring) |
| scientific_question | Exploratory score 1-5 evidence stratification of dependency candidates |
| cohort_definition | Same anchor-based cohorts (earlier generation) |
| statistical_model | Multi-threshold scoring plus manual review by color group |
| results_included | Superseded candidate lists (e.g., BRAF pV600E -> SLC39A1/PTPA examples under manual review) |
| role_in_public_repository | HISTORICAL_SUPERSEDED; replaced by the source-verified tier framework |

## D. Explicit result classification

Every result in `results/representative_dependencies.tsv` and
`results/robustness_summary.tsv` carries a `result_class` label:

```text
PRIMARY                    general anchor-scan framework
CASE_STUDY                 ARID1A-loss case study
POSITIVE_CONTROL           on-target or pathway-consistent control
NEGATIVE_CONTROL           null/negative evidence
SENSITIVITY                MSI / hypermutation / burden / leave-one-out audits
INDEPENDENT_VALIDATION     Machine_vs_Blueprint parallel pipeline
HISTORICAL_SUPERSEDED      MSI->WRN initial scan; multi-threshold scoring
```

No sensitivity or historical result is presented as a primary discovery.
