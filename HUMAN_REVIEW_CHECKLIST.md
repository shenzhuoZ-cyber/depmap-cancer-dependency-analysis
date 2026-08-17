# Human Review Checklist

Prepared: 2026-08-17

This checklist separates automated audit evidence from mandatory human
understanding gates. Do not mark any human gate as PASS until the author has
personally reviewed the relevant files and explicitly approved that gate.

## Current Human-Gate Status

Every mandatory human gate is PASS based on explicit author approval on 2026-08-17.

## Mandatory Human Gates

| Gate | Topic | Status | Human must confirm |
| --- | --- | --- | --- |
| A | Study design | PASS | The repository is an independent secondary computational analysis of public DepMap Public 26Q1 data, not a wet-lab validation study or official DepMap/Broad product. |
| B | Dataset attribution wording | PASS | DepMap/Broad and original data producers are credited; raw matrices are not redistributed; users are directed to DepMap terms of use. |
| C | Cohort definitions | PASS | Primary MUT means a qualifying strict mutation anchor; WT means no qualifying anchor. ARID1A strict WT excludes ambiguous and missing mutation status. |
| D | Gene-effect direction and flagship sign | PASS | For ARID1A phase-3 gene-effect scores, more negative means stronger dependency; ARID1A_loss -> ARID1B has a negative shift and beta, meaning ARID1A-loss models are more ARID1B-dependent than strict WT models. |
| E | Lineage confounding | PASS | Lineage can confound genotype-dependency associations; the ARID1A case study uses OLS with lineage dummies plus lineage-stratified consistency. |
| F | Molecular covariate coverage | PASS | Expression/CNV adjustment is incomplete and was not universal; see `HUMAN_COVARIATE_COVERAGE_REVIEW.md`. |
| G | Result classes and candidate funnel | PASS | PRIMARY, CASE_STUDY, POSITIVE_CONTROL, NEGATIVE_CONTROL, SENSITIVITY, INDEPENDENT_VALIDATION, and HISTORICAL_SUPERSEDED labels have different evidence roles. |
| H | Sensitivity interpretations | PASS | IDH2_mut -> WRN attenuates after MSI removal; BRCA2_LOF -> TIMM17A is exploratory/not robust; ARID2 interaction FDR = 0.0684 is not significant at the prespecified 0.05 threshold. |
| I | Causal boundary and limitations | PASS | The repository reports associations, robustness checks, and negative results; it does not prove synthetic lethality, drug efficacy, therapeutic utility, or causal mechanism. |
| J | Three-script explainability | PASS | The author can explain the purpose, inputs, and outputs of the three representative public scripts listed below. |

## Automated Evidence Already Reviewed

| Area | Automated status | Evidence |
| --- | --- | --- |
| Local test suite | PASS | `python -m pytest tests -q`: 25 passed. |
| Release identity | PASS | `results/key_statistics.tsv` and `data/dataset_manifest.tsv` state DepMap Public 26Q1. |
| ARID1A cohort arithmetic | PASS | 126 loss + 703 strict WT = 829 lineage-complete models. |
| ARID1A_loss -> ARID1B statistics | PASS | Shift -0.2494; Welch FDR 1.17e-09; lineage beta -0.2590; lineage FDR 6.56e-29; 12/12 lineages negative. |
| Sensitivity boundaries | PASS | IDH2_mut -> WRN attenuates after MSI filtering; BRCA2_LOF -> TIMM17A is not robust and CNV was not estimable. |
| Claim-language audit | PASS | Overclaim search terms occur only in caveats or neutral technical labels. |
| Security and privacy scan | PASS | No credentials, machine paths, raw matrices, environment files, caches, or large files retained. |

## Mutation Anchor And ARID1A Cohort Definitions

| Criterion | Definition | Source document/code | Public interpretation |
| --- | --- | --- | --- |
| Technical quality | DP >= 30, VAF >= 0.05, gnomAD AF <= 0.01; missing gnomAD retained | `docs/cohort_definition.md`; `src/cohort.py` | Low-quality or common variants are excluded from strict anchors. |
| Functional impact | LOF or missense/protein-altering consequence | `docs/cohort_definition.md`; `src/cohort.py` | Variant must have plausible functional effect. |
| Deleterious prediction | LOF or REVEL >= 0.50 or CADD >= 20, with SIFT/PolyPhen support handled in code | `src/cohort.py` | Prediction evidence contributes to strict anchor eligibility. |
| Cancer knowledge | Curated cancer gene or known hotspot | `docs/cohort_definition.md`; `src/cohort.py` | Strict anchor must be biologically interpretable. |
| Primary-scan MUT | Model carries at least one qualifying strict anchor feature | `docs/analysis_frameworks.md` | Genotype-positive group. |
| Primary-scan WT | Model has no qualifying variant for that anchor feature | `docs/cohort_definition.md` | Strict comparator for that anchor. |
| ARID1A loss | Baseline LOF mutation evidence | `docs/cohort_definition.md`; `results/cohort_definition_summary.tsv` | 126 lineage-complete case-study models. |
| ARID1A strict WT | No qualifying ARID1A alteration; ambiguous and missing status excluded | `docs/cohort_definition.md`; `results/cohort_definition_summary.tsv` | 703 lineage-complete case-study models. |

## Three-Script Explainability Gate

| Representative script | Purpose | Main inputs | Main outputs | Human status |
| --- | --- | --- | --- | --- |
| `scripts/02_define_genotype_cohorts.py` | Build strict mutation anchors and optionally assign ARID1A loss/WT/ambiguous/missing status. | DepMap mutation file; optional `Model.csv`; CLI `--status-gene`. | `mutation_anchor_table_strict.tsv`, `anchor_feature_counts.tsv`, optional status table and cohort summary. | PASS |
| `scripts/04_lineage_adjusted_analysis.py` | Fit dependency ~ genotype + lineage and compute lineage consistency for binary genotype cohorts. | Status table, `Model.csv`, `CRISPRGeneEffect.csv`, optional gene list. | `lineage_adjusted_results.tsv`, `lineage_consistency_summary.tsv`. | PASS |
| `scripts/09_generate_summary.py` | Regenerate compact public summary tables and figures from authoritative source outputs. | Original project root plus output/figure directories. | `results/*.tsv` summaries and `figures/*.png`. | PASS |

## Six-Result Traceability Gate

| Trace item | Verified public value | Source trail |
| --- | --- | --- |
| DepMap release | DepMap Public 26Q1 | `data/dataset_manifest.tsv`; `results/key_statistics.tsv`; `results/result_provenance.tsv` |
| ARID1A cohort count | 829 = 126 loss + 703 strict WT | `results/cohort_definition_summary.tsv`; `results/key_statistics.tsv` |
| ARID1A_loss -> ARID1B raw shift/FDR | shift -0.2494; Welch FDR 1.17e-09 | `results/representative_dependencies.tsv`; `results/key_statistics.tsv`; `results/result_provenance.tsv` |
| ARID1A_loss -> ARID1B lineage model | beta -0.2590; FDR 6.56e-29; 12/12 lineages negative | `results/representative_dependencies.tsv`; `results/robustness_summary.tsv`; `results/key_statistics.tsv` |
| IDH2_mut -> WRN sensitivity | raw effect 1.0553, p 0.0227; after MSI removal effect 0.2661, p 0.266 | `results/robustness_summary.tsv`; `results/key_statistics.tsv` |
| Retained null/non-significant result | phase-5 network 0/4,851; ARID2 interaction FDR 0.0684 not significant at 0.05 | `results/key_statistics.tsv`; `results/robustness_summary.tsv` |

## Final Human Review Statement

Status: PASS

Author confirmation received on 2026-08-17:

```text
I confirm that I personally reviewed and understand the scientific scope,
major results, statistical units, evidence boundaries, limitations, and the
purpose/inputs/outputs of the three representative public scripts.
```
