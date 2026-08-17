# Human Covariate Coverage Review

Prepared: 2026-08-17

This file records the human-review boundary for expression, copy-number, MSI,
mutation-burden, and lineage covariates in the public DepMap portfolio.

## Bottom Line

Molecular covariate adjustment was performed only where the source analysis and
data coverage supported it. The public repository must not be read as claiming
universal expression/CNV adjustment across all genotype-dependency associations.

## Coverage Table

| Analysis or result | Expression coverage | Copy-number coverage | Other covariates or controls | Release interpretation |
| --- | --- | --- | --- | --- |
| Mutation-anchor scan covariate set | 991 models with selected expression covariates | 220 models with mapped CNV covariates; about 21-22% of source-verified axis-flow rows | Lineage-adjusted effect, mutation-burden context where available, pan-essential penalty | Coverage is incomplete; candidate tiers must retain coverage caveats. |
| ARID1A phase-3 case study | Not included in the phase-3 model | Not included in the phase-3 model | Lineage dummies in OLS; lineage-stratified consistency; Welch/Mann-Whitney; BH-FDR | ARID1A_loss -> ARID1B is lineage-adjusted, not expression/CNV-adjusted. |
| WRN HC3 phase-1 model | WRN expression included | WRN copy number included | Lineage plus WRN expression plus CNV; HC3 robust standard errors | Complete-case n = 247. Historical/superseded for some downstream questions. |
| IDH2_mut -> WRN sensitivity audit | Not applied in this audit | Not applied in this audit | MSI filtering, MSI/hypermutation context, mutation burden, lineage regression | Raw signal attenuates after MSI removal; final interpretation is attenuated/inconclusive. |
| BRCA2_LOF -> TIMM17A sensitivity audit | TIMM17A expression available but not significant (Welch p = 0.132) | CNV model failed with 0 usable rows | MSI filtering, mutation burden, lineage regression | Exploratory/not robust; 0 usable CNV rows means CNV adjustment was not estimable, not evidence of no CNV association. |
| ARID1A-loss differential co-dependency network | Not applicable | Not applicable | Fisher-z comparison of Spearman correlations; BH-FDR; stability checks | Negative-control result: 0/4,851 pairs pass FDR < 0.10 with deltaR > 0. |

## Mandatory Human Understanding Gate

Status: PASS

Author confirmed on 2026-08-17 that they understand that:

- expression coverage was about 991 models in the anchor-scan covariate set;
- copy-number coverage was about 220 models and about 21-22% of axis-flow rows;
- the WRN HC3 model used 247 complete cases with lineage, WRN expression, and CNV;
- ARID1A phase-3 case-study models were lineage-adjusted only;
- BRCA2_LOF -> TIMM17A had 0 usable CNV rows, so CNV adjustment was not estimable;
- absence of molecular covariate adjustment is a limitation, not a negative result.

## Source Files Reviewed

- `README.md`
- `docs/confounding_framework.md`
- `docs/statistical_methods.md`
- `docs/limitations.md`
- `results/key_statistics.tsv`
- `results/robustness_summary.tsv`
- `results/result_provenance.tsv`
- `scripts/05_molecular_covariate_analysis.py`
