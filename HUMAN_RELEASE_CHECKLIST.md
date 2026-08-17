# Human Release Checklist

Prepared: 2026-08-17

Do not publish, initialize Git, commit, create a GitHub repository, or push until
all mandatory human gates are PASS and the exact release phrase is provided:

```text
APPROVE_DEPMAP_PUBLIC_RELEASE
```

## 22 Release Gates

| Gate | Status | Evidence or required action |
| --- | --- | --- |
| 01. Local repository scoped | PASS | Candidate public repository inspected as local-only release candidate; no Git repository or remote action was created. |
| 02. Test suite | PASS | `python -m pytest tests -q` reported 25 passed. |
| 03. File inventory and size policy | PASS | 55 retained files after adding human review artifacts; no file over 25 MB; no raw DepMap matrices, archives, caches, or environment files retained. |
| 04. Security/privacy scan | PASS | No credentials, API keys, private keys, tokens, emails, or machine-specific absolute paths found. |
| 05. DepMap release identity | PASS | Public tables and manifest state DepMap Public 26Q1; source notes record local access and blocked later re-download. |
| 06. Dataset attribution human approval | PASS | Author approved DepMap/Broad attribution and terms wording on 2026-08-17. |
| 07. Raw data redistribution boundary | PASS | `data/README.md` and `data/dataset_manifest.tsv` state that full matrices are not redistributed. |
| 08. Mutation-anchor cohort definition | PASS | Strict five-layer anchor criteria and MUT/WT definitions are documented and implemented in `src/cohort.py`. |
| 09. ARID1A case-study cohort count | PASS | 126 loss + 703 strict WT = 829 lineage-complete models. |
| 10. Gene-effect direction human approval | PASS | Author confirmed understanding that more negative ARID1A phase-3 gene effect means stronger dependency. |
| 11. Flagship ARID1A_loss -> ARID1B numeric trace | PASS | Shift -0.2494; Welch FDR 1.17e-09; lineage beta -0.2590; lineage FDR 6.56e-29; 12/12 lineages negative. |
| 12. Lineage-confounding human approval | PASS | Author confirmed understanding of genotype -> lineage -> baseline dependency confounding and the lineage-adjusted OLS design. |
| 13. Molecular covariate coverage review | PASS | `HUMAN_COVARIATE_COVERAGE_REVIEW.md` records expression n = 991, CNV n = 220, WRN complete cases n = 247, and BRCA2 -> TIMM17A CNV usable rows = 0. |
| 14. Molecular covariate boundary human approval | PASS | Author confirmed that expression/CNV adjustment is incomplete and not universal. |
| 15. Result classes and candidate funnel | PASS | Public result tables carry `result_class`; no sensitivity or historical result is presented as a primary discovery. |
| 16. Sensitivity interpretation human approval | PASS | Author approved IDH2 -> WRN attenuated/inconclusive and BRCA2 -> TIMM17A exploratory/not robust interpretations. |
| 17. ARID2 threshold interpretation | PASS | ARID2 Lymphoid interaction FDR = 0.0684 is documented as not significant at the prespecified 0.05 threshold. |
| 18. Positive-control terminology | PASS | BRAF V600E -> BRAF and NRAS Q61 -> NRAS are self/on-target controls; BRAF V600E -> MAP2K1 is pathway-consistent, not self. |
| 19. Controls and prioritization safeguards | PASS | Pan-essential penalty, effect sizes, FDR, lineage consistency, and small-group caveats are documented. |
| 20. Null and negative results retained | PASS | EZH2/KEAP1/GFPT1 weak/null trends and phase-5 network null result are retained. |
| 21. Causal-boundary human approval | PASS | Author confirmed the repository does not prove synthetic lethality, drug efficacy, clinical utility, or causal mechanism. |
| 22. Three-script explainability | PASS | Author confirmed understanding of the purpose, inputs, and outputs of the three representative public scripts. |

## Citation And License Gate

Status: PASS for author identity and authorized public GitHub target.

- `CITATION.cff` uses public author name Shen Zhuo and omits ORCID.
- `LICENSE` copyright holder is Shen Zhuo.
- `repository-code` points to the intended public GitHub location and must be
  rechecked after the GitHub repository is created.

## Overall Status

Mandatory release gates: PASS 22 / FAIL 0 / PENDING 0.

Every mandatory release gate is PASS. Public release was authorized on
2026-08-17 by the exact phrase `APPROVE_DEPMAP_PUBLIC_RELEASE`.

Publication target: https://github.com/shenzhuoZ-cyber/depmap-cancer-dependency-analysis
