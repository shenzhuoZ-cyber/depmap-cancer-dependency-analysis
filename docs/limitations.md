# Limitations

## 1. Observational design

All results are observational associations between pre-existing genomic
background and CRISPR dependency phenotypes in cell-line models. They do not
prove synthetic lethality, drug efficacy, clinical therapeutic utility, or
causal molecular mechanism. No wet-lab validation is included.

## 2. Confounding and adjustment coverage

- Lineage adjustment is the main control; residual lineage or other
  confounding remains possible.
- Molecular covariate adjustment was performed where data support allowed;
  coverage was incomplete and therefore does not constitute universal
  expression/CNV adjustment across all associations. Expression adjustment was
  applied only where the historical analysis actually implemented it (WRN HC3
  model; anchor-scan covariates for 991 models; axis-flow expression
  covariates). Copy-number adjustment was severely limited: 220 models in the
  anchor-scan covariate set, ~21-22% of axis-flow rows, and 0 usable rows for
  the BRCA2-TIMM17A expression/CNV model.
- MSI control was applied in the IDH2->WRN and BRCA2->TIMM17A sensitivity
  analyses but not in the primary anchor scan.

## 3. Cohort and labeling caveats

- The phase-1 MSI->WRN generation used an MSI-positive list vs a non-MSI/MSS
  proxy (all other models); it is retained only as initial evidence and is
  superseded by the corrected IDH2-WRN-MSI audit for the IDH2 question.
- ARID1A status relies on mutation records; copy-number-driven loss was not
  called, and missense-only alterations are ambiguous and excluded.
- The ARID1A case-study cohort (829 models) is a lineage-complete subset of
  the 1,208 CRISPR models; other branches used slightly different cohorts
  (e.g., the SWI/SNF atlas used 126 loss vs 951 WT without the lineage filter).

## 4. Sample-size instability

Many anchor groups are small (MUT n = 5-14). After MSI/hypermutation filtering,
IDH2 n drops to 3, making the result inconclusive rather than a clean negative.

## 5. Null and attenuated results are honest findings

The repository deliberately retains:

- EZH2 / KEAP1 / GFPT1 positive-control trends that fail FDR.
- ARID2's phase-4 Lymphoid interaction did not meet the prespecified 0.05 FDR
  threshold (FDR = 0.0684; source evidence tier: borderline_not_significant);
  the repository does not present it as significant.
- HDAC1 x Ovary/Fallopian Tube as tentative, in tension with literature.
- The null phase-5 co-dependency network (0/4,851 pairs).
- The Machine-vs-Blueprint independent branch closed with no novel
  generalizable target.

## 6. Reproducibility caveats

- The driver-context scan generating script was not retained in the source
  tree; its outputs are retained and used with provenance, but exact
  re-execution of that specific scan is not possible from the retained files.
- The scan's p-value for IDH2->WRN (2.72e-22) differs from the transparent
  Welch p (0.0227) in the confounding report; the report's Welch comparison is
  used for the public robustness table and the discrepancy is documented in
  the audit.
- Exact historical package versions are unknown; the environment is
  reconstructed from source code.

## 7. AI-assisted development disclosure

Parts of code development and documentation were assisted by AI-based
programming tools; all reported results were checked against authoritative
project outputs.
