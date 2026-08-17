# Confounding Framework

## 1. Why apparent genotype-dependency associations may be confounded

Two confounding paths are central to this project:

### Path A: genotype -> cancer lineage -> baseline dependency

```text
genotype
  -> cancer lineage
  -> baseline dependency
```

If a mutation is enriched in a specific lineage (e.g., an ovarian-cancer-
enriched mutation), and that lineage is intrinsically dependent on gene X,
then a MUT-vs-WT comparison can appear to show a genotype-specific dependency
that is actually a lineage effect.

### Path B: genotype -> expression / copy number -> dependency phenotype

```text
genotype
  -> gene expression / copy number
  -> dependency phenotype
```

If the mutation co-occurs with altered expression or copy-number of the
dependency gene, the dependency shift may reflect the molecular state rather
than the genotype itself.

### Path C: genotype -> mutation burden / MSI -> dependency phenotype

```text
genotype
  -> hypermutation / MSI context
  -> dependency phenotype
```

IDH2 mutations are enriched in MSI/hypermutated models; the IDH2->WRN raw
signal is the concrete example in this project.

## 2. Controls actually used

| Control | Primary scan | ARID1A case study | WRN/IDH2 sensitivity |
| --- | --- | --- | --- |
| Lineage | lineage-adjusted effect column | OLS with lineage dummies + stratified consistency | lineage dummies in regression (model 3/4) |
| Expression | expression covariates available for 991 models; axis-flow table stores expression values | not included in phase-3 model | WRN expression included (HC3 model) |
| Copy number | CNV covariates available for 220 models (~21-22% of axis-flow rows) | not included in phase-3 model | WRN CNV included; TIMM17A CNV model had 0 usable rows |
| MSI | not in primary scan | not in case study | explicit MSI filtering + MSI covariate |
| Mutation burden | anchor burden count | not in case study | mutation-burden covariate + hypermutation filtering |
| Pan-essentiality | common-essential flag + penalty | positive/negative control framework + common-essential heuristic control | TIMM17A common-essential status checked |

## 3. Concrete example (documented from the actual analysis)

IDH2 functional mutation is enriched in MSI/hypermutated models (14 IDH2
models: 5 direct-MSI, 9 top-10 hypermutated; OR = 7.7 for MSI, Fisher p =
0.0018). The raw IDH2->WRN dependency-strength shift (1.055, Welch p = 0.0227)
attenuates after removing direct-MSI models (0.266, p = 0.266) and is
inconclusive after removing MSI/MMR/hypermut models (n = 3). This demonstrates
that the raw association is at least partly explained by MSI/hypermutation
context.

## 4. Coverage summary (verified numbers)

| Analysis | Expression coverage | Copy-number coverage |
| --- | --- | --- |
| Anchor-scan covariate set | 991 models with selected genes | 220 models mapped (~21-22% of the 195,787 axis-flow rows) |
| ARID1A phase-3 case study | not included in the model | not included in the model |
| WRN HC3 model (phase-1) | WRN expression included (247 complete cases) | WRN copy number included (247 complete cases) |
| IDH2-WRN-MSI audit | not applied in this audit | not applied in this audit |
| BRCA2-TIMM17A audit | TIMM17A expression available (n/s) | 0 usable rows; model failed |
| Differential co-dependency network | n/a | n/a |

## 5. What was NOT adjusted

Molecular covariate adjustment was performed where data support allowed;
coverage was incomplete and therefore does not constitute universal
expression/CNV adjustment across all associations.

- No claim is made of adjustment for variables not actually included. In
  particular, the phase-3 ARID1A model adjusts for lineage only; expression and
  copy-number adjustment were not part of that model.
- Copy-number adjustment was severely limited by data coverage in the anchor
  scan (21-22% non-missing) and was impossible for the BRCA2-TIMM17A model
  (0 usable rows).
- The IDH2-WRN-MSI audit applied MSI/hypermutation/mutation-burden controls but
  not expression/CNV adjustment.
