# Statistical Methods

## 1. Tests

### 1.1 Unadjusted MUT-vs-WT comparison

For each genotype x gene pair:

- Welch's t-test (unequal variance) on dependency values.
- Mann-Whitney U (two-sided).
- Cohen's d with pooled standard deviation.

ARID1A case-study example (ARID1B): n = 126 vs 703; delta = -0.2494;
Cohen's d = -1.226; Welch p = 1.18e-11; Mann-Whitney p = 3.09e-14.

### 1.2 Lineage-adjusted model

Ordinary least squares:

```text
dependency_gene ~ genotype_indicator + lineage_dummies
```

with the genotype coefficient (beta), standard error, t statistic, and p-value
reported; BH-FDR is applied across genes. The phase-1 WRN model additionally
included WRN expression and copy number and used HC3 robust standard errors.

### 1.3 Lineage-stratified consistency

Welch tests within each lineage (>= 3 models per group). Consistency = fraction
of tested lineages with the same direction of dependency shift. ARID1B was
negative in 12/12 lineages.

### 1.4 Cancer-type interaction (phase 4)

```text
dependency_gene ~ loss + cancer_type + loss:cancer_type
```

The interaction beta and FDR are reported across all gene x cancer-type
combinations.

### 1.5 Differential co-dependency network (phase 5)

Fisher's z comparison of independent Spearman correlations between ARID1A-loss
and WT groups, BH-FDR corrected, for all 4,851 gene pairs of the 99-gene panel.

## 2. Multiple testing

Benjamini-Hochberg FDR is applied separately within each stage (unadjusted
Welch p, Mann-Whitney p, lineage-adjusted p, interaction p, network p). FDR is
reported together with raw p to separate significance from discovery-rate
control.

## 3. Effect sizes

Effect sizes are reported as:

- mean/median dependency difference (delta),
- Cohen's d,
- regression beta with standard error (lineage-adjusted),
- raw effect in dependency-strength units (anchor scan, WRN analyses).

Effect size matters because with large WT groups (~1,000 models), even small
differences can reach small p-values; conversely, small MUT groups (n = 5-14)
produce unstable estimates regardless of p.

## 4. Small-group instability

Anchors with MUT n < 5 were not tested. For tested anchors with small n
(5-20), results are interpreted cautiously and are downgraded when filtering
analyses leave n < 5 (e.g., IDH2 n = 3 after MSI/MMR/hypermut removal).

## 4b. Molecular covariate coverage

Molecular covariate adjustment was performed where data support allowed;
coverage was incomplete and therefore does not constitute universal
expression/CNV adjustment across all associations. Concretely: the anchor-scan
covariate set contains expression data for 991 models and copy-number data for
220 models (~21-22% of axis-flow rows); the phase-3 ARID1A model does not
include expression or CNV; the WRN HC3 model includes WRN expression and CNV
(247 complete cases); the BRCA2-TIMM17A expression/CNV model had 0 usable CNV
rows. These limits are stated for every affected result in
`results/robustness_summary.tsv`.

## 5. Lineage adjustment and interpretation

Lineage adjustment can change the magnitude, direction, or significance of a
genotype-dependency association when the genotype is lineage-enriched. The
public repository reports both unadjusted and adjusted values so that the
effect of adjustment is visible (see `figures/lineage_adjustment.png`).

## 6. Candidate ranking

### 6.1 ARID1A case study (authoritative retiered rules)

- **Tier 1**: delta <= -0.10, Welch FDR < 0.10, lineage-adjusted beta < 0,
  lineage-adjusted FDR < 0.10, lineage consistency >= 0.60.
- **Tier 2**: negative delta with nominal and/or FDR-supported evidence, but
  not all Tier-1 criteria met.
- **Tier 3**: negative delta but limited statistical or lineage-adjusted
  support.
- **Positive-control trend**: positive-control gene with expected direction
  that does not pass Welch or lineage-adjusted FDR.
- **Not prioritized**: remaining genes.

### 6.2 Anchor scan

`penalized_score = dependency_shift_score x pan_essential_penalty`, where the
pan-essential penalty is 1.0 for non-common-essential hits and 0.25 for
common-essential hits. Tier 1 (high-confidence) = known/plausible control
candidates; Tier 2 = research candidates; Tier 3 = exploratory candidates.

## 7. Primary methods

The ARID1A case-study statistics (Welch/Mann-Whitney + BH-FDR + lineage-adjusted
OLS + consistency) are the primary statistical framework of the public
portfolio because they are fully reconstructable from retained source files.
The anchor scan adds a genome-wide perspective; its effect sizes and FDR values
are retained with provenance, but the generating script was not retained, and
its p-value implementation differs from the transparent Welch comparisons in
the later confounding reports (see `audit/authoritative_analysis_map.md`).
