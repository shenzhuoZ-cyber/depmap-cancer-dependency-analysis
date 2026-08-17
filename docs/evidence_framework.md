# Evidence Framework

## 1. Purpose

The evidence framework converts raw dependency statistics into interpretable,
tiered candidates without overclaiming. Two frameworks are used, each
reconstructed from the authoritative project outputs.

## 2. Mutation-anchor pipeline (primary scan)

### 2.1 Layers

| Layer | Measures | Type |
| --- | --- | --- |
| Unadjusted dependency shift | MUT vs WT difference (strength or gene-effect) | statistical |
| BH-FDR | genome-wide false-discovery control within stage | statistical |
| Lineage adjustment | genotype coefficient in lineage-adjusted model | statistical control |
| Mutation-burden / anchor burden | covariate or burden count | statistical control |
| Expression / CNV | covariates where coverage allowed | statistical control |
| Pan-essential penalty | multiplicative penalty (0.25 common-essential) | statistical control |
| Mechanism coherence | pathway/dependency-pathway annotation of the hit | biological prioritization |

The final tier files (source-verified generation) classify:

- **Tier 1 (high confidence, n = 13)**: known or plausible control candidates,
  e.g., NRAS pQ61K -> NRAS, BRAF pV600E -> BRAF and MAP2K1, NRAS pQ61R -> NRAS.
- **Tier 2 (research, n = 2)**: e.g., NRAS pQ61K -> RAF1, NRAS pQ61R -> RAF1.
- **Tier 3 (exploratory, n = 431)**: remaining candidates with
  expression/CNV-control scores of 0.5 and reduced mechanism coherence.
- `full_depmap_soft_ranked_candidates.csv` exists but contains no rows (the
  soft-ranking output was planned but not populated).

### 2.2 Pan-essential penalty summary

From `pan_essential_penalty_summary.csv`: 9,733 non-common-essential hits
(median penalized score 0.0246) vs 1,314 common-essential hits (median 0.0129),
showing that the penalty reduces common-essential inflation.

## 3. ARID1A case study

### 3.1 Controls

- **Positive controls** (curated before analysis): ARID1B, EZH2, GFPT1, KEAP1
  (ARID1A-positive-control set) and BRD4 x Breast (phase-4 validated control).
- **Negative controls**: 1,000 size-matched random gene sets, 1,000 shuffled
  ARID1A-label permutations, lineage-only baseline, CNV-only baseline,
  common-essential heuristic (mean gene effect < -0.5, sd < 0.25), unrelated
  pathway sets (left empty pending curation).

### 3.2 Final tiers (retiered table, 99 genes)

| Final priority | n | Genes |
| --- | --- | --- |
| Tier 1 | 3 | ARID1B; BRD2; ARID2 |
| Tier 2 | 0 | - |
| Positive-control trend | 3 | KEAP1; GFPT1; EZH2 |
| Tier 3 | 41 | CREBBP; HDAC1; HDAC3; PBRM1; SIRT3; SMARCD1; EP400; NCOR1; SMARCE1; BRD9; SUZ12; BAZ1B; BMI1; BCL7A; DPF3; HDAC5; SIRT2; SIN3A; SIRT4; MBD3; DNMT3A; ACTL6B; EZH1; BRDT; EED; TET1; GATAD2A; CHD4; KAT2B; DNMT3B; CHD3; PCGF3; HDAC7; TET3; PCGF6; HDAC4; CBX7; SMARCA2; TET2; HDAC10; EP300 |
| Not prioritized | 52 | remaining panel genes |

### 3.3 Tier criteria (authoritative)

See `docs/statistical_methods.md` section 6.1. ARID2 is Tier 1 by the automated
criteria, but its phase-4 cancer-type interaction did not meet the prespecified
FDR threshold (FDR = 0.0684; source evidence tier: borderline_not_significant);
the repository interprets it conservatively and does not present it as
significant.

## 4. What the framework does NOT claim

Tiers are evidence-prioritization labels for observational DepMap associations,
not validated therapeutic targets. Tier 3 and "not prioritized" genes are not
claimed to be non-dependencies; they simply lack statistical support in this
analysis.
