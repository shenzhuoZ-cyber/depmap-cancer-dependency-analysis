# Cohort Definition

This document records the authoritative cohort definitions used in the public
analysis. All rules were extracted from the historical project records, not
reconstructed from memory.

## 1. Mutation-anchor cohorts (primary scan)

Source: `build_mutation_anchors.py` and `mutation_anchor_table_strict.csv`
(<ORIGINAL_PROJECT_ROOT>\4.step1).

### 1.1 Variant classes

- **Known hotspot**: curated protein-change patterns for oncogenes, e.g.,
  KRAS/NRAS/HRAS G12/G13/Q61, BRAF V600E/V600K, PIK3CA E542K/E545K/H1047R,
  EGFR L858R/T790M/G719x/L861Q, IDH1 R132x, IDH2 R140x/R172x, CTNNB1 S33/S37/
  T41/S45.
- **Loss-of-function (LOF)**: frameshift, stop-gained/stop-lost, start-loss,
  splice-acceptor/donor, splice-site.
- **Functional damaging candidate**: missense/protein-altering variants in a
  curated cancer-gene list (22 tumor suppressors + 21 oncogenes) passing
  REVEL >= 0.50 or CADD PHRED >= 20.

### 1.2 Technical quality (Layer 1)

- DP >= 30, VAF >= 0.05, gnomAD AF <= 0.01 (missing gnomAD kept).

### 1.3 Five-layer strict filter

1. Technical QC (above).
2. Functional impact (LOF or missense/protein-altering consequence).
3. Deleterious prediction (REVEL >= 0.50 or CADD >= 20).
4. Population rarity (gnomAD AF <= 0.01).
5. Cancer knowledge (gene in curated cancer-gene list or variant is a known
   hotspot).

`pass_all_five_layers = True` defines the strict anchor set; the
`pass_functional_exploratory_candidate` flag (layers 1-4) defines an
exploratory set.

### 1.4 MUT vs WT

- **MUT**: model carries at least one qualifying variant for the anchor
  feature (e.g., `BRAF_pV600E`).
- **WT**: model carries no qualifying variant for that anchor feature.
- Models with only exploratory-layer variants for that anchor are treated as
  WT for the strict analysis (documented decision).
- An anchor is tested only when MUT n >= 5 (109 of 1,233 anchor features were
  tested; WT n is typically ~1,000).

### 1.5 Copy number

Copy-number values were used as covariates where available, but were never used
to define a genotype cohort; continuous copy number is not treated as loss.

## 2. ARID1A case-study cohort

Source: `build_arid1a_status_table.py` and `arid1a_status_table.csv`
(<ORIGINAL_PROJECT_ROOT>\5.ARID1A\phase1-2).

### 2.1 Status categories (all 2,154 Model.csv records)

| Status | n | Definition |
| --- | --- | --- |
| loss | 175 | baseline LOF mutation evidence (Nonsense_Mutation, Frame_Shift_Del/Ins, Splice_Site, damaging splice, stop_gained, start_lost, transcript_ablation) |
| WT | 1,149 | strict wild type (no qualifying ARID1A alteration) |
| ambiguous | 390 | missense, in-frame indel, nonstop, unknown, splice-region only |
| missing | 440 | no usable mutation data |

### 2.2 Explicit rules

- Low expression alone is **never** used as the definition of loss.
- Missense-only alteration is **ambiguous**, not loss.
- Continuous copy number is **not** treated as deep deletion (threshold
  disabled); a continuous-CNV low threshold only flags ambiguity.
- Deep-deletion terms in mutation annotations would count as loss evidence only
  if present; none drove the final loss calls.

### 2.3 Final analysis cohort

The phase-3 dependency analysis requires complete ARID1A status + CRISPR
gene-effect data + non-missing lineage:

| Group | n |
| --- | --- |
| ARID1A loss | 126 |
| WT | 703 |
| Total | 829 |

The 12 lineages with >= 3 loss and >= 3 WT models were tested in lineage-
stratified consistency checks.

## 3. MSI / WRN cohorts (sensitivity only)

- Phase-1 generation: MSI models n = 75 vs non-MSI/MSS proxy n = 1,133 (out of
  1,208 CRISPR models). The proxy caveat is documented; this generation is
  superseded for the IDH2 question by the corrected confounding audit.
- Corrected IDH2 audit: IDH2 functional-mut n = 11 vs WT n = 1,032 for WRN
  dependency (plus 3 IDH2 models without WRN data); after removing direct-MSI
  models: n = 6 vs 962; after removing MSI/MMR/hypermut: n = 3 vs 833.
- BRCA2-LOF audit: n = 29 vs 1,014 for TIMM17A; after removing direct-MSI:
  n = 12 vs 956.

## 4. Changes between project versions

- Tiering changed between the initial phase-3 ranking and the final retiered
  table; the **retiered table** is authoritative (see
  `docs/evidence_framework.md`).
- The axis-flow table went through three generations (deduplicated -> exact
  cell values -> source-verified); the **source-verified** generation is
  authoritative (0/300 direct-source mismatches per sampled field).
- Multi-threshold scoring (score 1-5) was replaced by the source-verified tier
  framework.
