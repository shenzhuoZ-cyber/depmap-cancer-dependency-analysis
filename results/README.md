# Results

All public result tables are compact, aggregated statistics derived from the
authoritative analysis outputs. Raw DepMap matrices are never redistributed.

| File | Contents | Units |
| --- | --- | --- |
| `cohort_definition_summary.tsv` | Final cohort counts for the anchor scan, the ARID1A case study, and the WRN/BRCA2 sensitivity analyses | models |
| `key_statistics.tsv` | Headline metrics reported in the README, with descriptions and source stage | mixed (documented per row) |
| `representative_dependencies.tsv` | Selected strong, conditional, weak/null, and attenuated genotype-dependency examples with a `result_class` label | gene x genotype comparison |
| `candidate_summary.tsv` | Final candidate tiers for both frameworks (ARID1A case study and anchor scan) | genes / candidates |
| `robustness_summary.tsv` | Per-signal sensitivity status across unadjusted, lineage, expression/CNV, and other controls, with `result_class` and `coverage_notes` | signal |
| `result_provenance.tsv` | Every README number mapped to its source file and columns | mixed |

## Units policy

The analysis explicitly distinguishes:

- cell lines / models (n),
- genes (n),
- gene x genotype comparisons (n),
- lineage x gene comparisons (n),
- candidate genes (n).

`result_provenance.tsv` records the unit of every reported value. Group sizes
(e.g., n = 126 ARID1A-loss vs 703 WT) are never conflated with the number of
genes tested (99), the number of comparisons (4,851 network pairs), or the
number of lineages (12).

## Regeneration

These tables are regenerated from the authoritative project outputs by:

```text
python scripts/09_generate_summary.py --input-root <ORIGINAL_PROJECT_ROOT> --output-dir results
```
