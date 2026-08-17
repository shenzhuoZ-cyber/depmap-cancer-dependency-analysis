# Data

This repository does **not** redistribute DepMap source matrices.

The public analysis uses DepMap Public 26Q1 files that must be downloaded from
the DepMap portal under the DepMap terms of use:

- CRISPRGeneEffect.csv
- CRISPRGeneDependency.csv
- CRISPRInferredCommonEssentials.csv
- Model.csv
- OmicsSomaticMutations.csv
- OmicsExpressionTPMLogp1HumanProteinCodingGenesStranded.csv
- OmicsCNGeneMC_WES.csv

`dataset_manifest.tsv` records each dataset's role in this analysis, its source,
the original file name, access date, and whether it is redistributed (all: no).

The `results/` tables contain only aggregated statistics and small candidate
summaries derived from the authoritative analysis outputs, not raw matrices.
