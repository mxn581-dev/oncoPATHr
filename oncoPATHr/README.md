# oncoPATHr

<!-- badges: start -->
[![R-CMD-check](https://github.com/mxn581-dev/oncoPATHr/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/mxn581-dev/oncoPATHr/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

**oncoPATHr** is the clinical translation layer for
[VNNBio](https://github.com/mxn581-dev/VNNBio). It takes standard somatic
mutation data (MAF files) and produces pathway-level treatment resistance and
sensitivity profiles — bridging tumor sequencing reports and actionable
clinical interpretation.

## Pipeline

```
MAF file → parseMaf() → scoreMutations() → mapPathways() → predictPathway()
              ↓              ↓                  ↓                ↓
           MafData    MutationScores     PathwayScores   PathwayPrediction
```

## Quick Start

```r
library(oncoPATHr)

# 1. Parse a MAF file
maf_data <- parseMaf("path/to/mutations.maf")

# 2. Score mutations at the gene level
scores <- scoreMutations(maf_data, method = "binary")

# 3. Map to pathways (MSigDB Hallmark)
pw_scores <- mapPathways(scores, pathway_map = "hallmark")

# 4. Visualize
plotDisruption(pw_scores, top_n = 15)
plotWaterfall(pw_scores, sample_idx = 1)

# 5. Predict with a trained VNNBio model (requires VNNBio)
prediction <- predictPathway(pw_scores, model = trained_vnn_model)
```

## Scoring Strategies

| Method | Description | When to Use |
|--------|-------------|-------------|
| `binary` | 1 if mutated, 0 otherwise | Default; simple and interpretable |
| `impact` | Weighted by SIFT/PolyPhen scores | When functional impact matters |
| `frequency` | Weighted by cohort mutation frequency | To highlight recurrent drivers |

## Installation

```r
# From GitHub
remotes::install_github("mxn581-dev/oncoPATHr")
```

## Dependencies

**Core** (Imports): Matrix, S4Vectors, ggplot2, data.table

**Optional** (Suggests): VNNBio (prediction), maftools (MAF object input), msigdbr (MSigDB pathways)

## License

Artistic-2.0
