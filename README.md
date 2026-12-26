# Microbiome Diversity Analysis

R script for alpha and beta diversity analysis of microbiome data, with statistical tests and figures.

## Features

**Alpha diversity**

- Box plots by treatment and sampling time
- Kruskal-Wallis test for each metric
- Dunn's test for pairwise comparisons, with Bonferroni correction

**Beta diversity**

- Bray-Curtis, Jaccard and Sorensen distances
- PCoA and t-SNE plots
- PERMANOVA for treatment and sampling time
- Pairwise PERMANOVA between treatments, with Bonferroni correction
- Test of group dispersion

## Requirements

- R
- dplyr
- tidyr
- ggplot2
- ggpubr
- rstatix
- vegan
- Rtsne

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "ggpubr", "rstatix", "vegan", "Rtsne"))
```

## Input

Three CSV files in the working directory.

`otu_table.csv`: OTUs in rows, samples in columns

| OTU | S1 | S2 | S3 |
|---|---|---|---|
| OTU1 | 120 | 98 | 143 |
| OTU2 | 15 | 22 | 9 |

`alpha_diversity.csv`: one row per sample, one column per metric (for example, exported from QIIME 2)

| sample_id | Shannon_Diversity_Index | Observed_Features | Faiths_Phylogenetic_Diversity | Pielous_Evenness |
|---|---|---|---|---|
| S1 | 6.2 | 410 | 31.5 | 0.72 |
| S2 | 6.5 | 435 | 33.1 | 0.74 |

`metadata.csv`: one row per sample

| sample_id | Treatment | DAT |
|---|---|---|
| S1 | Control | Day 00 |
| S2 | Treated | Day 00 |
| S3 | Control | Day 03 |

`DAT` is the sampling time.

## Usage

```r
source("diversity_analysis.R")
```

Settings are at the top of the script.

| Setting | Default | Description |
|---|---|---|
| `otu_file` | `otu_table.csv` | OTU table |
| `alpha_file` | `alpha_diversity.csv` | Alpha diversity table |
| `metadata_file` | `metadata.csv` | Sample metadata |
| `output_dir` | `results` | Output folder |
| `group_var` | `Treatment` | Metadata column with the groups to compare |
| `time_var` | `DAT` | Metadata column with the sampling time |
| `alpha_metrics` | four metrics | Alpha diversity columns to analyze |
| `permutations` | `999` | Permutations for PERMANOVA and the dispersion test |
| `tsne_perplexity` | `5` | t-SNE perplexity |

## Output

| File | Description |
|---|---|
| `alpha_Treatment.png`, `alpha_DAT.png` | Alpha diversity box plots |
| `alpha_kruskal_*.csv` | Kruskal-Wallis results |
| `alpha_dunn_*.csv` | Dunn's test results |
| `beta_pcoa.png` | PCoA for each distance |
| `beta_tsne.png` | t-SNE for each distance |
| `beta_permanova.csv` | PERMANOVA results |
| `beta_permanova_pairwise.csv` | Pairwise PERMANOVA between treatments |
| `beta_dispersion.csv` | Test of group dispersion |

## Notes

- Distances are calculated from Hellinger-transformed abundances.
- PERMANOVA tests treatment and sampling time in the same model, each adjusted for the other.
- PERMANOVA is sensitive to differences in spread between groups, so its results should be read together with the dispersion test.
- t-SNE is for visualization only. Distances between clusters are not meaningful.
- Samples are treated as independent. Repeated sampling of the same unit over time is not modeled.

## Author

Sarobi Das
