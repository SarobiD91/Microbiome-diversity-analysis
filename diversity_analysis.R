# Alpha and beta diversity analysis
#
# Alpha diversity: box plots, Kruskal-Wallis and Dunn's tests
# Beta diversity:  Bray-Curtis, Jaccard and Sorensen distances with PCoA,
#                  t-SNE, PERMANOVA and a test of group dispersion
#
# Input
#   otu_table.csv        first column OTU, one column per sample
#   alpha_diversity.csv  column sample_id and one column per diversity metric
#   metadata.csv         columns sample_id, Treatment and DAT (sampling time)
#
# Output: figures (.png) and tables (.csv) in the results folder
#
# Packages:
#   install.packages(c("dplyr", "tidyr", "ggplot2", "ggpubr", "rstatix",
#                      "vegan", "Rtsne"))

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(vegan)
library(Rtsne)

## 1. Settings ---------------------------------------------------------------

otu_file      <- "otu_table.csv"
alpha_file    <- "alpha_diversity.csv"
metadata_file <- "metadata.csv"
output_dir    <- "results"

group_var <- "Treatment"   # metadata column with the groups to compare
time_var  <- "DAT"         # metadata column with the sampling time

# Alpha diversity columns to analyze
alpha_metrics <- c("Shannon_Diversity_Index", "Observed_Features",
                   "Faiths_Phylogenetic_Diversity", "Pielous_Evenness")

permutations    <- 999   # for PERMANOVA and the dispersion test
tsne_perplexity <- 5     # must be smaller than (number of samples - 1) / 3

set.seed(123)            # makes t-SNE and the permutation tests reproducible

## 2. Load the data ----------------------------------------------------------

otu_table  <- read.csv(otu_file, check.names = FALSE)
alpha_data <- read.csv(alpha_file)
metadata   <- read.csv(metadata_file) %>%
  mutate(across(all_of(c(group_var, time_var)), as.factor))

dir.create(output_dir, showWarnings = FALSE)

save_table <- function(x, name) {
  write.csv(x, file.path(output_dir, paste0(name, ".csv")), row.names = FALSE)
}
save_plot <- function(p, name, width, height) {
  print(p)
  ggsave(file.path(output_dir, paste0(name, ".png")), p,
         width = width, height = height, dpi = 300, bg = "white")
}

# Color palette, extended when there are more levels than colors
make_colors <- function(n) {
  colors <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a",
              "#66a61e", "#e6ab02", "#a6761d", "#666666")
  if (n > length(colors)) colorRampPalette(colors)(n) else colors[seq_len(n)]
}

## 3. Alpha diversity --------------------------------------------------------

# Metric names for the plots, e.g. "Pielous_Evenness" becomes "Pielou's Evenness"
clean_name <- function(x) sub("^(Faith|Pielou)s", "\\1's", gsub("_", " ", x))

alpha_long <- alpha_data %>%
  select(sample_id, all_of(alpha_metrics)) %>%
  pivot_longer(-sample_id, names_to = "Metric", values_to = "Value") %>%
  inner_join(metadata, by = "sample_id") %>%
  filter(!is.na(Value)) %>%
  mutate(Metric = factor(clean_name(Metric), levels = clean_name(alpha_metrics)))

if (nrow(alpha_long) == 0) {
  stop("No sample_id in the metadata matches the alpha diversity table.")
}

analyze_alpha <- function(variable, show_pairs) {
  test_formula <- reformulate(variable, "Value")

  # Overall difference between groups
  kruskal <- alpha_long %>%
    group_by(Metric) %>%
    kruskal_test(test_formula) %>%
    ungroup()

  # Pairwise comparisons with Bonferroni correction
  dunn <- alpha_long %>%
    group_by(Metric) %>%
    dunn_test(test_formula, p.adjust.method = "bonferroni") %>%
    ungroup()

  save_table(select(kruskal, Metric, n, statistic, df, p),
             paste0("alpha_kruskal_", variable))
  save_table(select(dunn, Metric, group1, group2, n1, n2, statistic, p, p.adj),
             paste0("alpha_dunn_", variable))

  # Kruskal-Wallis p-value shown in the title of each panel
  panel_titles <- setNames(
    paste0(kruskal$Metric, "\nKruskal-Wallis p = ", signif(kruskal$p, 2)),
    kruskal$Metric)

  p <- ggplot(alpha_long, aes(x = .data[[variable]], y = Value)) +
    geom_boxplot(aes(fill = .data[[variable]]),
                 outlier.shape = NA, alpha = 0.7, width = 0.5) +
    geom_jitter(width = 0.15, size = 1.5, alpha = 0.6) +
    facet_wrap(~ Metric, scales = "free_y",
               labeller = as_labeller(panel_titles)) +
    scale_fill_manual(values = make_colors(nlevels(alpha_long[[variable]]))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
    labs(x = NULL, y = NULL) +
    theme_bw(base_size = 13) +
    theme(legend.position = "none",
          panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1))

  # Brackets for the pairs that differ in Dunn's test
  pairs <- dunn %>%
    filter(p.adj < 0.05) %>%
    left_join(alpha_long %>%
                group_by(Metric) %>%
                summarise(top = max(Value), range = max(Value) - min(Value)),
              by = "Metric") %>%
    group_by(Metric) %>%
    mutate(y.position = top + range * 0.1 * row_number()) %>%
    ungroup()

  if (show_pairs && nrow(pairs) > 0) {
    p <- p + stat_pvalue_manual(pairs, label = "p.adj.signif", tip.length = 0.01)
  }

  save_plot(p, paste0("alpha_", variable), width = 9, height = 8)
  print(kruskal)
}

analyze_alpha(group_var, show_pairs = TRUE)
# Brackets are left out over time because there are many pairs (see the table)
analyze_alpha(time_var, show_pairs = FALSE)

## 4. Beta diversity: distances ----------------------------------------------

# Samples in rows, OTUs in columns
otu_matrix <- t(as.matrix(otu_table[, -1]))
colnames(otu_matrix) <- otu_table$OTU

# Keep the samples present in both tables, in the same order
samples    <- intersect(metadata$sample_id, rownames(otu_matrix))
if (length(samples) == 0) {
  stop("No sample_id in the metadata matches a column name in the OTU table.")
}
otu_matrix <- otu_matrix[samples, ]
sample_info <- metadata[match(samples, metadata$sample_id), ] %>% droplevels()

# Hellinger transformation (square root of the relative abundance)
otu_hellinger <- decostand(otu_matrix, method = "hellinger")

distances <- list(
  "Bray-Curtis" = vegdist(otu_hellinger, method = "bray"),
  "Jaccard"     = vegdist(otu_hellinger, method = "jaccard"),
  "Sorensen"    = vegdist(otu_hellinger, method = "bray", binary = TRUE)
)

## 5. Beta diversity: statistics ---------------------------------------------

beta_formula <- reformulate(c(group_var, time_var), "d")

# PERMANOVA. by = "margin" tests each factor after accounting for the other
run_permanova <- function(d, info) {
  environment(beta_formula) <- environment()
  result <- adonis2(beta_formula, data = info,
                    permutations = permutations, by = "margin")
  data.frame(Factor = rownames(result), Df = result$Df, R2 = result$R2,
             F = result$F, P_value = result$`Pr(>F)`)
}

permanova <- bind_rows(
  lapply(distances, run_permanova, info = sample_info), .id = "Distance")
save_table(permanova, "beta_permanova")
print(permanova)

# Pairwise PERMANOVA between groups with Bonferroni correction
group_pairs <- combn(levels(sample_info[[group_var]]), 2, simplify = FALSE)

pairwise <- bind_rows(lapply(names(distances), function(name) {
  bind_rows(lapply(group_pairs, function(pair) {
    keep   <- sample_info[[group_var]] %in% pair
    d      <- as.dist(as.matrix(distances[[name]])[keep, keep])
    result <- run_permanova(d, droplevels(sample_info[keep, ]))
    result <- result[result$Factor == group_var, ]
    data.frame(Distance = name, Group_1 = pair[1], Group_2 = pair[2],
               R2 = result$R2, F = result$F, P_value = result$P_value)
  })) %>%
    mutate(P_adjusted = p.adjust(P_value, method = "bonferroni"))
}))
save_table(pairwise, "beta_permanova_pairwise")

# Test of group dispersion. A significant result means that the groups differ
# in spread, which can also make PERMANOVA significant
dispersion <- bind_rows(lapply(names(distances), function(name) {
  bind_rows(lapply(c(group_var, time_var), function(variable) {
    model  <- betadisper(distances[[name]], sample_info[[variable]])
    result <- permutest(model, permutations = permutations)$tab
    data.frame(Distance = name, Factor = variable,
               F = result$F[1], P_value = result$`Pr(>F)`[1])
  }))
}))
save_table(dispersion, "beta_dispersion")
print(dispersion)

## 6. Beta diversity: PCoA and t-SNE plots -----------------------------------

pcoa_data <- list()
tsne_data <- list()

for (name in names(distances)) {
  # PCoA, keeping every axis with a positive eigenvalue
  pcoa <- suppressWarnings(
    cmdscale(distances[[name]], k = length(samples) - 1, eig = TRUE))
  explained <- round(100 * pcoa$eig[1:2] / sum(pcoa$eig), 1)
  test <- permanova[permanova$Distance == name & permanova$Factor == group_var, ]

  pcoa_data[[name]] <- data.frame(
    sample_info,
    Axis_1 = pcoa$points[, 1],
    Axis_2 = pcoa$points[, 2],
    Panel  = paste0(name, "\nPC1 ", explained[1], "%, PC2 ", explained[2], "%\n",
                    group_var, ": R2 = ", round(test$R2, 3),
                    ", p = ", test$P_value))

  # t-SNE on the PCoA axes
  tsne <- Rtsne(pcoa$points, dims = 2, perplexity = tsne_perplexity)
  tsne_data[[name]] <- data.frame(
    sample_info, Axis_1 = tsne$Y[, 1], Axis_2 = tsne$Y[, 2], Panel = name)
}

plot_ordination <- function(data, x_label, y_label) {
  ggplot(bind_rows(data), aes(x = Axis_1, y = Axis_2,
                              color = .data[[time_var]],
                              shape = .data[[group_var]])) +
    geom_point(size = 3, alpha = 0.8) +
    facet_wrap(~ Panel, scales = "free") +
    scale_color_manual(values = make_colors(nlevels(sample_info[[time_var]]))) +
    scale_shape_manual(
      values = rep_len(c(16, 17, 15, 18, 8, 3), nlevels(sample_info[[group_var]]))) +
    labs(x = x_label, y = y_label) +
    theme_bw(base_size = 13) +
    theme(panel.grid = element_blank(), legend.position = "bottom",
          legend.box = "vertical")
}

save_plot(plot_ordination(pcoa_data, "PC1", "PC2"),
          "beta_pcoa", width = 13, height = 6.5)
save_plot(plot_ordination(tsne_data, "t-SNE 1", "t-SNE 2"),
          "beta_tsne", width = 13, height = 6)
