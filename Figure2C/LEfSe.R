## Figure 2C: LEfSe analysis (LDA > 2.5) comparing EGCG vs EGCG_A3-16 at After timepoint

## 0) Packages
library(qiime2R)
library(phyloseq)
library(microbiomeMarker)
library(tidyverse)

## 1) Input files (place files in Figure2C/ or update relative paths)
feature_qza <- "table.qza"
tax_qza     <- "taxonomy_uniform.qza"
meta_file   <- "sample-metadata.tsv"

## 2) Load phyloseq object and filter samples
physeq <- qza_to_phyloseq(
  features = feature_qza,
  taxonomy = tax_qza,
  metadata = meta_file
)

# Filter to 'After' timepoint and compare EGCG vs EGCG_A3-16 (Lp A3-16)
physeq_after  <- subset_samples(physeq, timepoint == "After")
physeq_subset <- subset_samples(physeq_after, group %in% c("EGCG", "EGCG_A3-16"))

# Relative abundance normalization
physeq_norm <- transform_sample_counts(physeq_subset, function(x) x / sum(x))

## 3) LEfSe at Genus level (LDA > 2.5)
lefse_results <- run_lefse(
  physeq_norm,
  group = "group",
  taxa_rank = "Genus",
  kw_cutoff = 0.05,
  lda_cutoff = 2.5
)

p_bar <- plot_ef_bar(lefse_results) +
  scale_fill_manual(values = c("EGCG" = "limegreen", "EGCG_A3-16" = "blue")) +
  theme_minimal() +
  theme(
    axis.text.y = element_text(size = 10, face = "italic", color = "black"),
    axis.text.x = element_text(size = 10, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5, margin = margin(b = 20)),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 11),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = "Discriminative Bacterial Taxa (LDA > 2.5)",
    x = "Taxa",
    y = "LDA Score (log 10)"
  )

print(p_bar)

## 4) Clean taxonomic prefixes and run LEfSe across all ranks (for cladogram)
tax_clean <- tax_table(physeq_norm) %>%
  as.data.frame() %>%
  mutate(across(everything(), ~str_replace_all(., "d__", ""))) %>%
  mutate(across(everything(), ~str_replace_all(., "[pcofgs]__", ""))) %>%
  as.matrix()

physeq_clean <- physeq_norm
tax_table(physeq_clean) <- tax_table(tax_clean)

lefse_all <- run_lefse(
  physeq_clean,
  group = "group",
  taxa_rank = "all",
  kw_cutoff = 0.05,
  lda_cutoff = 2.5
)

p_clado <- plot_cladogram(lefse_all, color = c("EGCG" = "limegreen", "EGCG_A3-16" = "blue"))
print(p_clado)

## 5) Export marker tables (optional, for external Galaxy/cladogram workflows)
mt_genus <- marker_table(lefse_results)
mt_all   <- marker_table(lefse_all)

tab_genus <- as.data.frame(as.matrix(mt_genus), stringsAsFactors = FALSE) %>%
  tibble::rownames_to_column(var = "feature")
tab_all <- as.data.frame(as.matrix(mt_all), stringsAsFactors = FALSE) %>%
  tibble::rownames_to_column(var = "feature")

feat_cols_g <- which(names(tab_genus) == "feature")
if (length(feat_cols_g) > 1) {
  tab_genus <- tab_genus[, -feat_cols_g[-1], drop = FALSE]
}

feat_cols_a <- which(names(tab_all) == "feature")
if (length(feat_cols_a) > 1) {
  tab_all <- tab_all[, -feat_cols_a[-1], drop = FALSE]
}

write.table(
  tab_genus,
  "LEfSe_EGCG_vs_A3-16_After_Genus.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  tab_all,
  "LEfSe_EGCG_vs_A3-16_After_AllRanks.tsv",
  sep = "\t", quote = FALSE, row.names = FALSE
)