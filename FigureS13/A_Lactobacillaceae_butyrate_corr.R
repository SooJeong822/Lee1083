## Figure S13A: Generate All_lactobacilli_associations.tsv from .qza inputs
## and filter positive associations with butyrate candidates

## 0) Packages
library(qiime2R)
library(phyloseq)
library(tidyverse)
library(compositions) # for clr()

## 1) Input and output files (place files in FigureS13A/ or update relative paths)
feature_qza <- "table.qza"
tax_qza     <- "taxonomy.qza"
meta_file   <- "sample-metadata.tsv"
assoc_out   <- "All_lactobacilli_associations.tsv"

lacto_order <- c(
  "Lactiplantibacillus",
  "Lactobacillus",
  "Ligilactobacillus",
  "HT002"
)

## 2) Load metadata and QIIME2 artifacts
meta_raw <- read.delim(
  meta_file,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)
meta <- meta_raw %>%
  filter(`sample-id` != "#q2:types") %>%
  column_to_rownames("sample-id")

feat <- suppressWarnings(read_qza(feature_qza))$data
feat_mat <- as.matrix(feat)

tax <- suppressWarnings(read_qza(tax_qza))$data
rownames(tax) <- tax$Feature.ID

split_tax <- strsplit(as.character(tax$Taxon), ";\\s*")
pad7 <- function(x) {
  x <- trimws(x)
  x <- gsub("^[a-z]__+", "", x)
  if (length(x) < 7) c(x, rep(NA, 7 - length(x))) else x[1:7]
}
tax_mat <- do.call(rbind, lapply(split_tax, pad7))
colnames(tax_mat) <- c("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species")
rownames(tax_mat) <- rownames(tax)

common_samp <- intersect(colnames(feat_mat), rownames(meta))
feat_mat <- feat_mat[, common_samp, drop = FALSE]
meta2 <- meta[common_samp, , drop = FALSE]

common_taxa <- intersect(rownames(feat_mat), rownames(tax_mat))
feat_mat <- feat_mat[common_taxa, , drop = FALSE]
tax_mat  <- tax_mat[common_taxa, , drop = FALSE]

ps <- phyloseq(
  otu_table(feat_mat, taxa_are_rows = TRUE),
  tax_table(as.matrix(tax_mat)),
  sample_data(meta2)
)

## 3) Subset post-treatment DSS-background samples and aggregate to Genus
# Adjust filter condition to match post-treatment DSS-background samples (n = 30)
ps_sub <- subset_samples(ps, timepoint == "After" & group != "Control")
ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

ps_genus <- tax_glom(ps_sub, "Genus", NArm = FALSE)
tax_df   <- as.data.frame(tax_table(ps_genus), stringsAsFactors = FALSE)
otu_df   <- as.data.frame(otu_table(ps_genus))

if (!taxa_are_rows(ps_genus)) {
  otu_df <- as.data.frame(t(otu_df))
}

genus_clean <- ifelse(
  is.na(tax_df$Genus) | tax_df$Genus == "" | tax_df$Genus == "uncultured",
  paste0("unclassified_", rownames(tax_df)),
  tax_df$Genus
)
rownames(otu_df) <- make.unique(genus_clean)

## 4) CLR transformation and Spearman correlation -> save TSV
clr_mat <- apply(as.matrix(otu_df) + 0.5, 2, function(x) as.numeric(clr(x)))
rownames(clr_mat) <- rownames(otu_df)

all_genera <- rownames(clr_mat)
lacto_present <- intersect(lacto_order, all_genera)

pairs_all <- expand.grid(
  Lactobacillus_genus = lacto_present,
  Connected_genus     = all_genera,
  stringsAsFactors    = FALSE
) %>%
  filter(Lactobacillus_genus != Connected_genus)

assoc_generated <- pairs_all %>%
  rowwise() %>%
  mutate(
    test_obj = list(cor.test(
      as.numeric(clr_mat[Lactobacillus_genus, ]),
      as.numeric(clr_mat[Connected_genus, ]),
      method = "spearman",
      exact = FALSE
    )),
    rho     = unname(test_obj$estimate),
    P_value = test_obj$p.value
  ) %>%
  ungroup() %>%
  select(-test_obj) %>%
  mutate(
    FDR_all_pairs = p.adjust(P_value, method = "BH"),
    Association_direction = ifelse(rho >= 0, "Positive", "Negative")
  )

write_tsv(assoc_generated, assoc_out)

## 5) Filter positive associations (rho > 0, P < 0.05, FDR < 0.20) and plot
plot_df <- assoc_generated %>%
  filter(
    Lactobacillus_genus %in% lacto_order,
    rho > 0,
    P_value < 0.05,
    FDR_all_pairs < 0.20
  ) %>%
  mutate(
    Lactobacillus_genus = factor(Lactobacillus_genus, levels = lacto_order),
    label_txt = sprintf("rho = %.2f; q = %.3f", rho, FDR_all_pairs)
  ) %>%
  group_by(Lactobacillus_genus) %>%
  arrange(desc(rho), .by_group = TRUE) %>%
  ungroup() %>%
  mutate(
    pair_id = factor(
      paste(Lactobacillus_genus, Connected_genus, sep = "___"),
      levels = rev(paste(Lactobacillus_genus, Connected_genus, sep = "___"))
    )
  )

print(plot_df %>% select(Lactobacillus_genus, Connected_genus, rho, P_value, FDR_all_pairs))

p_s13a <- ggplot(plot_df, aes(x = rho, y = pair_id)) +
  geom_vline(xintercept = 0, color = "black", linewidth = 0.6) +
  geom_segment(
    aes(x = 0, xend = rho, y = pair_id, yend = pair_id),
    color = "#4A708B",
    linewidth = 1.1
  ) +
  geom_point(color = "#4A708B", size = 3.5) +
  geom_text(
    aes(x = rho + 0.015, label = label_txt),
    hjust = 0,
    size = 3.2,
    color = "black"
  ) +
  facet_grid(
    Lactobacillus_genus ~ .,
    scales = "free_y",
    space = "free_y"
  ) +
  scale_y_discrete(labels = function(x) sub("^.+___", "", x)) +
  scale_x_continuous(
    limits = c(0, max(plot_df$rho, na.rm = TRUE) + 0.22),
    breaks = seq(0, 0.7, by = 0.1)
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.background.y = element_rect(fill = "#DCE6EC", color = "black"),
    strip.text.y.right = element_text(angle = 0, face = "bold", hjust = 0),
    axis.text.y = element_text(face = "italic", color = "black"),
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 10, color = "grey30")
  ) +
  labs(
    title = "Positive Lactobacillaceae-butyrate-associated co-abundance candidates",
    subtitle = paste0(
      "CLR-transformed Spearman correlations in post-treatment DSS-background samples (n = ",
      ncol(clr_mat),
      ")"
    ),
    x = "Spearman correlation coefficient (rho)",
    y = NULL
  )

print(p_s13a)