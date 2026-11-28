## Figure S3D-E: DESeq2 differential abundance (Week 3 / 3rd timepoint)
## (D) DSS+EGCG vs DSS, (E) DSS+Gallic acid vs DSS

## 0) Packages
library(qiime2R)
library(phyloseq)
library(tidyverse)
library(DESeq2)

## 1) Input files (place files in FigureS3DE/ or update relative paths)
feature_qza <- "table.qza"
tax_qza     <- "taxonomy.qza"
meta_file   <- "sample-metadata.tsv"

## 2) Load metadata and clean group labels
meta_raw <- read.delim(meta_file, sep = "\t", check.names = FALSE)
meta <- meta_raw %>%
  filter(`sample-id` != "#q2:types") %>%
  mutate(
    group_clean = case_when(
      group == "control" ~ "Control",
      group == "dss"     ~ "DSS",
      group == "egcg"    ~ "DSS+EGCG",
      group == "gallate" ~ "DSS+Gallicacid",
      TRUE               ~ as.character(group)
    ),
    timepoint   = factor(timepoint, levels = c("1st", "2nd", "3rd")),
    group_clean = factor(
      group_clean,
      levels = c("Control", "DSS", "DSS+EGCG", "DSS+Gallicacid")
    )
  ) %>%
  column_to_rownames("sample-id")

## 3) Read feature table and taxonomy, build phyloseq object
feat <- suppressWarnings(read_qza(feature_qza))$data
feat_mat <- as.matrix(feat)

tax <- suppressWarnings(read_qza(tax_qza))$data
rownames(tax) <- tax$Feature.ID

split_tax <- strsplit(as.character(tax$Taxon), ";\\s*")
pad7 <- function(x) {
  x <- trimws(x)
  x <- gsub("[a-z]__", "", x)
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

## 4) Filter 3rd timepoint and aggregate to Genus
ps_3rd <- subset_samples(ps, timepoint == "3rd")
ps_3rd <- prune_taxa(taxa_sums(ps_3rd) > 0, ps_3rd)
ps_genus <- tax_glom(ps_3rd, "Genus")

tax_table_clean <- as.data.frame(tax_table(ps_genus)) %>%
  rownames_to_column("ASV_ID")

## 5) Figure S3D: DSS+EGCG vs DSS
ps_egcg_sub <- subset_samples(ps_3rd, group_clean %in% c("DSS", "DSS+EGCG"))
ps_egcg_sub <- prune_taxa(taxa_sums(ps_egcg_sub) > 0, ps_egcg_sub)
ps_egcg_genus <- tax_glom(ps_egcg_sub, "Genus")

ds_egcg <- phyloseq_to_deseq2(ps_egcg_genus, ~ group_clean)
ds_egcg <- DESeq(ds_egcg, test = "Wald", fitType = "parametric", sfType = "poscounts")

res_egcg_df <- as.data.frame(results(ds_egcg, contrast = c("group_clean", "DSS+EGCG", "DSS")))

sig_res_egcg <- res_egcg_df %>%
  rownames_to_column("ASV_ID") %>%
  left_join(tax_table_clean, by = "ASV_ID") %>%
  filter(!is.na(padj), padj < 0.05) %>%
  arrange(desc(log2FoldChange))

print("--- DSS+EGCG vs DSS (padj < 0.05) ---")
print(head(sig_res_egcg %>% select(ASV_ID, Genus, log2FoldChange, padj), 10))

p_egcg <- ggplot(
  sig_res_egcg,
  aes(x = reorder(Genus, log2FoldChange), y = log2FoldChange, fill = log2FoldChange > 0)
) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#4DB6AC", "FALSE" = "#F28B82"),
    labels = c("Increased in DSS", "Increased in DSS+EGCG")
  ) +
  theme_bw() +
  labs(
    title = "Differential Abundance: DSS+EGCG vs DSS",
    x = "Microbial Genus",
    y = "log2 Fold Change"
  )

print(p_egcg)

## 6) Figure S3E: DSS+Gallic acid vs DSS
ps_ga_sub <- subset_samples(ps_3rd, group_clean %in% c("DSS", "DSS+Gallicacid"))
ps_ga_sub <- prune_taxa(taxa_sums(ps_ga_sub) > 0, ps_ga_sub)
ps_ga_genus <- tax_glom(ps_ga_sub, "Genus")

ds_ga <- phyloseq_to_deseq2(ps_ga_genus, ~ group_clean)
ds_ga <- DESeq(ds_ga, test = "Wald", fitType = "parametric", sfType = "poscounts")

res_ga_df <- as.data.frame(results(ds_ga, contrast = c("group_clean", "DSS+Gallicacid", "DSS")))

sig_res_ga <- res_ga_df %>%
  rownames_to_column("ASV_ID") %>%
  left_join(tax_table_clean, by = "ASV_ID") %>%
  filter(!is.na(padj), padj < 0.05) %>%
  arrange(desc(log2FoldChange))

print("--- DSS+Gallic acid vs DSS (padj < 0.05) ---")
print(head(sig_res_ga %>% select(ASV_ID, Genus, log2FoldChange, padj), 10))

p_ga <- ggplot(
  sig_res_ga,
  aes(x = reorder(Genus, log2FoldChange), y = log2FoldChange, fill = log2FoldChange > 0)
) +
  geom_bar(stat = "identity") +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "#7986CB", "FALSE" = "#F28B82"),
    labels = c("Increased in DSS", "Increased in DSS+Gallicacid")
  ) +
  theme_bw() +
  labs(
    title = "Differential Abundance: DSS+Gallic acid vs DSS",
    x = "Microbial Genus",
    y = "log2 Fold Change"
  )

print(p_ga)