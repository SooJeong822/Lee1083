## Figure 1B: Genus-level UpSet plot at Week 3 (3rd timepoint)

## 0) Packages
library(qiime2R)
library(phyloseq)
library(tidyverse)
library(UpSetR)

## 1) Input files (place files in the same directory or update relative paths)
feature_qza <- "table.qza"
tax_qza     <- "taxonomy.qza"
meta_file   <- "sample-metadata.tsv"

## 2) Read and clean metadata
meta_raw <- read.delim(meta_file, sep = "\t", check.names = FALSE)
meta <- meta_raw %>%
  filter(`sample-id` != "#q2:types") %>%
  mutate(group_clean = case_when(
    group == "control" ~ "Control",
    group == "dss"     ~ "DSS",
    group == "egcg"    ~ "DSS+EGCG",
    group == "gallate" ~ "DSS+Gallic acid",
    TRUE               ~ as.character(group)
  )) %>%
  column_to_rownames("sample-id")

meta$timepoint   <- factor(meta$timepoint, levels = c("1st", "2nd", "3rd"))
meta$group_clean <- factor(
  meta$group_clean,
  levels = c("Control", "DSS", "DSS+EGCG", "DSS+Gallic acid")
)

## 3) Read feature table and taxonomy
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

## 4) Align samples and taxa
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

## 5) Filter Week 3 (3rd) and aggregate to Genus
ps_3rd <- subset_samples(ps, timepoint == "3rd")
ps_3rd <- prune_taxa(taxa_sums(ps_3rd) > 0, ps_3rd)

ps_genus <- tax_glom(ps_3rd, "Genus")
ps_filt  <- filter_taxa(ps_genus, function(x) sum(x > 0) >= 3, TRUE)
ps_rel   <- transform_sample_counts(ps_filt, function(x) x / sum(x))

## 6) Extract genera with mean relative abundance > 0.05% (0.0005) per group
get_taxa_list <- function(ps_obj, group_val) {
  samples_to_keep <- sample_data(ps_obj)$group == group_val
  ps_sub <- prune_samples(samples_to_keep, ps_obj)
  
  taxa_mean <- taxa_sums(ps_sub) / nsamples(ps_sub)
  present_taxa <- taxa_names(prune_taxa(taxa_mean > 0.0005, ps_sub))
  
  genus_names <- as.data.frame(tax_table(ps_sub)[present_taxa, ])$Genus
  unique(na.omit(genus_names))
}

control_list <- get_taxa_list(ps_rel, "control")
dss_list     <- get_taxa_list(ps_rel, "dss")
egcg_list    <- get_taxa_list(ps_rel, "egcg")
gallate_list <- get_taxa_list(ps_rel, "gallate")

## 7) Build UpSet input and plot
all_taxa <- unique(c(control_list, dss_list, egcg_list, gallate_list))

upset_input <- data.frame(
  Taxa    = all_taxa,
  Control = as.integer(all_taxa %in% control_list),
  DSS     = as.integer(all_taxa %in% dss_list),
  EGCG    = as.integer(all_taxa %in% egcg_list),
  Gallate = as.integer(all_taxa %in% gallate_list)
)

upset(
  upset_input,
  sets = c("Control", "DSS", "EGCG", "Gallate"),
  keep.order = TRUE,
  sets.bar.color = c("#3498DB", "#E74C3C", "#4DB6AC", "#9575CD"),
  main.bar.color = "gray30",
  matrix.color = "black",
  point.size = 3.5,
  line.size = 1,
  text.scale = c(1.5, 1.3, 1.2, 1.2, 1.5, 1.2),
  order.by = "freq",
  mainbar.y.label = "Intersection Size (Genus Count)",
  sets.x.label = "Total Genus per Group"
)

## 8) Subset comparisons
restored_6 <- setdiff(intersect(intersect(control_list, egcg_list), gallate_list), dss_list)
print(restored_6)

exclusive_EG_5 <- setdiff(intersect(egcg_list, gallate_list), union(control_list, dss_list))
print(exclusive_EG_5)