## Figure S10C: Pearson correlation between microbiome shift score and cecal butyrate

## 0) Packages
library(qiime2R)
library(tidyverse)
library(ggpubr)

## 1) Input files (place files in FigureS10C/ or update relative paths)
meta_file <- "sample-metadata.tsv"
pcoa_qza  <- "bray_curtis_pcoa_results.qza"
pheno_csv <- "phenotype.csv"

## 2) Load metadata, PCoA vectors, and butyrate phenotype data
metadata <- read.delim(
  meta_file,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
) %>%
  filter(`sample-id` != "#q2:types") %>%
  rename(SampleID = `sample-id`)

pcoa  <- read_qza(pcoa_qza)
pheno <- read.csv(pheno_csv, stringsAsFactors = FALSE)

group_levels <- c(
  "Control",
  "DSS",
  "EGCG",
  "A3-16",
  "A3-16_KO",
  "EGCG_A3-16",
  "EGCG_A3-16_KO"
)

custom_colors <- c(
  "Control"       = "#BABCBC",
  "DSS"           = "#F28B82",
  "EGCG"          = "#4DB6AC",
  "A3-16"         = "#DC9ACA",
  "A3-16_KO"      = "#F2DBEB",
  "EGCG_A3-16"    = "#71BBFF",
  "EGCG_A3-16_KO" = "#C6E3FF"
)

## 3) Merge datasets and filter to 'After' timepoint
pcoa_coords <- pcoa$data$Vectors %>%
  select(SampleID, PC1, PC2) %>%
  mutate(
    PC1 = as.numeric(PC1),
    PC2 = as.numeric(PC2)
  ) %>%
  inner_join(metadata, by = "SampleID") %>%
  inner_join(pheno, by = "SampleID") %>%
  filter(timepoint == "After") %>%
  mutate(
    butyrate = as.numeric(butyrate),
    group = factor(group, levels = group_levels)
  )

## 4) Calculate shift score (DSS mean = 0, oriented toward Control mean)
dss_mean  <- mean(pcoa_coords$PC1[pcoa_coords$group == "DSS"], na.rm = TRUE)
ctrl_mean <- mean(pcoa_coords$PC1[pcoa_coords$group == "Control"], na.rm = TRUE)
direction <- if (ctrl_mean > dss_mean) 1 else -1

pcoa_coords <- pcoa_coords %>%
  mutate(shift_score = (PC1 - dss_mean) * direction)

## 5) Pearson correlation and regression plot
p_reg <- ggplot(pcoa_coords, aes(x = shift_score, y = butyrate)) +
  geom_smooth(method = "lm", color = "black", fill = "grey90", alpha = 0.4) +
  geom_point(aes(color = group), size = 3, alpha = 0.8) +
  stat_cor(
    method = "pearson",
    label.x.npc = "left",
    label.y.npc = "top",
    size = 5
  ) +
  scale_color_manual(values = custom_colors, drop = FALSE) +
  theme_bw() +
  labs(
    title = "Microbiome Community Restoration vs. Butyrate",
    x = "Microbiome Shift",
    y = "Butyrate (mM)"
  )

print(p_reg)