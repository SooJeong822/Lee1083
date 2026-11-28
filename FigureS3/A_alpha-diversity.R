## Figure S3A: Gut microbial alpha-diversity (Shannon index) across timepoints

## 0) Packages
library(tidyverse)
library(ggpubr)

## 1) Input files (place files in FigureS3A/ or update relative paths)
shannon_qza <- "shannon_vector.qza"
meta_file   <- "sample-metadata.tsv"

## 2) Extract Shannon alpha-diversity table from .qza archive
temp_dir <- tempfile("shannon_extract_")
unzip(shannon_qza, exdir = temp_dir)
shannon_file <- list.files(
  temp_dir,
  pattern = "alpha-diversity.tsv",
  recursive = TRUE,
  full.names = TRUE
)
shannon <- read_delim(shannon_file, delim = "\t", show_col_types = FALSE) %>%
  rename(SampleID = ...1)
unlink(temp_dir, recursive = TRUE)

metadata <- read_delim(meta_file, delim = "\t", comment = "#", show_col_types = FALSE) %>%
  rename(SampleID = `sample-id`)

plot_data <- left_join(metadata, shannon, by = "SampleID")

## 3) Clean group labels and factor ordering
plot_data <- plot_data %>%
  mutate(
    group_clean = case_when(
      group == "control" ~ "Control",
      group == "dss"     ~ "DSS",
      group == "egcg"    ~ "DSS+EGCG",
      group == "gallate" ~ "DSS+Gallicacid",
      TRUE               ~ as.character(group)
    ),
    group_clean = factor(
      group_clean,
      levels = c("Control", "DSS", "DSS+EGCG", "DSS+Gallicacid")
    ),
    timepoint = factor(timepoint, levels = c("1st", "2nd", "3rd"))
  )

custom_colors <- c(
  "Control"        = "#BABCBC",
  "DSS"            = "#F28B82",
  "DSS+EGCG"       = "#4DB6AC",
  "DSS+Gallicacid" = "#7986CB"
)

## 4) Plot A: Comparison across groups within each timepoint
p <- ggplot(plot_data, aes(x = group_clean, y = shannon_entropy, fill = group_clean)) +
  geom_violin(alpha = 0.2, color = NA, trim = FALSE) +
  geom_boxplot(width = 0.3, alpha = 0.8, outlier.shape = NA, color = "#444444", linewidth = 0.3) +
  geom_jitter(aes(color = group_clean), width = 0.15, size = 2.5, alpha = 0.8) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  stat_compare_means(
    comparisons = list(
      c("Control", "DSS"),
      c("DSS", "DSS+EGCG"),
      c("DSS", "DSS+Gallicacid"),
      c("DSS+EGCG", "DSS+Gallicacid")
    ),
    label = "p.signif",
    method = "wilcox.test",
    step.increase = 0.12,
    tip.length = 0.03
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 18),
    axis.text.x = element_text(color = "black", face = "bold", angle = 45, vjust = 1, hjust = 1),
    legend.position = "none"
  ) +
  labs(y = "Shannon Diversity Index", x = "")

print(p)

## 5) Plot B: Comparison across timepoints within each group
p2 <- ggplot(plot_data, aes(x = timepoint, y = shannon_entropy, fill = group_clean)) +
  geom_violin(alpha = 0.2, color = NA, trim = FALSE) +
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA, color = "#444444", linewidth = 0.3) +
  geom_jitter(aes(color = group_clean), width = 0.15, size = 2.5, alpha = 0.7) +
  facet_wrap(~group_clean, nrow = 1) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  stat_compare_means(
    comparisons = list(c("1st", "2nd"), c("2nd", "3rd")),
    label = "p.signif",
    method = "wilcox.test",
    step.increase = 0.1
  ) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_rect(fill = "white", color = "white"),
    strip.text = element_text(face = "bold", size = 16),
    axis.text.x = element_text(color = "black", face = "bold"),
    legend.position = "none"
  ) +
  labs(y = "Shannon Diversity Index", x = "Timepoint")

print(p2)