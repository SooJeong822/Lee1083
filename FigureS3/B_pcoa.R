## Figure S3B: Longitudinal Bray-Curtis PCoA across timepoints

## 0) Packages
library(tidyverse)
library(ggpubr)
library(patchwork)

## 1) Input files (place files in FigureS3B/ or update relative paths)
pcoa_qza  <- "bray_curtis_pcoa_results.qza"
meta_file <- "sample-metadata.tsv"

## 2) Load metadata
metadata <- read_delim(meta_file, delim = "\t", comment = "#", show_col_types = FALSE) %>%
  rename(SampleID = `sample-id`)

## 3) Extract ordination coordinates and variance explained from .qza archive
temp_dir <- tempfile("pcoa_extract_")
unzip(pcoa_qza, exdir = temp_dir)
pcoa_file <- list.files(
  temp_dir,
  pattern = "ordination.txt",
  recursive = TRUE,
  full.names = TRUE
)
lines <- read_lines(pcoa_file)
unlink(temp_dir, recursive = TRUE)

pcoa_list <- list()
for (id in metadata$SampleID) {
  target_line <- lines[grep(paste0("^", id, "\\b"), lines)]
  if (length(target_line) > 0) {
    parts <- unlist(strsplit(target_line, "\\s+"))
    pcoa_list[[id]] <- tibble(
      SampleID = parts[1],
      PC1 = as.numeric(parts[2]),
      PC2 = as.numeric(parts[3])
    )
  }
}
pcoa_raw <- bind_rows(pcoa_list)

var_line <- lines[grep("^Eigvals", lines) + 1]
var_values <- as.numeric(unlist(strsplit(var_line, "\\s+")))
var_values <- var_values[!is.na(var_values)]
pc1_var <- round((var_values[1] / sum(var_values)) * 100, 1)
pc2_var <- round((var_values[2] / sum(var_values)) * 100, 1)

## 4) Merge metadata and set factor levels / palette
plot_pcoa <- left_join(pcoa_raw, metadata, by = "SampleID") %>%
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

my_comparisons <- list(
  c("Control", "DSS"),
  c("DSS", "DSS+EGCG"),
  c("DSS", "DSS+Gallicacid")
)

## 5) Faceted PCoA across timepoints
p_beta <- ggplot(plot_pcoa, aes(x = PC1, y = PC2, color = group_clean, fill = group_clean)) +
  stat_ellipse(geom = "polygon", alpha = 0.1, linetype = "dashed", linewidth = 0.5) +
  geom_point(size = 4, alpha = 0.8, stroke = 0.5, color = "white", shape = 21) +
  facet_wrap(~timepoint, nrow = 1) +
  scale_fill_manual(values = custom_colors) +
  scale_color_manual(values = custom_colors) +
  theme_bw(base_size = 15) +
  theme(
    panel.grid = element_blank(),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 18),
    legend.position = "bottom",
    legend.title = element_blank()
  ) +
  labs(
    x = paste0("PC1 (", pc1_var, "%)"),
    y = paste0("PC2 (", pc2_var, "%)")
  )

print(p_beta)

## 6) Timepoint-specific PCoA with marginal boxplots
plot_timepoint_pcoa <- function(data, tp_name, colors, comparisons, pc1_v, pc2_v) {
  df <- data %>% filter(timepoint == tp_name)
  
  p_main <- ggplot(df, aes(x = PC1, y = PC2, color = group_clean, fill = group_clean)) +
    stat_ellipse(geom = "polygon", alpha = 0.1, linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 4, alpha = 0.8, stroke = 0.6, color = "white", shape = 21) +
    scale_fill_manual(values = colors) +
    scale_color_manual(values = colors) +
    labs(
      x = paste0("PC1 (", pc1_v, "%)"),
      y = paste0("PC2 (", pc2_v, "%)")
    ) +
    theme_bw() +
    theme(panel.grid = element_blank(), legend.position = "none", aspect.ratio = 1)
  
  p_top <- ggplot(df, aes(x = group_clean, y = PC1, fill = group_clean)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    stat_compare_means(comparisons = comparisons, label = "p.signif", method = "wilcox.test") +
    scale_fill_manual(values = colors) +
    coord_flip() +
    theme_void() +
    theme(legend.position = "none")
  
  p_right <- ggplot(df, aes(x = group_clean, y = PC2, fill = group_clean)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    stat_compare_means(comparisons = comparisons, label = "p.signif", method = "wilcox.test") +
    scale_fill_manual(values = colors) +
    theme_void() +
    theme(legend.position = "none")
  
  final <- (p_top + plot_spacer() + plot_layout(widths = c(1, 0.2))) /
    (p_main + p_right + plot_layout(widths = c(1, 0.2))) +
    plot_layout(heights = c(0.2, 1)) +
    plot_annotation(
      title = paste("Timepoint:", tp_name),
      theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
    )
  
  return(final)
}

final_1st <- plot_timepoint_pcoa(plot_pcoa, "1st", custom_colors, my_comparisons, pc1_var, pc2_var)
final_2nd <- plot_timepoint_pcoa(plot_pcoa, "2nd", custom_colors, my_comparisons, pc1_var, pc2_var)
final_3rd <- plot_timepoint_pcoa(plot_pcoa, "3rd", custom_colors, my_comparisons, pc1_var, pc2_var)

print(final_1st)
print(final_2nd)
print(final_3rd)