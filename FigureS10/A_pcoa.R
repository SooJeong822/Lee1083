## Figure S10A: Bray-Curtis PCoA across timepoints (Before / After)

## 0) Packages
library(tidyverse)
library(ggpubr)
library(patchwork)

## 1) Input files (place files in FigureS10A/ or update relative paths)
pcoa_qza  <- "bray_curtis_pcoa_results.qza"
meta_file <- "sample-metadata.tsv"

## 2) Load metadata and map clean group labels
metadata <- read_delim(meta_file, delim = "\t", comment = "#", show_col_types = FALSE) %>%
  rename(SampleID = `sample-id`) %>%
  mutate(
    group_clean = case_when(
      group == "Control"      ~ "Control",
      group == "DSS"          ~ "DSS",
      group == "EGCG"         ~ "DSS+EGCG",
      group == "A3-16"        ~ "DSS+Lp",
      group == "A3-16_KO"     ~ "DSS+Lp-KO",
      group == "EGCG_A3-16"   ~ "DSS+EGCG+Lp",
      group == "EGCG_A3-16_KO" ~ "DSS+EGCG+Lp-KO",
      TRUE                    ~ as.character(group)
    )
  )

group_levels <- c(
  "Control", "DSS", "DSS+EGCG",
  "DSS+Lp", "DSS+Lp-KO",
  "DSS+EGCG+Lp", "DSS+EGCG+Lp-KO"
)

metadata$group_clean <- factor(metadata$group_clean, levels = group_levels)
metadata$timepoint   <- factor(metadata$timepoint, levels = c("Before", "After"))

custom_colors <- c(
  "Control"        = "#BABCBC",
  "DSS"            = "#F28B82",
  "DSS+EGCG"       = "#4DB6AC",
  "DSS+Lp"         = "#DC9ACA",
  "DSS+Lp-KO"      = "#F2DBEB",
  "DSS+EGCG+Lp"    = "#71BBFF",
  "DSS+EGCG+Lp-KO" = "#C6E3FF"
)

my_comparisons <- list(
  c("DSS", "DSS+EGCG"),
  c("DSS", "DSS+Lp"),
  c("DSS+Lp", "DSS+Lp-KO"),
  c("DSS+EGCG+Lp", "DSS+EGCG+Lp-KO")
)

## 3) Extract PCoA coordinates and variance explained from .qza archive
temp_dir <- tempfile("pcoa_s10_")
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

plot_pcoa <- left_join(pcoa_raw, metadata, by = "SampleID")

## 4) Plot function for each timepoint with marginal boxplots
create_pcoa_plot <- function(df, title_name) {
  p_main <- ggplot(df, aes(x = PC1, y = PC2, color = group_clean, fill = group_clean)) +
    stat_ellipse(geom = "polygon", alpha = 0.1, linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 4, alpha = 0.8, stroke = 0.6, color = "white", shape = 21) +
    scale_fill_manual(values = custom_colors) +
    scale_color_manual(values = custom_colors) +
    labs(
      x = paste0("PC1 (", pc1_var, "%)"),
      y = paste0("PC2 (", pc2_var, "%)")
    ) +
    theme_bw() +
    theme(panel.grid = element_blank(), legend.position = "none", aspect.ratio = 1)
  
  p_top <- ggplot(df, aes(x = group_clean, y = PC1, fill = group_clean)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    stat_compare_means(
      comparisons = my_comparisons,
      label = "p.signif",
      method = "wilcox.test"
    ) +
    scale_fill_manual(values = custom_colors) +
    coord_flip() +
    theme_void() +
    theme(legend.position = "none")
  
  p_right <- ggplot(df, aes(x = group_clean, y = PC2, fill = group_clean)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA) +
    stat_compare_means(
      comparisons = my_comparisons,
      label = "p.signif",
      method = "wilcox.test"
    ) +
    scale_fill_manual(values = custom_colors) +
    theme_void() +
    theme(legend.position = "none")
  
  final_plot <- (p_top + plot_spacer() + plot_layout(widths = c(1, 0.2))) /
    (p_main + p_right + plot_layout(widths = c(1, 0.2))) +
    plot_layout(heights = c(0.2, 1)) +
    plot_annotation(
      title = paste("Timepoint:", title_name),
      theme = theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))
    )
  
  return(final_plot)
}

## 5) Generate plots for Before and After timepoints
p_before <- create_pcoa_plot(plot_pcoa %>% filter(timepoint == "Before"), "Before")
p_after  <- create_pcoa_plot(plot_pcoa %>% filter(timepoint == "After"), "After")

print(p_before)
print(p_after)