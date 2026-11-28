## Figure S10B: Microbiome structural displacement (shift score) and PERMANOVA

## 0) Packages
library(tidyverse)
library(patchwork)
library(ggpubr)
library(vegan)

set.seed(2026)

## 1) Input files (place files in FigureS10B/ or update relative paths)
meta_file      <- "sample-metadata.tsv"
bray_dist_file <- file.path("exported_bray_curtis", "distance-matrix.tsv")
pcoa_qza       <- "bray_curtis_pcoa_results.qza"

## 2) Load metadata (After timepoint)
metadata <- read_delim(
  meta_file,
  delim = "\t",
  comment = "#",
  show_col_types = FALSE
) %>%
  rename(
    SampleID = `sample-id`,
    Group = group
  ) %>%
  filter(timepoint == "After") %>%
  mutate(
    SampleID = as.character(SampleID),
    MatchID = gsub("[^[:alnum:]]", "", SampleID),
    Group = factor(
      Group,
      levels = c(
        "Control",
        "DSS",
        "EGCG",
        "A3-16",
        "A3-16_KO",
        "EGCG_A3-16",
        "EGCG_A3-16_KO"
      )
    )
  )

## 3) Load Bray-Curtis distance matrix and align samples
bray_raw <- read_delim(
  bray_dist_file,
  delim = "\t",
  show_col_types = FALSE
)

colnames(bray_raw)[1] <- "SampleID"

bray_ids_original <- as.character(bray_raw$SampleID)
bray_ids_clean <- gsub("[^[:alnum:]]", "", bray_ids_original)

bray_mat <- bray_raw %>%
  select(-SampleID) %>%
  as.matrix()

storage.mode(bray_mat) <- "numeric"
rownames(bray_mat) <- bray_ids_clean
colnames(bray_mat) <- gsub("[^[:alnum:]]", "", colnames(bray_mat))

common_ids <- intersect(
  metadata$MatchID,
  intersect(rownames(bray_mat), colnames(bray_mat))
)

if (length(common_ids) == 0) {
  stop("Metadata와 Bray-Curtis distance matrix 사이에 일치하는 Sample ID가 없습니다.")
}

metadata_perm <- metadata %>%
  filter(MatchID %in% common_ids) %>%
  distinct(MatchID, .keep_all = TRUE) %>%
  arrange(match(MatchID, common_ids))

bray_mat <- bray_mat[
  metadata_perm$MatchID,
  metadata_perm$MatchID,
  drop = FALSE
]

bray_dist <- as.dist(bray_mat)

stopifnot(
  identical(
    attr(bray_dist, "Labels"),
    metadata_perm$MatchID
  )
)

## 4) Overall PERMANOVA and PERMDISP
set.seed(2026)
permanova_overall <- adonis2(
  bray_dist ~ Group,
  data = metadata_perm,
  permutations = 9999,
  by = "margin"
)
print(permanova_overall)

dispersion_model <- betadisper(
  bray_dist,
  group = metadata_perm$Group,
  type = "median",
  bias.adjust = TRUE
)

dispersion_anova <- anova(dispersion_model)

set.seed(2026)
dispersion_perm <- permutest(
  dispersion_model,
  permutations = 9999
)

print(dispersion_anova)
print(dispersion_perm)

## 5) Pairwise PERMANOVA and PERMDISP vs DSS
pairwise_permanova_vs_dss <- function(
    distance_matrix,
    metadata_df,
    reference_group = "DSS",
    permutations = 9999,
    seed = 2026) {
  
  target_groups <- setdiff(
    levels(droplevels(metadata_df$Group)),
    reference_group
  )
  
  results <- map_dfr(target_groups, function(target_group) {
    keep <- metadata_df$Group %in% c(reference_group, target_group)
    meta_sub <- metadata_df[keep, , drop = FALSE] %>%
      droplevels()
    
    sub_ids <- meta_sub$MatchID
    dist_sub <- as.dist(
      distance_matrix[sub_ids, sub_ids, drop = FALSE]
    )
    
    set.seed(seed)
    fit <- adonis2(
      dist_sub ~ Group,
      data = meta_sub,
      permutations = permutations
    )
    
    tibble(
      comparison = paste(reference_group, "vs", target_group),
      group_1 = reference_group,
      group_2 = target_group,
      n_group_1 = sum(meta_sub$Group == reference_group),
      n_group_2 = sum(meta_sub$Group == target_group),
      pseudo_F = fit$F[1],
      R2 = fit$R2[1],
      p_value = fit$`Pr(>F)`[1]
    )
  }) %>%
    mutate(
      p_adjusted = p.adjust(p_value, method = "BH"),
      significance = case_when(
        p_adjusted < 0.001 ~ "***",
        p_adjusted < 0.01  ~ "**",
        p_adjusted < 0.05  ~ "*",
        TRUE ~ "ns"
      )
    )
  
  return(results)
}

pairwise_permanova_results <- pairwise_permanova_vs_dss(
  distance_matrix = bray_mat,
  metadata_df = metadata_perm,
  reference_group = "DSS",
  permutations = 9999
)

pairwise_permdisp_vs_dss <- function(
    distance_matrix,
    metadata_df,
    reference_group = "DSS",
    permutations = 9999,
    seed = 2026) {
  
  target_groups <- setdiff(
    levels(droplevels(metadata_df$Group)),
    reference_group
  )
  
  results <- map_dfr(target_groups, function(target_group) {
    keep <- metadata_df$Group %in% c(reference_group, target_group)
    meta_sub <- metadata_df[keep, , drop = FALSE] %>%
      droplevels()
    
    sub_ids <- meta_sub$MatchID
    dist_sub <- as.dist(
      distance_matrix[sub_ids, sub_ids, drop = FALSE]
    )
    
    dispersion_sub <- betadisper(
      dist_sub,
      group = meta_sub$Group,
      type = "median",
      bias.adjust = TRUE
    )
    
    set.seed(seed)
    perm_result <- permutest(
      dispersion_sub,
      permutations = permutations
    )
    
    tibble(
      comparison = paste(reference_group, "vs", target_group),
      dispersion_F = perm_result$tab[1, "F"],
      dispersion_p = perm_result$tab[1, "Pr(>F)"]
    )
  }) %>%
    mutate(
      dispersion_p_adjusted = p.adjust(
        dispersion_p,
        method = "BH"
      )
    )
  
  return(results)
}

pairwise_permdisp_results <- pairwise_permdisp_vs_dss(
  distance_matrix = bray_mat,
  metadata_df = metadata_perm
)

beta_diversity_statistics <- pairwise_permanova_results %>%
  left_join(
    pairwise_permdisp_results,
    by = "comparison"
  )

print(beta_diversity_statistics)

## 6) Extract PCoA coordinates and group centroids
temp_dir <- tempfile("pcoa_s10b_")
unzip(pcoa_qza, exdir = temp_dir, overwrite = TRUE)

pcoa_file <- list.files(
  temp_dir,
  pattern = "ordination.txt",
  recursive = TRUE,
  full.names = TRUE
)

if (length(pcoa_file) != 1) {
  stop("ordination.txt 파일을 정확히 하나 찾지 못했습니다.")
}

raw_lines <- readLines(pcoa_file)
unlink(temp_dir, recursive = TRUE)

site_idx <- grep("^Site\\s+[0-9]+", raw_lines)[1]
if (is.na(site_idx)) {
  stop("ordination.txt에서 Site 항목을 찾지 못했습니다.")
}

num_samples <- as.numeric(
  strsplit(trimws(raw_lines[site_idx]), "\\s+")[[1]][2]
)

pcoa_raw <- read.table(
  pcoa_file,
  skip = site_idx,
  nrows = num_samples,
  header = FALSE,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

colnames(pcoa_raw)[1:3] <- c("SampleID", "PC1", "PC2")

pcoa_raw <- pcoa_raw %>%
  select(SampleID, PC1, PC2) %>%
  mutate(
    SampleID = as.character(SampleID),
    PC1 = as.numeric(PC1),
    PC2 = as.numeric(PC2),
    MatchID = gsub("[^[:alnum:]]", "", SampleID)
  )

pcoa_df <- metadata %>%
  inner_join(
    pcoa_raw %>% select(MatchID, PC1, PC2),
    by = "MatchID"
  ) %>%
  filter(
    timepoint == "After",
    !is.na(Group),
    !is.na(PC1),
    !is.na(PC2)
  )

centroids <- pcoa_df %>%
  group_by(Group) %>%
  summarise(
    X = mean(PC1, na.rm = TRUE),
    Y = mean(PC2, na.rm = TRUE),
    .groups = "drop"
  )

dss_c <- centroids %>% filter(Group == "DSS")
ctl_c <- centroids %>% filter(Group == "Control")

if (nrow(dss_c) != 1 || nrow(ctl_c) != 1) {
  stop("DSS 또는 Control 그룹 중심점을 찾지 못했습니다.")
}

format_permanova_p <- function(p) {
  dplyr::case_when(
    is.na(p)  ~ "PERMANOVA P_adj = NA",
    p < 0.001 ~ "PERMANOVA P_adj < 0.001",
    TRUE ~ paste0(
      "PERMANOVA P_adj = ",
      formatC(p, format = "f", digits = 3)
    )
  )
}

## 7) Palette and panel builder
custom_colors <- c(
  "Control"       = "#BABCBC",
  "DSS"           = "#F28B82",
  "EGCG"          = "#4DB6AC",
  "A3-16"         = "#DC9ACA",
  "A3-16_KO"      = "#F2DBEB",
  "EGCG_A3-16"    = "#71BBFF",
  "EGCG_A3-16_KO" = "#C6E3FF"
)

make_displacement_panel <- function(target_group, title_label) {
  plot_data <- pcoa_df %>%
    filter(Group %in% c("Control", "DSS", target_group))
  
  target_c <- centroids %>%
    filter(Group == target_group)
  
  if (nrow(target_c) != 1) {
    stop(paste0(target_group, " 그룹의 중심점을 찾지 못했습니다."))
  }
  
  centroid_displacement <- sqrt(
    (target_c$X - dss_c$X)^2 +
      (target_c$Y - dss_c$Y)^2
  )
  
  stat_row <- pairwise_permanova_results %>%
    filter(
      as.character(group_1) == "DSS",
      as.character(group_2) == target_group
    )
  
  if (nrow(stat_row) != 1) {
    stop(paste0("DSS vs ", target_group, " pairwise PERMANOVA 결과를 찾지 못했습니다."))
  }
  
  p_text <- format_permanova_p(stat_row$p_adjusted)
  r2_text <- paste0(
    "PERMANOVA R² = ",
    formatC(stat_row$R2, format = "f", digits = 3)
  )
  
  ggplot() +
    geom_point(
      data = pcoa_df,
      aes(x = PC1, y = PC2),
      color = "grey92",
      size = 1,
      alpha = 0.25
    ) +
    stat_ellipse(
      data = pcoa_df %>% filter(Group == "Control"),
      aes(x = PC1, y = PC2),
      color = custom_colors["Control"],
      linetype = "dotted",
      linewidth = 0.5
    ) +
    geom_point(
      data = plot_data,
      aes(x = PC1, y = PC2, color = Group),
      size = 2.2,
      alpha = 0.6
    ) +
    geom_segment(
      aes(
        x = dss_c$X,
        y = dss_c$Y,
        xend = target_c$X,
        yend = target_c$Y
      ),
      arrow = arrow(length = unit(0.20, "cm"), type = "open"),
      linewidth = 0.8,
      color = "#444444"
    ) +
    geom_point(
      aes(x = dss_c$X, y = dss_c$Y),
      color = custom_colors["DSS"],
      size = 3.2,
      shape = 18
    ) +
    geom_point(
      aes(x = target_c$X, y = target_c$Y),
      color = custom_colors[target_group],
      size = 3.2,
      shape = 21,
      fill = "white",
      stroke = 0.9
    ) +
    geom_point(
      aes(x = ctl_c$X, y = ctl_c$Y),
      color = "#777777",
      size = 3.2,
      shape = 4,
      stroke = 0.9
    ) +
    annotate(
      "text",
      x = min(pcoa_df$PC1, na.rm = TRUE),
      y = max(pcoa_df$PC2, na.rm = TRUE),
      label = paste0(
        "Centroid displacement = ",
        formatC(centroid_displacement, format = "f", digits = 3),
        "\n",
        r2_text,
        "\n",
        p_text
      ),
      hjust = 0,
      vjust = 1,
      size = 3.0
    ) +
    scale_color_manual(values = custom_colors, drop = FALSE) +
    labs(
      title = title_label,
      x = "PCoA1",
      y = "PCoA2"
    ) +
    coord_fixed(
      ratio = 1,
      xlim = range(pcoa_df$PC1, na.rm = TRUE),
      ylim = range(pcoa_df$PC2, na.rm = TRUE)
    ) +
    theme_classic() +
    theme(
      legend.position = "none",
      plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
      axis.title = element_text(size = 9),
      axis.text = element_text(size = 8)
    )
}

## 8) Generate panels and combine plot
p1 <- make_displacement_panel("EGCG", "EGCG Only")
p2 <- make_displacement_panel("A3-16", "Lp-WT Only")
p3 <- make_displacement_panel("A3-16_KO", "Lp-KO Only")
p4 <- make_displacement_panel("EGCG_A3-16", "EGCG + Lp-WT")
p5 <- make_displacement_panel("EGCG_A3-16_KO", "EGCG + Lp-KO")

overall_F <- permanova_overall$F[1]
overall_R2 <- permanova_overall$R2[1]
overall_p <- permanova_overall$`Pr(>F)`[1]

dispersion_F <- dispersion_perm$tab[1, "F"]
dispersion_p <- dispersion_perm$tab[1, "Pr(>F)"]

overall_p_text <- ifelse(
  overall_p < 0.001,
  "P < 0.001",
  paste0("P = ", formatC(overall_p, format = "f", digits = 3))
)

dispersion_p_text <- ifelse(
  dispersion_p < 0.001,
  "P < 0.001",
  paste0("P = ", formatC(dispersion_p, format = "f", digits = 3))
)

overall_label <- paste0(
  "Overall PERMANOVA: pseudo-F = ",
  formatC(overall_F, format = "f", digits = 2),
  ", R² = ",
  formatC(overall_R2, format = "f", digits = 3),
  ", ",
  overall_p_text,
  "; PERMDISP: F = ",
  formatC(dispersion_F, format = "f", digits = 2),
  ", ",
  dispersion_p_text
)

final_plot <- (
  p1 | p2 | p3
) / (
  p4 | p5 | plot_spacer()
) +
  plot_annotation(
    title = "Microbiome Structural Displacement from the DSS State",
    subtitle = overall_label,
    theme = theme(
      plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 9, hjust = 0.5)
    )
  )

print(final_plot)