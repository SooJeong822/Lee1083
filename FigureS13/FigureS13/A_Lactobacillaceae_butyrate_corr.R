## Figure S13A: Positive Lactobacillaceae-butyrate-associated candidates
## Faceted correlation-profile plot

## 0) Packages
library(ggplot2)

## 1) Input file (place in FigureS13A/ or update relative path)
input_tsv <- "Spearman_Lactobacillaceae_all_pairs.tsv"

x <- read.delim(
  input_tsv,
  sep = "\t",
  check.names = FALSE,
  stringsAsFactors = FALSE
)

## 2) Define taxa and filter positive candidate associations
lacto_order <- c(
  "Lactiplantibacillus",
  "Lactobacillus",
  "Ligilactobacillus",
  "HT002"
)

butyrate_candidates <- c(
  "Anaerostipes",
  "Intestinimonas",
  "Oscillibacter",
  "Agathobaculum",
  "Anaerotruncus",
  "Ruminococcus",
  "Colidextribacter",
  "Acutalibacter",
  "Paludicola",
  "[Eubacterium]_siraeum_group",
  "Defluviitaleaceae_UCG-011",
  "Lachnospiraceae_NK4A136_group"
)

plot_dat <- subset(
  x,
  Lactobacillaceae_genus %in% lacto_order &
    Connected_genus %in% butyrate_candidates &
    Spearman_rho > 0 &
    P_value < 0.05 &
    FDR_BH_all_tests < 0.20
)

plot_dat$Lactobacillaceae_genus <- factor(
  plot_dat$Lactobacillaceae_genus,
  levels = lacto_order
)

## 3) Order taxa within each facet by rho (strongest at top)
plot_dat <- plot_dat[
  order(
    plot_dat$Lactobacillaceae_genus,
    -plot_dat$Spearman_rho
  ),
]

panel_levels <- unlist(
  lapply(lacto_order, function(one_lacto) {
    d <- plot_dat[
      plot_dat$Lactobacillaceae_genus == one_lacto,
      ,
      drop = FALSE
    ]
    d <- d[order(d$Spearman_rho, decreasing = TRUE), ]
    paste(
      as.character(d$Lactobacillaceae_genus),
      d$Connected_genus,
      sep = "___"
    )
  })
)

plot_dat$taxon_for_plot <- paste(
  plot_dat$Lactobacillaceae_genus,
  plot_dat$Connected_genus,
  sep = "___"
)

plot_dat$taxon_for_plot <- factor(
  plot_dat$taxon_for_plot,
  levels = rev(panel_levels)
)

## 4) Format statistical labels
format_q <- function(q) {
  ifelse(
    q < 0.001,
    "< 0.001",
    sprintf("= %.3f", q)
  )
}

plot_dat$stat_label <- paste0(
  "\u03c1 = ",
  sprintf("%.2f", plot_dat$Spearman_rho),
  "; q ",
  format_q(plot_dat$FDR_BH_all_tests)
)

## 5) Save filtered plot data
write.table(
  plot_dat,
  "FigS_positive_Lactobacillaceae_profile_data.tsv",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Number of displayed positive candidate pairs:", nrow(plot_dat), "\n")
print(
  plot_dat[
    ,
    c(
      "Lactobacillaceae_genus",
      "Connected_genus",
      "Spearman_rho",
      "P_value",
      "FDR_BH_all_tests"
    )
  ],
  row.names = FALSE
)

## 6) Plot
p <- ggplot(
  plot_dat,
  aes(
    x = Spearman_rho,
    y = taxon_for_plot
  )
) +
  geom_vline(
    xintercept = 0,
    colour = "#303030",
    linewidth = 0.65
  ) +
  geom_segment(
    aes(
      x = 0,
      xend = Spearman_rho,
      yend = taxon_for_plot
    ),
    colour = "#4D7EAA",
    linewidth = 0.9
  ) +
  geom_point(
    shape = 21,
    fill = "#4D7EAA",
    colour = "#243746",
    size = 5,
    stroke = 0.6
  ) +
  geom_text(
    aes(label = stat_label),
    nudge_x = 0.018,
    hjust = 0,
    size = 3.3,
    colour = "#303030"
  ) +
  facet_grid(
    Lactobacillaceae_genus ~ .,
    scales = "free_y",
    space = "free_y",
    switch = "y"
  ) +
  scale_y_discrete(
    labels = function(z) sub("^.*___", "", z)
  ) +
  scale_x_continuous(
    limits = c(0, 0.88),
    breaks = seq(0, 0.60, 0.10),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    title = "Positive Lactobacillaceae\u2013butyrate-associated co-abundance candidates",
    subtitle = paste0(
      "CLR-transformed Spearman correlations in post-treatment ",
      "DSS-background samples (n = 30)"
    ),
    x = "Spearman correlation coefficient (rho)",
    y = NULL,
    caption = paste0(
      "Only positive candidate associations are displayed ",
      "(rho > 0, nominal P < 0.05, and global BH-FDR < 0.20). ",
      "q denotes the BH-adjusted P value across all 180 tested pairs."
    )
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 16,
      hjust = 0.5
    ),
    plot.subtitle = element_text(
      size = 11.5,
      colour = "#5B5B5B",
      hjust = 0.5
    ),
    axis.text.y = element_text(
      face = "italic",
      size = 11
    ),
    axis.text.x = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    panel.grid.major.x = element_line(
      colour = "#E5E5E5",
      linewidth = 0.35
    ),
    panel.grid.major.y = element_line(
      colour = "#F0F0F0",
      linewidth = 0.30
    ),
    strip.background = element_rect(
      fill = "#E9EEF3",
      colour = "#6B7A89",
      linewidth = 0.45
    ),
    strip.text.y.left = element_text(
      face = "bold",
      angle = 0,
      size = 11
    ),
    strip.placement = "outside",
    plot.caption = element_text(
      size = 8.5,
      colour = "#5B5B5B",
      hjust = 0
    ),
    plot.margin = margin(12, 20, 12, 12)
  )

ggsave(
  "FigS_positive_Lactobacillaceae_butyrate_profile.pdf",
  p,
  width = 11,
  height = 9,
  units = "in",
  bg = "white"
)

ggsave(
  "FigS_positive_Lactobacillaceae_butyrate_profile.png",
  p,
  width = 11,
  height = 9,
  units = "in",
  dpi = 450,
  bg = "white"
)