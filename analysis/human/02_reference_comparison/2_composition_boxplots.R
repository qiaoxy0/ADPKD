# Per-sample cell-type proportions in ADPKD vs control kidneys (Xenium Prime), Wilcoxon test.


suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(ggpubr)
})

## ---- Paths ----
data_dir <- "result_data"
fig_dir  <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

plot_cell_composition <- function(
    sample_comp,
    cell_type,
    group_col = "Condition",
    sample_col = "sample_id",
    celltype_col = "integrated_annotation",
    prop_col = "proportion",
    group_order = c("Control", "ADPKD"),
    test = "wilcox.test",
    colors = c("Control" = "#4C78A8",
               "ADPKD" = "#E45756"),
    font_size = 14
) {

  # Sample-level data
  sample_info <- sample_comp %>%
    distinct(
      sample_id = .data[[sample_col]],
      Condition = .data[[group_col]]
    )

  df <- sample_comp %>%
    filter(.data[[celltype_col]] == cell_type) %>%
    transmute(
      sample_id = .data[[sample_col]],
      proportion = .data[[prop_col]]
    )

  # Retain samples with 0 cells of this cell type
  df <- sample_info %>%
    left_join(df, by = "sample_id") %>%
    mutate(
      proportion = replace_na(proportion, 0),
      percent = proportion * 100,
      Condition = factor(Condition, levels = group_order)
    )

  # Y-axis / annotation position
  data_max <- max(df$percent, na.rm = TRUE)
  if (data_max == 0) data_max <- 1   # avoid problems when proportions are all ~0

  label_y <- data_max * 1.15
  y_max   <- data_max * 1.35
  y_min   <- -data_max * 0.1

  if (!test %in% c("wilcox.test", "t.test")) stop("test must be 'wilcox.test' or 't.test'")

  p <- ggplot(df, aes(x = Condition, y = percent, color = Condition)) +
    geom_boxplot(width = 0.42, outlier.shape = NA, fill = NA, linewidth = 0.7) +
    geom_jitter(width = 0.08, height = 0, size = 3, alpha = 0.9) +
    scale_color_manual(values = colors) +
    scale_y_continuous(limits = c(y_min, y_max), expand = expansion(mult = c(0, 0))) +
    labs(x = NULL, y = paste0(cell_type, " (%)")) +
    ggpubr::stat_compare_means(
      comparisons = list(group_order),
      method = test,
      label = "p.format",
      label.y = label_y,
      tip.length = 0.015,
      bracket.size = 0.6,
      size = font_size / 3
    ) +
    theme_classic(base_size = font_size) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(color = "black", size = font_size),
      axis.text.y = element_text(color = "black", size = font_size),
      axis.title.y = element_text(color = "black", size = font_size, margin = margin(r = 8)),
      axis.line = element_line(color = "black", linewidth = 0.6),
      axis.ticks = element_line(color = "black", linewidth = 0.6),
      plot.margin = margin(t = 8, r = 8, b = 6, l = 6)
    )

  return(p)
}

## ---- 2. Fig. 3e: one box plot per cell type ----
sample_comp <- read.csv(file.path(data_dir, "composition_ADPKD_control.csv"))

for (ct in unique(sample_comp$integrated_annotation)) {
  p1 <- plot_cell_composition(sample_comp, cell_type = ct)
  ggsave(file.path(fig_dir, paste0("celltype_box_", ct, ".pdf")),
         plot = p1, width = 2.5, height = 2.5, dpi = 300)
}
