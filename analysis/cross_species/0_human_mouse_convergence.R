# Cross-species comparison of cyst-lining epithelial states: mouse Visium HD vs human Xenium (Fig. 5d, 5f).
#
# Markers of each state relative to all other cells of its own atlas are compared after mapping mouse genes to
# one-to-one human orthologs (orthogene, g:Profiler):
#   Fig. 5d  PT-associated: mouse Cyst1 (Cyst_1) vs human CCN2+ CLE
#   Fig. 5f  CD-associated: mouse Cyst2 (Cyst_2) vs human LCN2+ CLE
# Genes with adjusted P < 0.05 and detected in > 5% of the state's cells in both species are joined. Genes with
# log2FC > 0 in both species are plotted; genes with log2FC > 0.5 in both are highlighted (shared_up).
#
# Inputs (data/cross_species/)
#   markers_visiumhd_mouse.csv  Seurat FindAllMarkers on the mouse Visium HD atlas, by cell_type
#   human_xenium_markers.csv    Seurat FindAllMarkers on the human Xenium atlas (50,000-cell sketch), by celltype_level1
# Outputs
#   result_data/Cyst1_CCN2_human_mouse.csv, result_data/Cyst2_LCN2_human_mouse.csv   plotted genes and fold changes
#   figures/Cyst1_Human_mouse.pdf (Fig. 5d), figures/Cyst2_Human_mouse.pdf (Fig. 5f)

library(dplyr)
library(ggplot2)
library(ggrepel)

## ---- Paths ----
data_dir <- "../../data/cross_species"
result_dir <- "result_data"
fig_dir <- "figures"
dir.create(result_dir, showWarnings = FALSE)
dir.create(fig_dir, showWarnings = FALSE)

markers_mouse <- read.csv(file.path(data_dir, "markers_visiumhd_mouse.csv")) %>% dplyr::filter(p_val_adj < 0.05)
markers_human <- read.csv(file.path(data_dir, "human_xenium_markers.csv")) %>% dplyr::filter(p_val_adj < 0.05)

## ---- Join mouse and human markers of one state on 1:1 orthologs ----
build_comparison <- function(mouse_state, human_state) {
  mouse <- markers_mouse %>% dplyr::filter(cluster == mouse_state)
  # orthologs are mapped before the detection filter, so 1:1 calls use all significant mouse markers
  orth <- orthogene::convert_orthologs(gene_df = mouse$gene, gene_input = "columns", gene_output = "columns",
                                       input_species = "mouse", output_species = "human",
                                       non121_strategy = "drop_both_species", method = "gprofiler")
  mouse <- mouse %>% inner_join(orth, by = c("gene" = "input_gene")) %>% dplyr::filter(pct.1 > 0.05)
  human <- markers_human %>% dplyr::filter(cluster == human_state, pct.1 > 0.05)
  inner_join(
    transmute(mouse, gene = ortholog_gene, mouse_gene = gene, lfc_mouse = avg_log2FC, padj_mouse = p_val_adj),
    transmute(human, gene, lfc_human = avg_log2FC, padj_human = p_val_adj),
    by = "gene"
  ) %>%
    dplyr::filter(lfc_mouse > 0, lfc_human > 0) %>%
    mutate(shared_up = lfc_mouse > 0.5 & lfc_human > 0.5)
}

## ---- Fold-change scatter ----
plot_comparison <- function(df, labels, up_color, other_color, other_alpha, max_overlaps) {
  ggplot(df, aes(x = lfc_mouse, y = lfc_human)) +
    geom_point(aes(color = shared_up, alpha = shared_up), size = 1) +
    scale_color_manual(values = c("TRUE" = up_color, "FALSE" = other_color)) +
    scale_alpha_manual(values = c("TRUE" = 0.9, "FALSE" = other_alpha)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey70") +
    geom_vline(xintercept = 0, linetype = 2, color = "grey70") +
    geom_text_repel(data = dplyr::filter(df, gene %in% labels), aes(label = gene), size = 2,
                    max.overlaps = max_overlaps, segment.size = 0.2, segment.color = "#7F7F7F", seed = 1) +
    theme_classic(base_size = 10) +
    theme(axis.line = element_line(color = "black", linewidth = 0.75),
          axis.text = element_text(color = "black", size = 10),
          axis.title = element_text(color = "black", size = 10),
          aspect.ratio = 1, legend.position = "none") +
    labs(x = "log2FC (PKD Mouse)", y = "log2FC (ADPKD Human)")
}

## ---- Fig. 5d: PT-associated, mouse Cyst1 vs human CCN2+ CLE ----
pt <- build_comparison("Cyst_1", "CCN2+ CLE")
write.csv(pt, file.path(result_dir, "Cyst1_CCN2_human_mouse.csv"), row.names = FALSE)
pt_labels <- pt %>% dplyr::filter(shared_up) %>% arrange(desc(lfc_mouse + lfc_human)) %>% head(25) %>% pull(gene)
ggsave(file.path(fig_dir, "Cyst1_Human_mouse.pdf"),
       plot_comparison(pt, pt_labels, "#393b79", "#D3D3D3", 0.25, 100), width = 3, height = 4)

## ---- Fig. 5f: CD-associated, mouse Cyst2 vs human LCN2+ CLE ----
cd <- build_comparison("Cyst_2", "LCN2+ CLE")
write.csv(cd, file.path(result_dir, "Cyst2_LCN2_human_mouse.csv"), row.names = FALSE)
cd_labels <- c("LCN2", "CLU", "GPRC5A", "LAMC2", "SAMD5", "AOC1", "RRAD", "TACSTD2", "WNT7B", "MUC1", "ELF3",
               "KRT19", "WFDC2", "KCNK1", "CLDN7", "ANXA3", "KRT18", "SCIN", "SRD5A1", "CDH3", "CXADR", "TNFRSF12A")
ggsave(file.path(fig_dir, "Cyst2_Human_mouse.pdf"),
       plot_comparison(cd, cd_labels, "#de9ed6", "#C0C0C0", 0.9, 150), width = 3, height = 4)
