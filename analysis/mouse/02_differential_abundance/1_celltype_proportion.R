# Cell type composition of each mouse Visium HD section, grouped by disease stage.


suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
  library(SeuratExtend)
})

## ---- Paths -----------------------------------------------------------------
data_dir <- "../../../data/mouse"
fig_dir  <- "figures"
dir.create(fig_dir, showWarnings = FALSE)

## ---- 1. Load the sketched cells --------------------------------------------
load(file.path(data_dir, "Integrated_11_filter.RData"))   # -> merged_seurat
sp <- merged_seurat
rm(merged_seurat)

DefaultAssay(sp) <- "sketch"
sp <- subset(sp, cells = rownames(sp@assays$sketch@cells))
DefaultAssay(sp) <- "RNA"
sp[["sketch"]] <- NULL
sp[["RNA"]] <- JoinLayers(sp[["RNA"]])

## ---- 2. Labels -------------------------------------------------------------
sp$disease_state <- factor(sp$disease_state, levels = c("cont", "P66", "P100", "P130"))

sp$celltype_new <- sp$cell_type
sp$celltype_new[sp$celltype_new == "Cyst_1"] <- "Cyst1"
sp$celltype_new[sp$celltype_new == "Cyst_2"] <- "Cyst2"
sp$celltype_new[sp$celltype_new == "Fib2"] <- "Fib"     # Fib and Fib2 are merged in this panel
sp$celltype_new <- factor(sp$celltype_new, levels = c(
  "Pod", "Glom-EC", "PCT", "PST", "InjPT",
  "Cyst1", "Cyst2", "DTL-ATL", "MTAL", "CTAL",
  "DCT", "DCT-CNT", "CNT", "CCD", "IMCD", "OMCD", "EC",
  "VSMC", "JGA", "Fib", "MP", "Plasma Cells", "Uro"))

## ---- 3. Fig. S3a -----------------------------------------------------------
filter <- dplyr::filter    # ClusterDistrPlot requires dplyr::filter over stats::filter
p <- ClusterDistrPlot(
  origin = sp$sample,
  cluster = sp$celltype_new,
  condition = sp$disease_state,
  ncol = 6
)
ggsave(file.path(fig_dir, "celltype_proportion.pdf"), plot = p, width = 8, height = 6, dpi = 300)
