############
#THIS RSCRIPT performs analysis and generates figures related to 
#immune repertoire and gene expression analysis

############################################
#Define project metadata, including
#directories, cutoffs, populations, color schemes

# 2. Load libraries
library(tidyverse)
library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(Seurat)
library(future)
library(readxl)
library(rstatix)
library(ggpubr)
library(circlize)
library(tibble)
library(purrr)
library(ggrepel)
library(forcats)
library(glmmTMB)
library(emmeans)
library(scales)
library(lme4)
library(lmerTest)
library(vegan)
library(data.table)

#install.packages('devtools')
#devtools::install_github('immunogenomics/presto')
library(presto)

# if (!requireNamespace("BiocManager", quietly=TRUE))
#   install.packages("BiocManager")
# BiocManager::install("ComplexHeatmap")
library(ComplexHeatmap)

# ── Trajectory analysis ───────────────────────────────────────────────
# install.packages("BiocManager")
# #BiocManager::install(c("slingshot", "tradeSeq", "sparseMatrixStats"))
# # Step 1 — install the missing dependency
# #BiocManager::install("DelayedMatrixStats")
# # Install all missing dependencies in one go
# BiocManager::install(c("BiocNeighbors",
#   "BiocParallel", 
#   "BiocSingular",
#   "DelayedMatrixStats",
#   "DelayedArray",
#   "SingleCellExperiment",
#   "TrajectoryUtils",
#   "slingshot"), force = TRUE)
# 
# BiocManager::install(c("tradeSeq",          # was missing
#   "sparseMatrixStats"), force = TRUE)  # was missing

library(slingshot)
library(tradeSeq)
library(Matrix)
library(sparseMatrixStats)
library(RColorBrewer)
library(viridis)
library(DelayedMatrixStats)
library(BiocNeighbors)
library(BiocParallel)
library(SingleCellExperiment)  # was missing from library calls
library(BiocSingular)          # was missing from library calls

# Venn diagrams
# if (!requireNamespace("BiocManager")) install.packages("BiocManager")
# BiocManager::install("VennDetail")

library(VennDetail)

#Pathway analysis
library(msigdbr)
library(fgsea)
library(stringr)

#Define the directories
project_name <- "your_project_id"
project_name_alt <- "your_project_id_alt_names"

# 1. First, define all the paths
main_path <- "local_path"
dir.in <- paste0(main_path, "Seurat/", project_name, "_analysis", sep = "")
graphs.dir.in <- paste0(dir.in, "/graphs", sep = "")
DEG.graphs.in <- paste0(dir.in, "/DEG_analysis", sep = "")
dir.out <- paste0(dir.in, "/", sep = "")
graphs.dir.out <- paste0(graphs.dir.in, "/", sep = "")
DEG.graphs.out <- paste0(DEG.graphs.in, "/", sep = "")
session.dir.out <- paste0(dir.in, "/", "Session/", sep = "")
rnk.dir.out <- paste0(DEG.graphs.in, "/", "rnk/", sep = "")

id_heatmaps.dir.out <- paste0(graphs.dir.out, "sortpop_identity_heatmaps_new/", sep = "")
id_filtered.csv.dir.out <- paste0(graphs.dir.out, "sortpop_identity_heatmaps_new/filtered_csv/", sep = "")
id_unfiltered.csv.dir.out <- paste0(graphs.dir.out, "sortpop_identity_heatmaps_new/unfiltered_csv/", sep = "")

# 3. Define the directories list
directories <- c(dir.in, dir.out, graphs.dir.out, DEG.graphs.out, rnk.dir.out,
                 id_heatmaps.dir.out, id_filtered.csv.dir.out, 
                 id_unfiltered.csv.dir.out, session.dir.out)

# 4. Define the function
check_create_dir <- function(the_dir) {
  if (!dir.exists(the_dir)) {
    dir.create(the_dir, recursive = TRUE) }
}

# 5. NOW run this
lapply(directories, FUN = check_create_dir)

# 6. Check if writable
file.access(dir.out, mode = 2)

file.list <- list.files(dir.in, pattern = "^4_.*_integrated.rds$",
                        full.names = TRUE)

#Adjust cluster level order based on Marker DotPlot
#to group memory B cells together, etc.
cluster.levels <- c(2, 5, 13, 17, 0, 1, 3, 8, 16, 4, 7, 10, 6, 11, 14, 9, 12, 15)

#match clusters with subset identities
pb.idents <- c("11", "14")
mem.classic.idents <- c("0", "1", "3", "8", "16")
atyp4.idents <- c("4")
atyp7.idents <- c("7")
atyp10.idents <- c("10")
dn2.idents <- c("6")
act.idents <- c("17")
naive.idents <- c("5", "13")
transitional.idents <- c("2")
non.b.idents <- c("9", "12", "15")
my_log2FC <- 0.585
my_pvaladj <- 0.05
max.shm <- 15

sample.name.levels <- c("P5", "P6", "P8", "P9", "Multiplet", "Undetermined")
good.sample.name.levels <- c("P5", "P6", "P8", "P9")

disease.colors <- c("#FC717F", "#00BFC4", "#00ABFD", "#BF80FF")
disease.levels <- c("Stage1", "Stage2", "Multiplet", "Undetermined")
color.disease.df <- data.frame(levels = disease.levels, 
                               colors = disease.colors)
#24
donor.colors <- c("#F8766D", "#ED8141", "#E08B00", "#CF9400", "#BB9D00",
                  "#A3A500", "#85AD00", "#5BB300", "#00B81F", "#00BC59",
                  "#00BF7D", "#00C19C", "#00C0B8", "#00BDD0", "#00B8E5",
                  "#00B0F6", "#00A5FF", "#7997FF", "#AC88FF","#CF78FF",
                  "#E76BF3", "#FC61D5", "#FF65AE", "#FC717F")

#8
lane.colors <- c("#FC61D5", "#F8766D","#ED8141", "#BB9D00", "#00BA42",  
                 "#00BBDB", "#529EFF", "#BF80FF")

#collapsed B cell cluster (subset) levels
subset.levels <- c("trans","naive", "act", "dn2",
                   "atyp4", "atyp7", "atyp10", "mem_classic", "pb")

#subset colors
subset.colors <- c("#FC61D5", "#ED8141", "#BB9D00", "#00BA42",  
                   "#00BBDB", "#529EFF", "#BF80FF", "#FC717F", "#00A5FF")

color.subset.df <- data.frame(levels = subset.levels, 
                              colors = subset.colors)

#VH isotypes
#Need to comment out any isotypes (e.g., IgE) and related colors
#not found in the dataset
vh.isotype.levels <- c("IGHM", "IGHD",
                       "IGHE", "IGHA1", "IGHA2",  
                       "IGHG1","IGHG2","IGHG3", "IGHG4",  
                       "allelic_includer", "")

vh.isotype.colors <- c("#FC61D5", "#FC717F", 
                       "#D89000", "#00BA42", "#00C1AA",
                       "#00B4EF", "#529EFF", "#9590FF", "#BF80FF", 
                       "grey", "white")

color.vh.isotype.df <- data.frame(levels = vh.isotype.levels, 
                                  colors = vh.isotype.colors)
rm(vh.isotype.levels, vh.isotype.colors)

#VL isotypes and colors
vl.isotype.levels <- c("IGKC", 
                       "IGLC7", "IGLC3", "IGLC2", "IGLC1", 
                       "allelic_includer")

vl.isotype.colors <- c("#FC61D5", 
                       "#BF80FF","#529EFF", "#00B4EF", "#D89000",
                       "grey")

color.vl.isotype.df <- data.frame(levels = vl.isotype.levels, 
                                  colors = vl.isotype.colors)
rm(vl.isotype.colors, vl.isotype.levels)

#Make x/y coordinates the same for all plots.
#Edit this if/when clustering is repeated to ensure
#you're not cutting off any data.
y_breaks.init <- seq(-15, 10, 5)
x_breaks.init <- seq(-10, 15, 5)
y_axis_lim.init <- c(-15, 12)
x_axis_lim.init <- c(-11, 15)

y_breaks <- seq(-15, 10, 5)
x_breaks <- seq(-5, 7.5, 2.5)
y_axis_lim <- c(-16, 11)
x_axis_lim <- c(-6, 8)

pretty_plots <- function(x){
  x + scale_y_continuous(breaks=y_breaks) +
    scale_x_continuous(breaks=x_breaks) +
    coord_cartesian(ylim = y_axis_lim, 
                    xlim = x_axis_lim) + 
    labs(title = plot.title)
}

pretty_plots_init <- function(x){
  x + scale_y_continuous(breaks=y_breaks.init) +
    scale_x_continuous(breaks=x_breaks.init) +
    coord_cartesian(ylim = y_axis_lim.init, 
                    xlim = x_axis_lim.init) +
    labs(title = plot.title)
}

#this will set consistent limits for heatscale across all plots
#note this will color any points exceeding the upper limit
#as dark grey, so make sure you set this to max for all plots
#you wish to compare.
pretty_plots_shm <- function(x){
  x + scale_y_continuous(breaks=y_breaks) +
    scale_x_continuous(breaks=x_breaks) +
    coord_cartesian(ylim = y_axis_lim, 
                    xlim = x_axis_lim) +
    scale_color_gradientn(colours = c("lightgrey", "blue")) +
    labs(title = plot.title)
  
}

#set theme for violin plots to easily change font size, etc.
violin.theme <- theme(axis.text.y = element_text(size = 20, color = "black"))

## Save custom theme as a function ##
theme_custom <- function() {
  #theme_bw() + # note ggplot2 theme is used as a basis
  theme(panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        legend.key = element_blank(),
        axis.title = element_blank(),
        axis.text = element_text(size = 14),
        axis.line = element_line(colour = "black",
                                 linewidth = 0.5))
}


#pvaladj cutoff and number of genes to include in plots/analysis
pvaladj <- 0.05
pvaladj.cutoff <- 0.05
n.DEG <- 40

#define min pct cutoff so we don't look at genes expressed in less than X% of cells
pct.cutoff <- 0.3

#1.2 FC = log2(0.263); 1.5 FC = log2(0.585)
Log2FC.cutoff <- 0.585
###########################################

#best to set this to use up 70-80% of the available memory (RAM)
#on your computer. So we'll use 100* 1e9 for a 128GB RAM workstation
options(future.globals.maxSize = 100 * 1e9, overwrite = TRUE)

# Check what files actually exist in that directory
list.files(dir.in, pattern = ".rds$", full.names = TRUE)

#decide which RDS file you want to read in here and revise accordingly
seurat.obj <- readRDS(paste0(dir.in, "/4_", project_name, "_integrated.rds"))

#delete some metadata columns that we don't need
seurat.obj@meta.data[["SampleTag"]] <- NULL
seurat.obj@meta.data[["SampleTag01_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag02_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag03_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag04_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag05_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag06_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag07_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag08_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag09_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag10_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag11_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["SampleTag12_hs_Read_Count"]] <- NULL
seurat.obj@meta.data[["High_Quality_Cell_TCR_BCR"]] <- NULL
seurat.obj@meta.data[["integrated_snn_res.0.5"]] <- NULL
seurat.obj@meta.data[["nFeature_HTO"]] <- NULL

#ditch the BCR data since we're using the data from IMGT High VQUEST 
#and Changeo instead
seurat.obj@meta.data[["BCR_Heavy_V_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_D_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_J_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_C_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Light_V_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Light_J_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Light_C_gene_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_CDR3_Translation_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Light_CDR3_Translation_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Paired_Chains"]] <- NULL

gc()

seurat.obj <- RenameAssays(seurat.obj, HTO = "ADT")

#rename some metadata columns so they match with downstream data viz code
seurat.obj@meta.data <- seurat.obj@meta.data %>%
  rename(disease = Disease_Stage,
         donor = DonorID,
         VH.geneID = Vh.geneID,
         VL.geneID = Vkl.geneID,
         JH.geneID = Jh.geneID,
         JL.geneID = Jkl.geneID,
         isotype.IgH = IgH_c_call,
         isotype.IgL = IgKL_c_call)

shm.df <- data.frame(row.names = colnames(seurat.obj@assays[["RNA"]]),
                     pct.id.VH = seurat.obj@meta.data[["vh_region_identity"]],
                     pct.id.VL = seurat.obj@meta.data[["vlk_region_identity"]],
                     pct.id.JH = seurat.obj@meta.data[["jh_region_identity"]],
                     pct.id.JL = seurat.obj@meta.data[["jlk_region_identity"]])

# Replace "allelic_includer" with NA in all columns of the shm.df dataframe
shm.df[] <- lapply(shm.df, function(x) {
  x[x == "allelic_includer"] <- NA
  return(x)
})

shm.df <- shm.df %>%
  mutate(shm.VH = 100-as.numeric(pct.id.VH),
         shm.VL = 100-as.numeric(pct.id.VL),
         shm.JH = 100-as.numeric(pct.id.JH),
         shm.JL = 100-as.numeric(pct.id.JL))

shm.df$pct.id.VH <- NULL
shm.df$pct.id.VL <- NULL
shm.df$pct.id.JH <- NULL
shm.df$pct.id.JL <- NULL

seurat.obj <- AddMetaData(seurat.obj, shm.df)

seurat.obj@meta.data[["vh_region_identity"]] <- NULL
seurat.obj@meta.data[["vlk_region_identity"]] <- NULL
seurat.obj@meta.data[["jh_region_identity"]] <- NULL
seurat.obj@meta.data[["jlk_region_identity"]] <- NULL

#generate donor_clonotype metadata
metadata.df <- data.frame(row.names = colnames(seurat.obj@assays[["RNA"]]),
                          donor = seurat.obj@meta.data[["donor"]],
                          clonotype_id = seurat.obj@meta.data[["clonotype_id"]])

metadata.df <- metadata.df %>%
  mutate(donor.clonotype = paste0(donor, "-", clonotype_id, sep = ""))

metadata.df$donor <- NULL
metadata.df$clonotype_id <- NULL

seurat.obj <- AddMetaData(seurat.obj, metadata.df)

rm(shm.df, metadata.df)
gc()

Layers(seurat.obj[["RNA"]])
#it requires you to join layers prior to any DEG analysis         
#seurat.obj <- JoinLayers(seurat.obj, assay = "RNA")      #this is commented out because Layers(seurat.obj[["RNA"]]) gives the normal "Counts", "data" and "scale.data" 

#repeat RNA and ADT normalization and scaling. Will overwrite if
#previous normalized/scaled data are present
seurat.obj <- seurat.obj %>%
  NormalizeData(assay = "RNA") %>%
  ScaleData(assay = "RNA")

gc()

#it doesn't scale all of the data unless you do the following:
seurat.obj <- ScaleData(seurat.obj, features = rownames(seurat.obj),
                        assay = "RNA")

# Replace "Stage 1 T1D" with "Stage 1" in the disease metadata, as this got coded
# differently for the two different BD experiments
seurat.obj@meta.data[seurat.obj@meta.data[["disease"]] == "Stage 1 T1D", "disease"] <- "Stage1"
seurat.obj@meta.data[seurat.obj@meta.data[["disease"]] == "Stage 2 T1D", "disease"] <- "Stage2"
seurat.obj@meta.data[seurat.obj@meta.data[["disease"]] == "Stage 1", "disease"] <- "Stage1"
seurat.obj@meta.data[seurat.obj@meta.data[["disease"]] == "Stage 2", "disease"] <- "Stage2"

#Build dataframe with relevant data

cluster_stats_df <- data.frame(seurat_clusters = as.factor(seurat.obj@meta.data[["seurat_clusters"]]),
                               SortPop = as.factor(seurat.obj@meta.data[["SortPop"]]),
                               disease = as.factor(seurat.obj@meta.data[["disease"]]),
                               percent_mt = as.factor(seurat.obj@meta.data[["percent_mt"]]),
                               nCount_RNA = as.factor(seurat.obj@meta.data[["nCount_RNA"]]),
                               orig.ident = as.factor(seurat.obj@meta.data[["orig.ident"]]),
                               donor = as.factor(seurat.obj@meta.data[["donor"]]),
                               LaneID = as.factor(seurat.obj@meta.data[["LaneID"]]))

#check percent mitochondrial genes and RNA count
VlnPlot(seurat.obj, 
        features = c("percent_mt", "nCount_RNA"),
        group.by = 'SortPop',
        pt.size = 0.01)

#FIGURE 1C, Sort Pop UMAP-------------------------------------------------------
#Disease
ClusterFreqByDisease <- cluster_stats_df %>%
  group_by(seurat_clusters) %>%
  dplyr::count(SortPop) %>%
  mutate(proportion = n/sum(n))

#change grouping variables to factors
ClusterFreqByDisease$SortPop <- as.factor(ClusterFreqByDisease$SortPop)
ClusterFreqByDisease$seurat_clusters <- as.factor(ClusterFreqByDisease$seurat_clusters)

#change cluster levels so it plots with memory etc. clusters
#grouped together, with non-B cell clusters (9, 12, 15) on the right
ClusterFreqByDisease$seurat_clusters <- factor(ClusterFreqByDisease$seurat_clusters,
                                               levels = c(2, 5, 13, 17, 0, 1, 3, 8, 16, 
                                                          4, 7, 10, 6, 11, 14, 9, 12, 15))

dev.off()
dev.new()

p6a <- ggplot(ClusterFreqByDisease) + geom_col(aes(x = seurat_clusters,
                                                   y = proportion,
                                                   fill = SortPop),
                                               position = "dodge") +
  labs(title = "Sort Population") +
  # scale_fill_manual(values = color.disease.df$colors) +
  scale_y_continuous(expand = c(0,0)) +
  theme_custom()

p6a

ggsave("ClusterFreqBySortPop.BarChart2.png", 
       plot = p6a, 
       path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

#FIGURE 1E, bar chart of sortpop distribution across clusters-----------------
#To filter out the multiplets and undetermined cells, if we didn't already
Idents(seurat.obj) <- "SortPop"
seurat.obj <- subset(seurat.obj,
                     idents = good.sample.name.levels)

#rerun the bar chart after filtering
#this plot gives distribution of sort pops within each cluster
#change grouping variables to factors

#-------------------------------------------------------------------
# checks: each CLUSTER should sum to 1 (100%)
#-------------------------------------------------------------------

# 1. every cluster totals 1
ClusterFreqByDisease %>%
  group_by(seurat_clusters) %>%
  summarise(total = sum(proportion)) %>%
  print(n = Inf)

# 2. compact pass/fail on the above
all.equal(
  ClusterFreqByDisease %>% group_by(seurat_clusters) %>% summarise(t = sum(proportion)) %>% pull(t),
  rep(1, dplyr::n_distinct(ClusterFreqByDisease$seurat_clusters))
)                                                    # TRUE

# 3. denominators match the source frame
sum(ClusterFreqByDisease$n) == nrow(cluster_stats_df)   # TRUE

# 4. no multiplets / undetermined carried through
unique(ClusterFreqByDisease$SortPop)

# 5. confirm the factor relevel didn't produce NAs
sum(is.na(ClusterFreqByDisease$seurat_clusters))        # 0

p6a <- ggplot(ClusterFreqByDisease) + geom_col(aes(x = seurat_clusters,
                                                   y = proportion,
                                                   fill = SortPop),
                                               position = "dodge") +
  labs(title = "Sort Population") +
  # scale_fill_manual(values = color.disease.df$colors) +
  scale_y_continuous(expand = c(0,0)) +
  theme_custom()

p6a

ggsave("ClusterFreqBySortPop.BarChartfilteredLEB.png", 
       #  plot = last_plot(), 
       plot = p6a, 
       path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

#FIGURE 1B, cluster umap--------------------------------------------------------------
#plot seurat clusters UMAP
Idents(seurat.obj) <- "seurat_clusters"
factor(Idents(seurat.obj), levels = cluster.levels) 
Idents(seurat.obj) <- factor(Idents(seurat.obj),
                             levels = cluster.levels)

## new version with correct labels
plot.title <- "seurat_clusters"
p2 <- DimPlot(seurat.obj, reduction = "umap", 
              group.by = "seurat_clusters",
              shuffle = TRUE,
              label = TRUE, combine = FALSE)
p2 <- lapply(p2, pretty_plots_init)
p2

ggsave("clusters.umap3.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 4.7, height = 4, units = c("in"), dpi = 300)

ggsave("clusters.umap.legend3.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 3.8, height = 3.5, units = c("in"), dpi = 300)

# Total number of cells in the Seurat object
ncol(seurat.obj)

#FIGURE 1D, dot plot of subset defining genes across all clusters--------------

# choose markers to plot on DotPlot
# consider re-ordering cluster levels based on
# which clusters are which B cell subset (e.g., memory)
markers.to.plot <- c("CD3E", "MNDA","MS4A1",
                     "IGKC", "IGHM", "IGHD", "IGHG1", "IGHG2", "IGHG3", "IGHG4",
                     "IGHA1", "IGHA2",
                     "CD24", "TCL1A", "FCER2","IL4R", "BACH2", 
                     "CD69", "CD83", "CD86", "CXCR4", "CXCR3", "CIITA", "SYK",
                     "CD27", "AIM2", "TNFRSF13B", "LGALS1",
                     "CR2",
                     "TBX21", "ITGAX", "ZEB2", "FCRL5", "FGR", "SOX5","FCRL3",
                     "CD38", "XBP1", "PRDM1", "JCHAIN")

DefaultAssay(seurat.obj) <- "RNA"

#this will fail if doublets are included, I have no idea why
#this will fail if you don't have the right number of clusters listed for
#cluster.levels
marker.dot.plot <- DotPlot(seurat.obj, 
                           features = markers.to.plot,
                           assay = "RNA",
                           dot.scale = 8) + RotatedAxis()
marker.dot.plot

#if the above fails, start by checking how many doublets are included and
#consider filtering them out, even though i don't entirely believe them
doublet.num <- length(which(seurat.obj@meta.data[["SortPop"]] == "Multiplet"))
genes.num <- length(rownames(seurat.obj@assays[["RNA"]]))

#confirm rownames and colnames aren't duplicated
genename.dup <- rownames(seurat.obj@assays[["RNA"]])[duplicated(rownames(seurat.obj@assays[["RNA"]]))]
barcode.dup <- colnames(seurat.obj@assays[["RNA"]])[duplicated(rownames(seurat.obj@assays[["RNA"]]))]

ggsave("marker.dot.plot.by.all.cluster.LEB.v2.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 12, height = 5.5, units = c("in"), dpi = 300)

#SUPPLEMENTAL FIGURE S3A, bar chart of donor distribution across clusters--------------

#define colors for each donor group
donor.levels <- levels(as.factor(seurat.obj@meta.data[["donor"]]))

color.donor.df <- data.frame(donor = donor.levels,
                             color = donor.colors)
#Donor
ClusterFreqByDonor <- cluster_stats_df %>%
  group_by(donor) %>%
  dplyr::count(seurat_clusters) %>%
  mutate(proportion = n/sum(n))
#change grouping variables to factors
ClusterFreqByDonor$donor <- as.factor(ClusterFreqByDonor$donor)
ClusterFreqByDonor$seurat_clusters <- as.factor(ClusterFreqByDonor$seurat_clusters)

#change cluster levels so it plots with memory etc. clusters
#grouped together
ClusterFreqByDonor$seurat_clusters <- factor(ClusterFreqByDonor$seurat_clusters,
                                             levels = cluster.levels)

#Seurat_cluster frequency by donor plot
p6b <- ggplot(ClusterFreqByDonor) + geom_col(aes(x = seurat_clusters,
                                                 y = proportion,
                                                 fill = donor),
                                             position = "dodge") +
  labs(title = "Donor") +
  scale_fill_manual(values = color.donor.df$color) +
  scale_y_continuous(expand = c(0,0)) +
  theme_custom()
p6b

ggsave("ClusterFreqByDonor_allclusters_LEB.bar.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

ggsave("ClusterFreqByDonor.bar.legend.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 8, height = 6, units = c("in"), dpi = 300)

#generate/write df/csv of # cells per donor
num.cells.per.donor <- ClusterFreqByDiseaseDonor %>%
  group_by(donor) %>%
  mutate(count = sum(n)) %>%
  select(-seurat_clusters) %>%
  distinct(disease, donor, count)

write.csv(num.cells.per.donor, file = paste0(graphs.dir.out,
                                             "CellNumberPerDonor.csv",
                                             sep = ""))

#SUPP FIGURE S3B, bar chart of lane ID across clusters-------------------------
#Build frequency data frames for LANE ID (orig.ident)
#orig.ident
ClusterFreqByOrigIdent <- (cluster_stats_df) %>%
  group_by(orig.ident) %>%
  dplyr::count(seurat_clusters) %>%
  mutate(proportion = n/sum(n))
#change grouping variables to factors
ClusterFreqByOrigIdent$orig.ident <- as.factor(ClusterFreqByOrigIdent$orig.ident)
ClusterFreqByOrigIdent$seurat_clusters <- as.factor(ClusterFreqByOrigIdent$seurat_clusters)

# Match the same cluster order as ClusterFreqByDonor
ClusterFreqByOrigIdent$seurat_clusters <- factor(ClusterFreqByOrigIdent$seurat_clusters,
                                                 levels = cluster.levels)

# Generate a distinct color for each orig.ident level (no repeats)
n_orig <- length(levels(ClusterFreqByOrigIdent$orig.ident))
orig_colors <- scales::hue_pal()(n_orig)

#Seurat_cluster frequency by orig.ident plot
p6c <- ggplot(ClusterFreqByOrigIdent) + geom_col(aes(x = seurat_clusters,
                                                     y = proportion,
                                                     fill = orig.ident),
                                                 position = "dodge") +
  labs(title = "orig.ident") +
  scale_fill_manual(values = orig_colors) +
  scale_y_continuous(expand = c(0,0)) +
  theme_custom() +
  theme(legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        legend.key.size = unit(0.3, "cm"))
p6c

ggsave("ClusterFreqByOrigIdent_allclusters_LEB.bar.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

#SUPP FIGURE S2, heatmap of all clusters-------------------------------------

#find top 10 markers for each cluster
Idents(seurat.obj) <- "seurat_clusters"

#remove Ig-variable genes as uninteresting sources of biologic variation
gene.names <- rownames(seurat.obj@assays[["RNA"]])
v.genes <- grep("IGHV|IGKV|IGLV|AC233755.1", gene.names, value = TRUE)
j.genes <- grep("IGHJ|IGKJ|IGLJ", gene.names, value = TRUE)
lc.c.genes <- grep("IGKC|IGLC", gene.names, value = TRUE)
#mhc.genes <- grep("HLA-", gene.names, value = TRUE)
#sex.genes <- grep("XIST", gene_names, value = TRUE)
omitted.genes <- c(v.genes, j.genes, lc.c.genes)
select.rna.markers <- setdiff(gene.names, omitted.genes)

#FindAllMarkers will determine DEGs across all groups, in this case
#defining features for each cluster

plan(multisession, workers = parallel::detectCores() - 2)  # Adjust number of workers based on your CPU cores
all.rna.markers <- FindAllMarkers(seurat.obj,  assay = "RNA",
                                  features = select.rna.markers
)
plan(sequential)

write.csv(all.rna.markers, file = paste0(graphs.dir.out,
                                         "All.DEGs.by.Cluster.csv", sep = ""))

#top 10 upregulated genes by cluster
top10.up.genes <- all.rna.markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > my_log2FC) %>%
  filter(p_val_adj< my_pvaladj) %>%
  filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
  slice_min(order_by = p_val_adj,
            with_ties = FALSE,
            n = 10) %>%
  dplyr::arrange(.by_group = TRUE, desc(avg_log2FC))
#rearrange so top DEgenes follow the same order clusters are displayed
top10.up.genes <- top10.up.genes %>%
  mutate(cluster = factor(cluster, levels = cluster.levels)) %>%
  arrange(cluster)

#re-order how clusters are plotted on heatmap and dotplots
Idents(seurat.obj) <- "seurat_clusters"
factor(Idents(seurat.obj), levels = cluster.levels) 
Idents(seurat.obj) <- factor(Idents(seurat.obj),
                             levels = cluster.levels)

gc()
rna.cluster.heatmap <- DoHeatmap(seurat.obj,
                                 features = top10.up.genes$gene, 
                                 assay = "RNA", size = 4)
rna.cluster.heatmap
ggsave("rna.cluster.top10up.allclusters.30pct.FC.585.heatmap.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 12, height = 18, units = c("in"), dpi = 300)

rm(rna.cluster.heatmap, top10.DEgenes, top10.up.genes, top20.DEgenes)

#To remove non-B cells clusters (9, 12, 15)
# Subset the Seurat object to drop the clusters we want to exclude
Idents(seurat.obj) <- "seurat_clusters"
seurat.obj <- subset(seurat.obj, idents = non.b.idents,
                     invert = TRUE)

factor(Idents(seurat.obj), levels = cluster.levels) 
Idents(seurat.obj) <- factor(Idents(seurat.obj),
                             levels = cluster.levels)

# Total number of cells in the Seurat object after getting rid of non-B cells
ncol(seurat.obj)

#rebuidld cluster_stats_df after removing non-B cell clusters
cluster_stats_df <- data.frame(seurat_clusters = as.factor(seurat.obj@meta.data[["seurat_clusters"]]),
                               SortPop = as.factor(seurat.obj@meta.data[["SortPop"]]),
                               disease = as.factor(seurat.obj@meta.data[["disease"]]),
                               percent_mt = as.factor(seurat.obj@meta.data[["percent_mt"]]),
                               nCount_RNA = as.factor(seurat.obj@meta.data[["nCount_RNA"]]),
                               orig.ident = as.factor(seurat.obj@meta.data[["orig.ident"]]),
                               donor = as.factor(seurat.obj@meta.data[["donor"]]),
                               LaneID = as.factor(seurat.obj@meta.data[["LaneID"]]))

#SUPP FIGURE S4A, Stage 1 vs Stage 2 comparison across clusters-----------------

#Build new data frame to show Disease/Donor by seurat cluster
#dotplot/boxplot
ClusterFreqByDiseaseDonor <- cluster_stats_df %>%
  group_by(disease, donor) %>%
  dplyr::count(seurat_clusters) %>%
  mutate(proportion = n/sum(n))

#change grouping variables to factors
ClusterFreqByDiseaseDonor$disease <- as.factor(ClusterFreqByDiseaseDonor$disease)
ClusterFreqByDiseaseDonor$seurat_clusters <- as.factor(ClusterFreqByDiseaseDonor$seurat_clusters)

#change cluster levels so it plots with memory etc. clusters
#grouped together
ClusterFreqByDiseaseDonor$seurat_clusters <- factor(ClusterFreqByDiseaseDonor$seurat_clusters,
                                                    levels = cluster.levels)

ClusterFreqByDiseaseDonor <- ClusterFreqByDiseaseDonor %>%
  mutate(disease = factor(disease, levels = c("Stage1", "Stage2")),
         seurat_clusters = factor(seurat_clusters, levels = cluster.levels))

# ---- Summary stats per cluster x stage ------------------------------------------
summary_by_stage <- ClusterFreqByDiseaseDonor %>%
  filter(disease %in% c("Stage1", "Stage2")) %>%
  group_by(seurat_clusters, disease) %>%
  summarise(n = n(),
            mean = mean(proportion, na.rm = TRUE),
            median = median(proportion, na.rm = TRUE),
            q25 = quantile(proportion, 0.25, na.rm = TRUE),
            q75 = quantile(proportion, 0.75, na.rm = TRUE),
            .groups = "drop")
    
# ---- Mann-Whitney U (Wilcoxon rank-sum) Stage1 vs Stage2 per cluster ----
mw_by_cluster <- ClusterFreqByDiseaseDonor %>%
  filter(disease %in% c("Stage1", "Stage2")) %>%
  group_by(seurat_clusters) %>%
  summarise(W = wilcox.test(proportion[disease == "Stage1"],
                            proportion[disease == "Stage2"],
                            paired = FALSE)$statistic,
            p_value = wilcox.test(proportion[disease == "Stage1"],
                                  proportion[disease == "Stage2"],
                                  paired = FALSE)$p.value,
            .groups = "drop") %>%
  mutate(p_adj_BH = p.adjust(p_value, method = "BH"))
  
# ---- Combine into one wide table (Stage1 columns + Stage2 columns + p-values) ----
summary_wide <- summary_by_stage %>%
  tidyr::pivot_wider(names_from  = disease,
                     values_from = c(n, mean, median, q25, q75),
                     names_sep   = "_")

out_table <- summary_wide %>%
  left_join(mw_by_cluster, by = "seurat_clusters") %>%
  arrange(as.numeric(seurat_clusters))  # if clusters are numeric-like

# ---- Write output ----
out_path <- file.path(graphs.dir.out, "ClusterFreq_Stage1_vs_Stage2_SummaryStats_Wilcox.csv")
write.csv(out_table, out_path, row.names = FALSE)
cat("Saved:", out_path, "\n")

# --- Mann-Whitney U tests (Wilcoxon rank-sum) between disease stages per cluster ---
# If you have >2 disease levels, this runs all pairwise comparisons within each cluster
stat_disease <- ClusterFreqByDiseaseDonor %>%
  group_by(seurat_clusters) %>%
  wilcox_test(proportion ~ disease, paired = FALSE) %>% # Mann-Whitney / Wilcoxon
  adjust_pvalue(method = "BH") %>% # multiple testing correction
  add_significance("p.adj") %>%
  ungroup()

# --- Compute y-positions for labels so they sit above the data in each cluster ---
# Add an incremental offset per comparison within a cluster to prevent overlap
ymax_df <- ClusterFreqByDiseaseDonor %>%
  group_by(seurat_clusters) %>%
  summarise(ymax = max(proportion, na.rm = TRUE), .groups = "drop")

stat_disease <- stat_disease %>%
  left_join(ymax_df, by = "seurat_clusters") %>%
  group_by(seurat_clusters) %>%
  arrange(group1, group2, .by_group = TRUE) %>%
  mutate(y.position = ymax + (row_number()) * 0.03 * (max(ymax, na.rm = TRUE) + 1e-9)) %>%
  ungroup()

# --- Plot: boxplot + jittered points + p-values/significance per cluster -----------

#version 3 with black outline of dots
p7a <- ggplot(ClusterFreqByDiseaseDonor,
              aes(seurat_clusters, proportion, fill = disease)) +
  geom_boxplot(position = position_dodge(0.8), outlier.shape = NA) +
  geom_point(shape = 21, colour = "black", stroke = 0.4,
             position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.8),
             size = 1.5, alpha = 0.8) +
  scale_fill_manual(values = color.disease.df$colors) +
  theme_custom()

p7a

ggsave("ClusterFreqByDisease.DotBoxPlot_LEB_v3.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

write.csv(ClusterFreqByDiseaseDonor, file = paste0(graphs.dir.out,
                                                   "ClusterFreqByDxDonor.csv",
                                                   sep = ""))

#SUPP FIGURE S5A sort pop frequency across participants---------------------
#Sort Population
ClusterFreqBySortPop <- cluster_stats_df %>%
  group_by(SortPop) %>%
  dplyr::count(donor) %>%
  mutate(proportion = n/sum(n))

p3 <- ggplot(ClusterFreqBySortPop, aes(fill=SortPop, 
                                       y=proportion, x=donor)) + 
  geom_bar(position="fill", stat="identity") +
  # scale_fill_manual(values = my.vh.isotype.colors$colors) +
  #  facet_grid(~ disease)
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1)) +
  scale_y_continuous(expand = c(0,0)) +
  theme_custom()
p3

ggsave("SortPopByDonor.stackedbar.png", 
       plot = last_plot(), path = graphs.dir.out, device = "png",
       width = 8, height = 2.5, units = c("in"), dpi = 300)

#Add subset to seurat.obj

seurat.obj@meta.data$subset <- dplyr::case_when(
  seurat.obj@meta.data$seurat_clusters %in% transitional.idents ~ "trans",
  seurat.obj@meta.data$seurat_clusters %in% naive.idents        ~ "naive",
  seurat.obj@meta.data$seurat_clusters %in% act.idents          ~ "act",
  seurat.obj@meta.data$seurat_clusters %in% dn2.idents          ~ "dn2",
  seurat.obj@meta.data$seurat_clusters %in% atyp4.idents        ~ "atyp4",
  seurat.obj@meta.data$seurat_clusters %in% atyp7.idents        ~ "atyp7",
  seurat.obj@meta.data$seurat_clusters %in% atyp10.idents       ~ "atyp10",
  seurat.obj@meta.data$seurat_clusters %in% mem.classic.idents  ~ "mem_classic",
  seurat.obj@meta.data$seurat_clusters %in% pb.idents           ~ "pb",
  TRUE ~ NA_character_)

table(seurat.obj@meta.data$subset)

#Add cluster_sortpop to seurat.obj

#pull the seurat_cluster and sort_pop metadata from Seurat object, 
#and set the rownames to the cell barcodes
new.meta.df <- data.frame(row.names = colnames(seurat.obj@assays[["RNA"]]),
                          sort_pop = seurat.obj@meta.data[["SortPop"]],
                          seurat_clusters = seurat.obj@meta.data[["seurat_clusters"]])

#make a new column that combines sort_pop and seurat_clusters
new.meta.df <- new.meta.df %>%
  mutate(seurat_clusters_sortpop = paste0(seurat_clusters, "_", sort_pop, sep = ""))

#count how many cells are in each of these new (50+) factor levels
factor_level_counts <- new.meta.df %>%
  dplyr::group_by(seurat_clusters_sortpop) %>%
  dplyr::summarize(n=n())

#read this out so you can manually edit it once you examine the heatmaps 
#we generate below
write.csv(factor_level_counts, file = paste0(graphs.dir.out,
                                             "NewClusterSortPopMetaData.csv",
                                             sep = ""))

#Add clusters_sortpop metadata to seurat.obj ──────────────────────────
seurat.obj <- AddMetaData(seurat.obj, metadata = new.meta.df)

#SUPP FIGURE S4B, correlation plots age vs atyp cluster frequency----------------------------

#LEB code to generate x vs y plot of age vs cluster 4 freq
ClusterFreqByDonor <- cluster_stats_df %>%
  group_by(donor) %>%
  dplyr::count(seurat_clusters) %>%
  mutate(proportion = n/sum(n))

# ── Extract age per donor from seurat.obj metadata ────────────────────────────
age_df <- seurat.obj@meta.data %>%
  dplyr::select(donor, Age) %>%
  dplyr::distinct() %>%
  dplyr::mutate(Age = as.numeric(Age))

# ── Define donor colours ──────────────────────────────────────────────────────
donor.colors <- c("#F8766D", "#ED8141", "#E08B00", "#CF9400", "#BB9D00",
                  "#A3A500", "#85AD00", "#5BB300", "#00B81F", "#00BC59",
                  "#00BF7D", "#00C19C", "#00C0B8", "#00BDD0", "#00B8E5",
                  "#00B0F6", "#00A5FF", "#7997FF", "#AC88FF", "#CF78FF",
                  "#E76BF3", "#FC61D5", "#FF65AE", "#FC717F")

# ── Map colours to donors ─────────────────────────────────────────────────────
donor_levels <- sort(unique(age_df$donor))

if (length(donor_levels) > length(donor.colors)) {
  stop("More donors (", length(donor_levels), ") than colours (",
       length(donor.colors), ") — add more colours to donor.colors")
}

names(donor.colors) <- donor_levels

cat("Donor colour mapping:\n")
print(data.frame(donor = names(donor.colors), colour = donor.colors))

# ── Pull cluster 4 frequency per donor ───────────────────────────────────────
cluster4_freq <- ClusterFreqByDonor %>%
  dplyr::filter(seurat_clusters == "4") %>%
  dplyr::select(donor, proportion) %>%
  dplyr::left_join(age_df, by = "donor")

cat("\nCluster 4 frequency by donor age:\n")
print(cluster4_freq)

cat("\nDonors missing Age:", sum(is.na(cluster4_freq$Age)), "\n")
cat("Donors missing proportion:", sum(is.na(cluster4_freq$proportion)), "\n")

# ── Correlation test ──────────────────────────────────────────────────────────
cor_res <- cor.test(cluster4_freq$Age, cluster4_freq$proportion,
                    method = "spearman")
cat("\nSpearman correlation — Age vs Cluster 4 frequency:\n")
print(cor_res)

# ── Plot ──────────────────────────────────────────────────────────────────────
p_age_clust4 <- ggplot(cluster4_freq,
                       aes(x = Age, y = proportion, colour = donor)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE,
              colour = "grey30", fill = "grey80",
              linewidth = 0.8, linetype = "dashed") +
  # geom_text removed — donor identity shown in legend only  <<<
  scale_colour_manual(values = donor.colors, name = "Donor") +
  annotate("text",
           x     = max(cluster4_freq$Age, na.rm = TRUE),
           y     = max(cluster4_freq$proportion, na.rm = TRUE),
           hjust = 1, vjust = 1, size = 3.2, colour = "grey30",
           label = sprintf("Spearman r = %.2f\np = %.3g",
                           cor_res$estimate,
                           cor_res$p.value)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.1))) +
  labs(title    = "Cluster 4 Frequency vs Donor Age",
       subtitle = paste0(nrow(cluster4_freq), " donors  |  ",
                         "proportion = cluster 4 cells / all cells per donor"),
       x        = "Age (years)",
       y        = "Cluster 4 Proportion") +
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9, colour = "grey40"),
        axis.text     = element_text(size = 12),
        axis.title    = element_text(size = 13),
        legend.text   = element_text(size = 8),
        legend.title  = element_text(size = 9, face = "bold"))

print(p_age_clust4)

ggsave("Cluster4_Freq_vs_Age.png",
       plot = p_age_clust4, path = graphs.dir.out, device = "png",
       width = 8, height = 6, units = "in", dpi = 300)

#cluster 6  with spearman r and p value moved to left corner so it does not overlap

# ── Extract age per donor from seurat.obj metadata ────────────────────────────
age_df <- seurat.obj@meta.data %>%
  dplyr::select(donor, Age) %>%
  dplyr::distinct() %>%
  dplyr::mutate(Age = as.numeric(Age))

# ── Define donor colours ──────────────────────────────────────────────────────
donor.colors <- c("#F8766D", "#ED8141", "#E08B00", "#CF9400", "#BB9D00",
                  "#A3A500", "#85AD00", "#5BB300", "#00B81F", "#00BC59",
                  "#00BF7D", "#00C19C", "#00C0B8", "#00BDD0", "#00B8E5",
                  "#00B0F6", "#00A5FF", "#7997FF", "#AC88FF", "#CF78FF",
                  "#E76BF3", "#FC61D5", "#FF65AE", "#FC717F")

# ── Map colours to donors ─────────────────────────────────────────────────────
donor_levels <- sort(unique(age_df$donor))
if (length(donor_levels) > length(donor.colors)) {
  stop("More donors (", length(donor_levels), ") than colours (",
       length(donor.colors), ") — add more colours to donor.colors")
}
names(donor.colors) <- donor_levels
cat("Donor colour mapping:\n")
print(data.frame(donor = names(donor.colors), colour = donor.colors))

# ── Pull cluster 6 frequency per donor ───────────────────────────────────────
cluster6_freq <- ClusterFreqByDonor %>%
  dplyr::filter(seurat_clusters == "6") %>%          # <<< changed to 6
  dplyr::select(donor, proportion) %>%
  dplyr::left_join(age_df, by = "donor")

cat("\nCluster 6 frequency by donor age:\n")         # <<< changed to 6
print(cluster6_freq)                                # <<< changed to 6
cat("\nDonors missing Age:", sum(is.na(cluster6_freq$Age)), "\n")
cat("Donors missing proportion:", sum(is.na(cluster6_freq$proportion)), "\n")

# ── Correlation test ──────────────────────────────────────────────────────────
cor_res <- cor.test(cluster6_freq$Age, cluster6_freq$proportion,   # <<< changed to 6
                    method = "spearman")
cat("\nSpearman correlation — Age vs Cluster 6 frequency:\n")       # <<< changed to 6
print(cor_res)

# ── Compute annotation position (TOP-LEFT corner with padding) ─────────────────
x_anno <- min(cluster6_freq$Age, na.rm = TRUE) +
  0.05 * diff(range(cluster6_freq$Age, na.rm = TRUE))

y_anno <- max(cluster6_freq$proportion, na.rm = TRUE) -
  0.05 * diff(range(cluster6_freq$proportion, na.rm = TRUE))

# ── Plot ──────────────────────────────────────────────────────────────────────
p_age_clust6 <- ggplot(cluster6_freq,                               # <<< changed to 6
                       aes(x = Age, y = proportion, colour = donor)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE,
              colour = "grey30", fill = "grey80",
              linewidth = 0.8, linetype = "dashed") +
  scale_colour_manual(values = donor.colors, name = "Donor") +
  annotate("label",                                                  # <- box behind text helps avoid overlap
           x     = x_anno,
           y     = y_anno,
           hjust = 0, vjust = 1, size = 3.2, colour = "grey30",
           fill = "white", label.size = 0.2,
           label = sprintf("Spearman r = %.2f\np = %.3g",
                           cor_res$estimate,
                           cor_res$p.value)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.1))) +
  labs(
    title    = "Cluster 6 Frequency vs Donor Age",                  # <<< changed to 6
    subtitle = paste0(nrow(cluster6_freq), " donors  |  ",          # <<< changed to 6
                      "proportion = cluster 6 cells / all cells per donor"),
    x        = "Age (years)",
    y        = "Cluster 6 Proportion") +                           # <<< changed to 6
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9, colour = "grey40"),
        axis.text     = element_text(size = 12),
        axis.title    = element_text(size = 13),
        legend.text   = element_text(size = 8),
        legend.title  = element_text(size = 9, face = "bold"))

print(p_age_clust6)

ggsave("Cluster6_Freq_vs_Age_v2.png",                                  # <<< changed to 6
       plot = p_age_clust6, path = graphs.dir.out, device = "png",  # <<< changed to 6
       width = 8, height = 6, units = "in", dpi = 300)

#now cluster 7

# ── Extract age per donor from seurat.obj metadata ────────────────────────────
age_df <- seurat.obj@meta.data %>%
  dplyr::select(donor, Age) %>%
  dplyr::distinct() %>%
  dplyr::mutate(Age = as.numeric(Age))

# ── Define donor colours ──────────────────────────────────────────────────────
donor.colors <- c("#F8766D", "#ED8141", "#E08B00", "#CF9400", "#BB9D00",
                  "#A3A500", "#85AD00", "#5BB300", "#00B81F", "#00BC59",
                  "#00BF7D", "#00C19C", "#00C0B8", "#00BDD0", "#00B8E5",
                  "#00B0F6", "#00A5FF", "#7997FF", "#AC88FF", "#CF78FF",
                  "#E76BF3", "#FC61D5", "#FF65AE", "#FC717F")

# ── Map colours to donors ─────────────────────────────────────────────────────
donor_levels <- sort(unique(age_df$donor))

if (length(donor_levels) > length(donor.colors)) {
  stop("More donors (", length(donor_levels), ") than colours (",
       length(donor.colors), ") — add more colours to donor.colors")
}

names(donor.colors) <- donor_levels

cat("Donor colour mapping:\n")
print(data.frame(donor = names(donor.colors), colour = donor.colors))

# ── Pull cluster 7 frequency per donor ───────────────────────────────────────
cluster7_freq <- ClusterFreqByDonor %>%
  dplyr::filter(seurat_clusters == "7") %>%
  dplyr::select(donor, proportion) %>%
  dplyr::left_join(age_df, by = "donor")

cat("\nCluster 7 frequency by donor age:\n")
print(cluster7_freq)

cat("\nDonors missing Age:", sum(is.na(cluster7_freq$Age)), "\n")
cat("Donors missing proportion:", sum(is.na(cluster7_freq$proportion)), "\n")

# ── Correlation test ──────────────────────────────────────────────────────────
cor_res <- cor.test(cluster7_freq$Age, cluster7_freq$proportion,
                    method = "spearman")
cat("\nSpearman correlation — Age vs Cluster 7 frequency:\n")
print(cor_res)

# ── Plot ──────────────────────────────────────────────────────────────────────
p_age_clust7 <- ggplot(cluster7_freq,
                       aes(x = Age, y = proportion, colour = donor)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE,
              colour = "grey30", fill = "grey80",
              linewidth = 0.8, linetype = "dashed") +
  scale_colour_manual(values = donor.colors, name = "Donor") +
  annotate("text",
           x = max(cluster7_freq$Age, na.rm = TRUE),
           y = max(cluster7_freq$proportion, na.rm = TRUE),
           hjust = 1, vjust = 1, size = 3.2, colour = "grey30",
           label = sprintf("Spearman r = %.2f\np = %.3g",
                           cor_res$estimate,
                           cor_res$p.value)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.1))) +
  labs(title    = "Cluster 7 Frequency vs Donor Age",
       subtitle = paste0(nrow(cluster7_freq), " donors  |  ",
                         "proportion = cluster 7 cells / all cells per donor"),
       x        = "Age (years)",
       y        = "Cluster 7 Proportion") +
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9, colour = "grey40"),
        axis.text     = element_text(size = 12),
        axis.title    = element_text(size = 13),
        legend.text   = element_text(size = 8),
        legend.title  = element_text(size = 9, face = "bold"))

print(p_age_clust7)

ggsave("Cluster7_Freq_vs_Age.png",
       plot = p_age_clust7, path = graphs.dir.out, device = "png",
       width = 8, height = 6, units = "in", dpi = 300)

#now cluster 10

# ── Extract age per donor from seurat.obj metadata ────────────────────────────
age_df <- seurat.obj@meta.data %>%
  dplyr::select(donor, Age) %>%
  dplyr::distinct() %>%
  dplyr::mutate(Age = as.numeric(Age))

if (length(donor_levels) > length(donor.colors)) {
  stop("More donors (", length(donor_levels), ") than colours (",
       length(donor.colors), ") — add more colours to donor.colors")
}

names(donor.colors) <- donor_levels

cat("Donor colour mapping:\n")
print(data.frame(donor = names(donor.colors), colour = donor.colors))

# ── Pull cluster 10 frequency per donor ──────────────────────────────────────
cluster10_freq <- ClusterFreqByDonor %>%
  dplyr::filter(seurat_clusters == "10") %>%
  dplyr::select(donor, proportion) %>%
  dplyr::left_join(age_df, by = "donor")

cat("\nCluster 10 frequency by donor age:\n")
print(cluster10_freq)

cat("\nDonors missing Age:", sum(is.na(cluster10_freq$Age)), "\n")
cat("Donors missing proportion:", sum(is.na(cluster10_freq$proportion)), "\n")

# ── Correlation test ──────────────────────────────────────────────────────────
cor_res <- cor.test(cluster10_freq$Age, cluster10_freq$proportion,
                    method = "spearman")
cat("\nSpearman correlation — Age vs Cluster 10 frequency:\n")
print(cor_res)

# ── Plot ──────────────────────────────────────────────────────────────────────
p_age_clust10 <- ggplot(cluster10_freq,
                        aes(x = Age, y = proportion, colour = donor)) +
  geom_point(size = 3.5, alpha = 0.85) +
  geom_smooth(method = "lm", se = TRUE,
              colour = "grey30", fill = "grey80",
              linewidth = 0.8, linetype = "dashed") +
  scale_colour_manual(values = donor.colors, name = "Donor") +
  annotate("text",
           x = max(cluster10_freq$Age, na.rm = TRUE),
           y = max(cluster10_freq$proportion, na.rm = TRUE),
           hjust = 1, vjust = 1, size = 3.2, colour = "grey30",
           label = sprintf("Spearman r = %.2f\np = %.3g",
                           cor_res$estimate,
                           cor_res$p.value)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                     expand = expansion(mult = c(0.05, 0.1))) +
  labs(title = "Cluster 10 Frequency vs Donor Age",
       subtitle = paste0(nrow(cluster10_freq), " donors  |  ",
                         "proportion = cluster 10 cells / all cells per donor"),
       x = "Age (years)",
       y = "Cluster 10 Proportion") +
  theme_classic(base_size = 13) +
  theme(plot.title    = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 9, colour = "grey40"),
        axis.text     = element_text(size = 12),
        axis.title    = element_text(size = 13),
        legend.text   = element_text(size = 8),
        legend.title  = element_text(size = 9, face = "bold"))

print(p_age_clust10)

ggsave("Cluster10_Freq_vs_Age.png",
       plot = p_age_clust10, path = graphs.dir.out, device = "png",
       width = 8, height = 6, units = "in", dpi = 300)

#SUPP FIGURE S4C, atyp cluster frequency by sex----------------------------

#M vs F atypical clusters frequency (loop)

# ── Parameterized function — cluster frequency by sex + summary CSV ───────────
plot_cluster_vs_sex <- function(cluster, ClusterFreqByDonor, seurat.obj,
                                graphs.dir.out) {
  sex_df <- seurat.obj@meta.data %>%
    dplyr::select(donor, Sex) %>%
    dplyr::distinct()
  
  freq_df <- ClusterFreqByDonor %>%
    dplyr::filter(seurat_clusters == cluster) %>%
    dplyr::select(donor, proportion) %>%
    dplyr::left_join(sex_df, by = "donor")
  
  # ── Mann-Whitney U test ─────────────────────────────────────────────────────
  mw_res <- wilcox.test(
    freq_df$proportion[freq_df$Sex == "M"],
    freq_df$proportion[freq_df$Sex == "F"],
    paired = FALSE)
  cat("\nMann-Whitney U — Male vs Female, Cluster", cluster, "frequency:\n")
  print(mw_res)
  
  # ── Summary stats ───────────────────────────────────────────────────────────
  summary_stats <- freq_df %>%
    dplyr::group_by(Sex) %>%
    dplyr::summarise(
      n       = dplyr::n(),
      mean    = mean(proportion),
      median  = median(proportion),
      q25     = quantile(proportion, 0.25),
      q75     = quantile(proportion, 0.75),
      .groups = "drop") %>%
    dplyr::mutate(cluster = cluster,               # <<< add cluster column
                  sex_label = dplyr::case_when(Sex == "F" ~ "Female",
                                                   Sex == "M" ~ "Male",
                                                   TRUE        ~ Sex),
                  statistic_W = mw_res$statistic,  # <<< add test results
                  p_value = mw_res$p.value)
  cat("\nSummary stats — Cluster", cluster, "by sex:\n")
  print(summary_stats)
  
  # ── Save CSV ────────────────────────────────────────────────────────────────
  csv_path <- file.path(graphs.dir.out,
                        paste0("Cluster", cluster, "_Freq_vs_Sex_summary.csv"))
  write.csv(summary_stats, csv_path, row.names = FALSE)
  cat("Saved:", basename(csv_path), "\n")
  
  # ── Plot ────────────────────────────────────────────────────────────────────
  p <- ggplot(freq_df, aes(x = Sex, y = proportion, fill = Sex)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7,
                 linewidth = 0.5, width = 0.4) +
    # geom_dotplot(binaxis  = "y", stackdir = "center",
    #              binwidth = 0.001, dotsize  = 3,
    #              fill     = "grey20", alpha = 0.6) 
    # Replace with this:
    geom_jitter(width   = 0.08,       # <<< horizontal spread — keep small
                size    = 4,          # <<< dot size in mm — ALWAYS consistent
                colour  = "grey30",
                alpha   = 0.6) +
    scale_fill_manual(values = c("F" = "#FC61D5", "M" = "#00B0F6"),
                      guide  = "none") +
    annotate("text",
             x     = 1.5,
             y     = max(freq_df$proportion, na.rm = TRUE),
             hjust = 0.5, vjust = -0.5, size = 3.2, colour = "grey30",
             label = sprintf("Mann-Whitney U\np = %.3g", mw_res$p.value)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                       expand = expansion(mult = c(0.05, 0.15))) +
    scale_x_discrete(labels = c("F" = "Female", "M" = "Male")) +
    labs(title    = paste0("Cluster ", cluster, " Frequency by Donor Sex"),
         subtitle = paste0(nrow(freq_df), " donors  |  proportion = cluster ",
                           cluster, " cells / all cells per donor"),
         x        = NULL,
         y        = paste0("Cluster ", cluster, " Proportion")) +
    theme_classic(base_size = 13) +
    theme(plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9, colour = "grey40"),
          axis.text     = element_text(size = 12),
          axis.title    = element_text(size = 13))
  
  print(p)
  
  ggsave(paste0("Cluster", cluster, "_Freq_vs_Sex.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 5, height = 6, units = "in", dpi = 300)
}

# ── Run for each cluster ──────────────────────────────────────────────────────
plot_cluster_vs_sex("4",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_sex("6",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_sex("7",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_sex("10", ClusterFreqByDonor, seurat.obj, graphs.dir.out)

#FIGURE 1F------------------------------------------------------

#Stage 1 vs Stage 2 atypical clusters frequency (loop)

# ── Parameterized function — cluster frequency by disease stage + summary CSV ─
plot_cluster_vs_disease <- function(cluster, ClusterFreqByDonor, seurat.obj,
                                    graphs.dir.out) {
  
  disease_df <- seurat.obj@meta.data %>%
    dplyr::select(donor, disease) %>%
    dplyr::distinct()
  
  freq_df <- ClusterFreqByDonor %>%
    dplyr::filter(seurat_clusters == cluster) %>%
    dplyr::select(donor, proportion) %>%
    dplyr::left_join(disease_df, by = "donor") %>%
    dplyr::filter(disease %in% c("Stage1", "Stage2"))
  
  cat("\nCluster", cluster, "— disease breakdown:\n")
  print(table(freq_df$disease))
  
  # ── Mann-Whitney U test ─────────────────────────────────────────────────────
  stage1_freq <- freq_df$proportion[freq_df$disease == "Stage1"]
  stage2_freq <- freq_df$proportion[freq_df$disease == "Stage2"]
  
  mw_res <- wilcox.test(stage1_freq, stage2_freq, paired = FALSE)
  cat("\nMann-Whitney U — Stage1 vs Stage2, Cluster", cluster, "frequency:\n")
  print(mw_res)
  
  # ── Summary stats ───────────────────────────────────────────────────────────
  summary_stats <- freq_df %>%
    dplyr::group_by(disease) %>%
    dplyr::summarise(
      n       = dplyr::n(),
      mean    = mean(proportion),
      median  = median(proportion),
      q25     = quantile(proportion, 0.25),
      q75     = quantile(proportion, 0.75),
      .groups = "drop") %>%
    dplyr::mutate(cluster     = cluster,              # <<< cluster identifier
                  statistic_W = mw_res$statistic,     # <<< test statistic
                  p_value     = mw_res$p.value)        # <<< p-value
  
  cat("\nSummary stats — Cluster", cluster, "by disease stage:\n")
  print(summary_stats)
  
  # ── Save CSV ────────────────────────────────────────────────────────────────
  csv_path <- file.path(graphs.dir.out,
                        paste0("Cluster", cluster, "_Freq_vs_Disease_summary.csv"))
  write.csv(summary_stats, csv_path, row.names = FALSE)
  cat("Saved:", basename(csv_path), "\n")
  
  # ── Plot ────────────────────────────────────────────────────────────────────
  p <- ggplot(freq_df, aes(x = disease, y = proportion, fill = disease)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7,
                 linewidth = 0.5, width = 0.4) +
    # geom_dotplot(binaxis  = "y", stackdir = "center",
    #              binwidth = 0.001, dotsize  = 3,
    #              fill     = "grey20", alpha = 0.6) 
    geom_jitter(width   = 0.08,       # <<< horizontal spread — keep small
                size    = 4,          # <<< dot size in mm — ALWAYS consistent
                colour  = "grey30",
                alpha   = 0.6)+
    scale_fill_manual(
      values = c("Stage1" = "#B39DDB",    # light purple
                 "Stage2" = "#80CBC4"),    # seafoam green
      guide  = "none") +
    annotate("text",
             x = 1.5,
             y = max(freq_df$proportion, na.rm = TRUE),
             hjust = 0.5, vjust = -0.5, size = 3.2, colour = "grey30",
             label = sprintf("Mann-Whitney U\np = %.3g", mw_res$p.value)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                       expand = expansion(mult = c(0.05, 0.15))) +
    scale_x_discrete(labels = c("Stage1" = "Stage 1",
                                "Stage2" = "Stage 2")) +
    labs(title    = paste0("Cluster ", cluster, " Frequency by Disease Stage"),
         subtitle = paste0(nrow(freq_df), " donors  |  proportion = cluster ",
                           cluster, " cells / all cells per donor"),
         x        = NULL,
         y        = paste0("Cluster ", cluster, " Proportion")) +
    theme_classic(base_size = 13) +
    theme(plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9, colour = "grey40"),
          axis.text     = element_text(size = 12),
          axis.title    = element_text(size = 13))
  
  print(p)
  
  ggsave(paste0("Cluster", cluster, "_Freq_vs_Disease.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 5, height = 6, units = "in", dpi = 300)
}

# ── Run for each cluster ──────────────────────────────────────────────────────
plot_cluster_vs_disease("4",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_disease("6",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_disease("7",  ClusterFreqByDonor, seurat.obj, graphs.dir.out)
plot_cluster_vs_disease("10", ClusterFreqByDonor, seurat.obj, graphs.dir.out)

#FIGURE 1G and SUPP FIGURE S5C

#LEB to try to compare cluster_sortpop freq differences with disease stage

# ── Parameterized function — seurat_clusters_sortpop frequency by disease stage ─
plot_sortpop_cluster_vs_disease <- function(cluster_sortpop, seurat.obj,
                                            graphs.dir.out) {
  
  # ── Calculate proportion from metadata ─────────────────────────────────────
  meta <- seurat.obj@meta.data %>%
    dplyr::select(donor, disease, seurat_clusters_sortpop) %>%
    dplyr::filter(disease %in% c("Stage1", "Stage2"))
  
  # Total cells per donor (all cells, regardless of sort population)
  total_per_donor <- meta %>%
    dplyr::group_by(donor) %>%
    dplyr::summarise(total_cells = dplyr::n(), .groups = "drop")
  
  # Cells matching the target cluster_sortpop per donor
  cluster_per_donor <- meta %>%
    dplyr::filter(seurat_clusters_sortpop == cluster_sortpop) %>%
    dplyr::group_by(donor) %>%
    dplyr::summarise(cluster_cells = dplyr::n(), .groups = "drop")
  
  # Combine and calculate proportion
  freq_df <- total_per_donor %>%
    dplyr::left_join(cluster_per_donor, by = "donor") %>%
    dplyr::mutate(cluster_cells = tidyr::replace_na(cluster_cells, 0),
                  proportion    = cluster_cells / total_cells) %>%
    dplyr::left_join(meta %>% dplyr::select(donor, disease) %>% dplyr::distinct(),
                     by = "donor") %>%
    dplyr::filter(disease %in% c("Stage1", "Stage2"))
  
  cat("\nCluster-SortPop", cluster_sortpop, "— disease breakdown:\n")
  print(table(freq_df$disease))
  
  # ── Mann-Whitney U test ─────────────────────────────────────────────────────
  stage1_freq <- freq_df$proportion[freq_df$disease == "Stage1"]
  stage2_freq <- freq_df$proportion[freq_df$disease == "Stage2"]
  
  mw_res <- wilcox.test(stage1_freq, stage2_freq, paired = FALSE)
  cat("\nMann-Whitney U — Stage1 vs Stage2,", cluster_sortpop, "frequency:\n")
  print(mw_res)
  
  # ── Summary stats ───────────────────────────────────────────────────────────
  summary_stats <- freq_df %>%
    dplyr::group_by(disease) %>%
    dplyr::summarise(n       = dplyr::n(),
                     mean    = mean(proportion),
                     median  = median(proportion),
                     q25     = quantile(proportion, 0.25),
                     q75     = quantile(proportion, 0.75),
                     .groups = "drop") %>%
    dplyr::mutate(cluster_sortpop = cluster_sortpop,
                  statistic_W     = mw_res$statistic,
                  p_value         = mw_res$p.value)
  
  cat("\nSummary stats —", cluster_sortpop, "by disease stage:\n")
  print(summary_stats)
  
  # ── Save CSV ────────────────────────────────────────────────────────────────
  safe_name <- gsub("/", "-", cluster_sortpop)   # avoid path issues
  csv_path  <- file.path(graphs.dir.out,
                         paste0("Cluster", safe_name,
                                "_Freq_vs_Disease_summary.csv"))
  write.csv(summary_stats, csv_path, row.names = FALSE)
  cat("Saved:", basename(csv_path), "\n")
  
  # ── Plot ────────────────────────────────────────────────────────────────────
  p <- ggplot(freq_df, aes(x = disease, y = proportion, fill = disease)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7,
                 linewidth = 0.5, width = 0.4) +
    geom_jitter(width  = 0.08,
                size   = 4,
                colour = "grey30",
                alpha  = 0.6) +
    scale_fill_manual(
      values = c("Stage1" = "#B39DDB",
                 "Stage2" = "#80CBC4"),
      guide  = "none") +
    annotate("text",
             x     = 1.5,
             y     = max(freq_df$proportion, na.rm = TRUE),
             hjust = 0.5, vjust = -0.5, size = 3.2, colour = "grey30",
             label = sprintf("Mann-Whitney U\np = %.3g", mw_res$p.value)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                       expand = expansion(mult = c(0.05, 0.15))) +
    scale_x_discrete(labels = c("Stage1" = "Stage 1",
                                "Stage2" = "Stage 2")) +
    labs(title    = paste0(cluster_sortpop, " Frequency by Disease Stage"),
         subtitle = paste0(nrow(freq_df), " donors  |  proportion = ",
                           cluster_sortpop, " cells / all cells per donor"),
         x        = NULL,
         y        = paste0(cluster_sortpop, " Proportion")) +
    theme_classic(base_size = 13) +
    theme(plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9, colour = "grey40"),
          axis.text     = element_text(size = 12),
          axis.title    = element_text(size = 13))
  
  print(p)
  
  ggsave(paste0("Cluster", safe_name, "_Freq_vs_Disease.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 5, height = 6, units = "in", dpi = 300)
}

# ── Run for each cluster_sortpop ──────────────────────────────────────────────
plot_sortpop_cluster_vs_disease("4_P5", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("4_P6", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("4_P8", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("4_P9", seurat.obj, graphs.dir.out)

plot_sortpop_cluster_vs_disease("6_P5", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("6_P6", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("6_P8", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("6_P9", seurat.obj, graphs.dir.out)

plot_sortpop_cluster_vs_disease("7_P5", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("7_P6", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("7_P8", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("7_P9", seurat.obj, graphs.dir.out)

plot_sortpop_cluster_vs_disease("10_P5", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("10_P6", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("10_P8", seurat.obj, graphs.dir.out)
plot_sortpop_cluster_vs_disease("10_P9", seurat.obj, graphs.dir.out)

#SUPP FIGURE S5B
#now to compare stage 1 vs 2 across sort populations

# ── Parameterized function — SortPop frequency by disease stage ──────────────
plot_sortpop_vs_disease <- function(sort_pop, seurat.obj,
                                    graphs.dir.out) {
  
  # ── Calculate proportion from metadata ─────────────────────────────────────
  meta <- seurat.obj@meta.data %>%
    dplyr::select(donor, disease, SortPop) %>%
    dplyr::filter(disease %in% c("Stage1", "Stage2"))
  
  # Total cells per donor (all cells, regardless of SortPop)
  total_per_donor <- meta %>%
    dplyr::group_by(donor) %>%
    dplyr::summarise(total_cells = dplyr::n(), .groups = "drop")
  
  # Cells matching the target SortPop per donor
  sortpop_per_donor <- meta %>%
    dplyr::filter(SortPop == sort_pop) %>%
    dplyr::group_by(donor) %>%
    dplyr::summarise(sortpop_cells = dplyr::n(), .groups = "drop")
  
  # Combine and calculate proportion
  freq_df <- total_per_donor %>%
    dplyr::left_join(sortpop_per_donor, by = "donor") %>%
    dplyr::mutate(sortpop_cells = tidyr::replace_na(sortpop_cells, 0),
                  proportion    = sortpop_cells / total_cells) %>%
    dplyr::left_join(meta %>% dplyr::select(donor, disease) %>% dplyr::distinct(),
                     by = "donor") %>%
    dplyr::filter(disease %in% c("Stage1", "Stage2"))
  
  cat("\nSortPop", sort_pop, "— disease breakdown:\n")
  print(table(freq_df$disease))
  
  # ── Mann-Whitney U test ─────────────────────────────────────────────────────
  stage1_freq <- freq_df$proportion[freq_df$disease == "Stage1"]
  stage2_freq <- freq_df$proportion[freq_df$disease == "Stage2"]
  
  mw_res <- wilcox.test(stage1_freq, stage2_freq,
                        paired = FALSE,
                        exact  = FALSE)
  cat("\nMann-Whitney U — Stage1 vs Stage2,", sort_pop, "frequency:\n")
  print(mw_res)
  
  # ── Summary stats ───────────────────────────────────────────────────────────
  summary_stats <- freq_df %>%
    dplyr::group_by(disease) %>%
    dplyr::summarise(n = dplyr::n(),
                     mean = mean(proportion),
                     median = median(proportion),
                     q25 = quantile(proportion, 0.25),
                     q75 = quantile(proportion, 0.75),
                     .groups = "drop") %>%
    dplyr::mutate(sort_pop    = sort_pop,
                  statistic_W = mw_res$statistic,
                  p_value     = mw_res$p.value)
  
  cat("\nSummary stats —", sort_pop, "by disease stage:\n")
  print(summary_stats)
  
  # ── Save CSV ────────────────────────────────────────────────────────────────
  csv_path <- file.path(graphs.dir.out,
                        paste0("SortPop_", sort_pop,
                               "_Freq_vs_Disease_summary.csv"))
  write.csv(summary_stats, csv_path, row.names = FALSE)
  cat("Saved:", basename(csv_path), "\n")
  
  # ── Plot ────────────────────────────────────────────────────────────────────
  p <- ggplot(freq_df, aes(x = disease, y = proportion, fill = disease)) +
    geom_boxplot(outlier.shape = NA, alpha = 0.7,
                 linewidth = 0.5, width = 0.4) +
    geom_jitter(width  = 0.08,
                size   = 4,
                colour = "grey30",
                alpha  = 0.6) +
    scale_fill_manual(
      values = c("Stage1" = "#B39DDB",
                 "Stage2" = "#80CBC4"),
      guide  = "none") +
    annotate("text",
             x     = 1.5,
             y     = max(freq_df$proportion, na.rm = TRUE),
             hjust = 0.5, vjust = -0.5, size = 3.2, colour = "grey30",
             label = sprintf("Mann-Whitney U\np = %.3g", mw_res$p.value)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 0.1),
                       expand = expansion(mult = c(0.05, 0.15))) +
    scale_x_discrete(labels = c("Stage1" = "Stage 1",
                                "Stage2" = "Stage 2")) +
    labs(title = paste0(sort_pop, " Frequency by Disease Stage"),
         subtitle = paste0(nrow(freq_df), " donors  |  proportion = ",
                           sort_pop, " cells / all cells per donor"),
         x = NULL,
         y = paste0(sort_pop, " Proportion")) +
    theme_classic(base_size = 13) +
    theme(plot.title = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 9, colour = "grey40"),
          axis.text = element_text(size = 12),
          axis.title = element_text(size = 13))
  
  print(p)
  
  ggsave(paste0("SortPop_", sort_pop, "_Freq_vs_Disease.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 5, height = 6, units = "in", dpi = 300)
}

# ── Run for each SortPop ──────────────────────────────────────────────────────
plot_sortpop_vs_disease("P5", seurat.obj, graphs.dir.out)
plot_sortpop_vs_disease("P6", seurat.obj, graphs.dir.out)
plot_sortpop_vs_disease("P8", seurat.obj, graphs.dir.out)
plot_sortpop_vs_disease("P9", seurat.obj, graphs.dir.out)

#SUPP FIGURE S8, cluster_sortpop dot plot of key genes------------------------------------
DefaultAssay(seurat.obj) <- "RNA"

# ── Desired cluster order ─────────────────────────────────────────────────────
cluster.order <- c("2_P5",  "2_P6",  "2_P8",  "2_P9",
                   "5_P5",  "5_P6",  "5_P8",  "5_P9",
                   "13_P5", "13_P6", "13_P8", "13_P9",
                   "17_P5", "17_P6", "17_P8", "17_P9",
                   "0_P5",  "0_P6",  "0_P8",  "0_P9",
                   "1_P5",  "1_P6",  "1_P8",  "1_P9",
                   "3_P5",  "3_P6",  "3_P8",  "3_P9",
                   "8_P5",  "8_P6",  "8_P8",  "8_P9",
                   "16_P5", "16_P6", "16_P8", "16_P9",
                   "4_P5",  "4_P6",  "4_P8",  "4_P9",
                   "7_P5",  "7_P6",  "7_P8",  "7_P9",
                   "10_P5", "10_P6", "10_P8", "10_P9",
                   "6_P5",  "6_P6",  "6_P8",  "6_P9",
                   "11_P5", "11_P6", "11_P8", "11_P9",
                   "14_P5", "14_P6", "14_P8", "14_P9")
  
cluster_col <- "seurat_clusters_sortpop"
min_cells <- 50

# Convert labels to character for reliable matching
cluster_labels <- as.character(
  seurat.obj[[]][[cluster_col]])

# Count cells in each requested cluster
cluster_counts <- table(
  factor(cluster_labels, levels = cluster.order))

print(cluster_counts)

# Keep only requested clusters with at least 50 cells
clusters_to_plot <- names(cluster_counts)[!is.na(cluster_counts) &
                                            cluster_counts >= min_cells]

# Preserve the requested order
clusters_to_plot <- cluster.order[cluster.order %in% clusters_to_plot]
  
cat("Clusters included in DotPlot:\n")
print(clusters_to_plot)

cat("Clusters excluded because they contain fewer than", min_cells, "cells:\n")

excluded_clusters <- cluster.order[!(cluster.order %in% clusters_to_plot)]

print(excluded_clusters)

# ── Create a plotting-only Seurat object ──────────────────────────────────────
# This does not modify seurat.obj
cells_to_plot <- rownames(seurat.obj[[]])[cluster_labels %in% clusters_to_plot]

seurat.plot <- seurat.obj[, cells_to_plot]

# Set the plotting group variable as an ordered factor
seurat.plot[[]][[cluster_col]] <- factor(as.character(seurat.plot[[]][[cluster_col]]),
                                         levels = clusters_to_plot)

# ── DotPlot ────────────────────────────────────────────────────────────────────
marker.dot.plot <- DotPlot(seurat.plot,
                           features = markers.to.plot,
                           assay = "RNA",
                           group.by = cluster_col,
                           dot.scale = 8) +
  scale_x_discrete(drop = FALSE) +
  scale_y_discrete(drop = FALSE) +
  RotatedAxis() +
  labs(x = "seurat_clusters_sortpop",
       y = "Markers")

marker.dot.plot

# Save the marker DotPlot
ggsave(filename = "marker.dot.plot.by.clustersortpopLEB.newgenes.png",
       plot = marker.dot.plot, path = graphs.dir.out, device = "png",
       width = 14, height = 14, units = "in", dpi = 300, bg = "white")

#FIGURE 3B dot plot of atypical B cell associated TF from Zeb2 paper (subsets)-------------------------------------------

markers.to.plot <- c("HOPX", "LITAF", "PLEK", "ZBTB32", "ZEB2",
                     "TFEB", "NR4A2", "NFATC2", "POU2F2", "SREBF2",
                     "TOX2", "JUNB", "TOX", "ZNF331", "BATF",
                     "KLF6", "KLF3", "TFEC", "CREM", "BHLHE40",
                     "ARID3A", "SOX5", "JUN", "JAZF1", "TBX21",
                     "FOXP4", "ARID5A")

DefaultAssay(seurat.obj) <- "RNA"

# ── Define desired order of subset levels ─────────────────────────────────────
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")

# ── Keep only cells whose subset value is in subset.levels ────────────────────
cells.keep <- rownames(seurat.obj@meta.data)[seurat.obj@meta.data$subset %in% subset.levels]
cat("Cells kept:", length(cells.keep), "\n")
cat("Cells dropped:", ncol(seurat.obj) - length(cells.keep), "\n")

seurat.sub <- subset(seurat.obj, cells = cells.keep)

# ── Factor and reorder Idents on the subsetted object ─────────────────────────
seurat.sub@meta.data$subset <- factor(seurat.sub@meta.data$subset,
                                      levels = subset.levels)
Idents(seurat.sub) <- "subset"

# Confirm levels are correct
print(levels(Idents(seurat.sub)))
print(table(Idents(seurat.sub)))

# ── Dot plot ───────────────────────────────────────────────────────────────────
DefaultAssay(seurat.sub) <- "RNA"

marker.dot.plot.subset <- DotPlot(seurat.sub,
                                  features  = markers.to.plot,
                                  assay     = "RNA",
                                  dot.scale = 8) +
  RotatedAxis() +
  scale_x_discrete(labels = c("dn2" = "DN2",
                              "atyp4" = "Atypical 4",
                              "atyp7" = "Atypical 7",
                              "atyp10" = "Atypical 10",
                              "mem_classic" = "Classical")) +
  labs(title = "TF / LEB Marker Expression by Subset") +
  theme(axis.text.x  = element_text(size = 11, angle = 45, hjust = 1),
        axis.text.y  = element_text(size = 11),
        plot.title   = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 10),
        legend.text  = element_text(size = 9))

marker.dot.plot.subset

ggsave("subset.TF.LEB.subset.marker.dot.plot.png",
  plot = marker.dot.plot.subset, path = id_heatmaps.dir.out,
  device = "png", width  = 18, # wider to accommodate 9 identities on y-axis
  height = 7, units = "in", dpi = 300)

#FIGURE 4A dot plot of atypical B cell associated TF (cluster_sortpop)----------------------------------------

#excluding 8_P8 bc less than 50 cells
#list of genes from Zeb2 paper - seurat_clusters_sortpop groups

markers.to.plot <- c("HOPX", "LITAF", "PLEK", "ZBTB32", "ZEB2",
                     "TFEB", "NR4A2", "NFATC2", "POU2F2", "SREBF2",
                     "TOX2", "JUNB", "TOX", "ZNF331", "BATF",
                     "KLF6", "KLF3", "TFEC", "CREM", "BHLHE40",
                     "ARID3A", "SOX5", "JUN", "JAZF1", "TBX21",
                     "FOXP4", "ARID5A")

DefaultAssay(seurat.obj) <- "RNA"

# ── Set identity column ────────────────────────────────────────────────────────
Idents(seurat.obj) <- "seurat_clusters_sortpop"

# ── Define desired level order ─────────────────────────────────────────────────
clusters.sortpop.levels <- c("6_P5",  "6_P6",  "6_P8",  "6_P9",
                             "4_P5",  "4_P6",  "4_P8",  "4_P9",
                             "7_P5",  "7_P6",  "7_P8",  "7_P9",
                             "10_P5", "10_P6", "10_P9")

# ── Drop cells whose identity is NOT in the level list ─────────────────────────
cells.keep <- rownames(seurat.obj@meta.data)[
  seurat.obj@meta.data$seurat_clusters_sortpop %in% clusters.sortpop.levels]

cat("Cells kept:", length(cells.keep), "\n")
cat("Cells dropped:", ncol(seurat.obj) - length(cells.keep), "\n")

seurat.sub <- subset(seurat.obj, cells = cells.keep)

# ── Factor and reorder Idents on the subsetted object ─────────────────────────
seurat.sub@meta.data$seurat_clusters_sortpop <- factor(
  seurat.sub@meta.data$seurat_clusters_sortpop,
  levels = clusters.sortpop.levels)

Idents(seurat.sub) <- "seurat_clusters_sortpop"

# Confirm all levels are present and correctly ordered
print(levels(Idents(seurat.sub)))
print(table(Idents(seurat.sub)))

# ── Dot plot ───────────────────────────────────────────────────────────────────
DefaultAssay(seurat.sub) <- "RNA"

marker.dot.plot <- DotPlot(seurat.sub,
                           features  = markers.to.plot,
                           assay     = "RNA",
                           dot.scale = 8) +
  RotatedAxis() +
  labs(title = "TF / LEB Marker Expression by Cluster (seurat_clusters_sortpop)") +
  theme(axis.text.x  = element_text(size = 11, angle = 45, hjust = 1),
        axis.text.y  = element_text(size = 11),
        plot.title   = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 10),
        legend.text  = element_text(size = 9))

marker.dot.plot

ggsave( "seurat_clusters_sortpop.TF.LEB.noIg.marker.dot.plot.png",
  plot = marker.dot.plot, path = id_heatmaps.dir.out, device = "png",
  width = 18, height = 8, units = "in", dpi = 300)

#SUPP FIGURE S17A and S17B VH and VL gene usage stacked bar chart for atypical 
#and classical memory subsets----------------------------

# ── 2. Define memory subsets of interest ──────────────────────────────────────
memory_subsets <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")

# ── 3. Build dataframe ────────────────────────────────────────────────────────
vh_vl_stats_df <- data.frame(subset = seurat.obj@meta.data[["subset"]],
                             donor = seurat.obj@meta.data[["donor"]],
                             seurat_clusters = seurat.obj@meta.data[["seurat_clusters"]],
                             VH.geneID = seurat.obj@meta.data[["VH.geneID"]],
                             VL.geneID = seurat.obj@meta.data[["VL.geneID"]])

# Filter to memory subsets only
vh_vl_stats_df <- vh_vl_stats_df %>%
  filter(subset %in% memory_subsets)

# Remove allelic includers and NAs
vh_stats_df <- vh_vl_stats_df %>%
  filter(VH.geneID != "allelic_includer",
         !is.na(VH.geneID),
         VH.geneID != "")

vl_stats_df <- vh_vl_stats_df %>%
  filter(VL.geneID != "allelic_includer",
         !is.na(VL.geneID),
         VL.geneID != "")

# ── 4. VH frequency by subset ─────────────────────────────────────────────────
VHFreqBySubset <- vh_stats_df %>%
  group_by(subset, VH.geneID) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(subset) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# Fix factor levels to match the new split atyp labels
VHFreqBySubset$subset <- factor(VHFreqBySubset$subset,
                                levels = memory_subsets)

# ── 5. VH stacked bar chart ───────────────────────────────────────────────────
p_vh_subset <- ggplot(VHFreqBySubset,
                      aes(fill = VH.geneID, y = proportion, x = subset)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_x_discrete(labels = c("dn2" = "DN2",
                              "atyp4" = "Atypical\nCluster 4",
                              "atyp7" = "Atypical\nCluster 7",
                              "atyp10" = "Atypical\nCluster 10",
                              "mem_classic" = "Classical\nMemory")) +
  labs(title = "VH Gene Usage by Memory Subset",
       x     = "Memory Subset",
       y     = "Proportion",
       fill  = "VH Gene") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x  = element_text(size = 12),
        axis.text.y  = element_text(size = 12),
        axis.title   = element_text(size = 14, face = "bold"),
        plot.title   = element_text(size = 16, face = "bold"),
        legend.text  = element_text(size = 8),
        legend.title = element_text(size = 10, face = "bold"))

print(p_vh_subset)

ggsave("VHgeneID_StackedBar_by_MemorySubset_LEB.png",
       plot = p_vh_subset, path   = graphs.dir.out, device = "png",
       width  = 8, height = 6, units = "in", dpi = 300)

# ── 6. VL frequency by subset ─────────────────────────────────────────────────
VLFreqBySubset <- vl_stats_df %>%
  group_by(subset, VL.geneID) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(subset) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

VLFreqBySubset$subset <- factor(VLFreqBySubset$subset,
                                levels = memory_subsets)

# ── 7. VL stacked bar chart ───────────────────────────────────────────────────
p_vl_subset <- ggplot(VLFreqBySubset,
                      aes(fill = VL.geneID, y = proportion, x = subset)) +
  geom_bar(position = "fill", stat = "identity") +
  scale_x_discrete(labels = c("dn2" = "DN2",
                              "atyp4" = "Atypical\nCluster 4",
                              "atyp7" = "Atypical\nCluster 7",
                              "atyp10" = "Atypical\nCluster 10",
                              "mem_classic" = "Classical\nMemory")) +
  labs(title = "VL Gene Usage by Memory Subset",
       x = "Memory Subset",
       y = "Proportion",
       fill = "VL Gene") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x  = element_text(size = 12),
        axis.text.y  = element_text(size = 12),
        axis.title   = element_text(size = 14, face = "bold"),
        plot.title   = element_text(size = 16, face = "bold"),
        legend.text  = element_text(size = 8),
        legend.title = element_text(size = 10, face = "bold"))

print(p_vl_subset)

ggsave("VLgeneID_StackedBar_by_MemorySubset_LEB.png",
       plot = p_vl_subset, path = graphs.dir.out, device = "png",
       width  = 9, height = 6, units = "in", dpi = 300)

#SUPP FIGURE S17C V gene enriched or depleted---------------------------------------

# ---------------------------------------------------------------------------
# SELF-CONTAINED: builds clonotype-level data from seurat.obj, then plots
# volcano of V gene enrichment per memory subset.
# Requires only: seurat.obj, graphs.dir.out
# ---------------------------------------------------------------------------

set.seed(1234)

# ---- CONFIG ---------------------------------------------------------------
collapse_scope        <- "within_subset"  # or "global"
na_clonotype_handling <- "singleton"      # or "drop"
min_clones_pooled     <- 5
pseudo_pct            <- 0.25
alpha                 <- 0.05
lfc_line              <- 1
label_n               <- 10
bh_scope              <- "within_chain"   # or "within_subset"
# ---------------------------------------------------------------------------

subset_params <- list(mem_classic = list(label = "Classical", color = "#529EFF"),
                      atyp4 = list(label = "Atypical_4", color = "#00BBDB"),
                      atyp7 = list(label = "Atypical_7", color = "#00D4A1"),
                      atyp10 = list(label = "Atypical_10", color = "#9B8EFF"),
                      dn2  = list(label = "DN2", color = "#00BA42"))
  
memory_subsets   <- names(subset_params)
subset_label_map <- vapply(subset_params, `[[`, character(1), "label")
subset_levels    <- unname(subset_label_map)
subset_colors    <- setNames(vapply(subset_params, `[[`, character(1), "color"),
                             subset_levels)

modal_value <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  names(sort(table(x), decreasing = TRUE))[1]
}

# ── STEP 1: sanity-check the metadata columns exist ────────────────────────
required_cols <- c("subset", "clonotype_id", "VH.geneID", "VL.geneID")
md_cols <- colnames(seurat.obj@meta.data)
missing_cols <- setdiff(required_cols, md_cols)

if (length(missing_cols) > 0) {
  stop("Missing metadata column(s): ", paste(missing_cols, collapse = ", "),
       "\nAvailable columns:\n  ", paste(md_cols, collapse = ", "))
}

# ── STEP 2: cell-level data ───────────────────────────────────────────────
vdj_cells <- seurat.obj@meta.data %>%
  rownames_to_column("cell_id") %>%
  filter(.data$subset %in% memory_subsets) %>%
  filter(!is.na(VH.geneID), VH.geneID != "", VH.geneID != "allelic_includer",
         !is.na(VL.geneID), VL.geneID != "", VL.geneID != "allelic_includer") %>%
  select(cell_id, subset, clonotype_id, VH.geneID, VL.geneID) %>%
  mutate(subset_label = dplyr::recode(.data$subset, !!!as.list(subset_label_map)),
         subset_label = factor(subset_label, levels = subset_levels),
         clonotype_id = as.character(clonotype_id),
         clonotype_id = ifelse(clonotype_id %in% c("", "NA", "None", "NULL"),
                               NA_character_, clonotype_id))

if (nrow(vdj_cells) == 0) {
  stop("No cells passed filtering. Check that seurat.obj$subset contains: ",
       paste(memory_subsets, collapse = ", "),
       "\nObserved values: ",
       paste(head(unique(seurat.obj@meta.data$subset), 20), collapse = ", "))
}

message("Cells with paired VH/VL: ", nrow(vdj_cells),
        " | missing clonotype_id: ", sum(is.na(vdj_cells$clonotype_id)))

if (na_clonotype_handling == "drop") {
  vdj_cells <- filter(vdj_cells, !is.na(clonotype_id))
} else {
  vdj_cells <- mutate(vdj_cells,
                      clonotype_id = ifelse(is.na(clonotype_id),
                                            paste0("unassigned_", cell_id), clonotype_id))
}

# ── STEP 3: collapse to one row per clonotype ─────────────────────────────
if (collapse_scope == "within_subset") {
  
  vdj_clones <- vdj_cells %>%
    group_by(subset_label, clonotype_id) %>%
    summarise(VH.geneID = modal_value(VH.geneID),
              VL.geneID = modal_value(VL.geneID),
              n_cells_in_clone = n(), .groups = "drop")
  
} else if (collapse_scope == "global") {
  
  clone_subset <- vdj_cells %>%
    count(clonotype_id, subset_label, name = "n") %>%
    group_by(clonotype_id) %>%
    mutate(n_subsets_spanned = n_distinct(subset_label)) %>%
    slice_max(n, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    select(clonotype_id, subset_label, n_subsets_spanned)
  
  vdj_clones <- vdj_cells %>%
    group_by(clonotype_id) %>%
    summarise(VH.geneID = modal_value(VH.geneID),
              VL.geneID = modal_value(VL.geneID),
              n_cells_in_clone = n(), .groups = "drop") %>%
    left_join(clone_subset, by = "clonotype_id")
} else {
  stop("collapse_scope must be 'within_subset' or 'global'")
}

vdj_clones <- vdj_clones %>%
  filter(!is.na(VH.geneID), !is.na(VL.geneID)) %>%
  mutate(subset_label = factor(subset_label, levels = subset_levels))

clone_n <- count(vdj_clones, subset_label, name = "n_clones")
print(clone_n)

if (nrow(vdj_clones) == 0) stop("Collapse produced zero clonotypes.")
if (any(clone_n$n_clones < 30))
  warning("Subset(s) with <30 clones — volcano results will be unstable there.")

# ── STEP 4: per-(subset, gene) 2x2 Fisher tests ───────────────────────────
volcano_tests <- function(data, gene_col, chain_label,
                          min_n = min_clones_pooled, pseudo = pseudo_pct) {
  dat <- data %>%
    select(subset_label, gene = all_of(gene_col)) %>%
    filter(!is.na(gene), gene != "") %>%
    mutate(subset_label = droplevels(factor(subset_label, levels = subset_levels)))
  
  keep <- dat %>% count(gene, name = "n") %>% filter(n >= min_n) %>% pull(gene)
  dat  <- filter(dat, gene %in% keep)
  
  if (nrow(dat) == 0)
    stop("No genes reached min_clones_pooled = ", min_n, " for ", chain_label)
  
  N <- nrow(dat)
  gene_tot <- count(dat, gene, name = "gene_total")
  sub_tot <- count(dat, subset_label, name = "sub_total")
  
  dat %>%
    count(subset_label, gene, name = "n_in") %>%
    complete(subset_label, gene, fill = list(n_in = 0)) %>%
    left_join(gene_tot, by = "gene") %>%
    left_join(sub_tot,  by = "subset_label") %>%
    mutate(n_in_other   = sub_total - n_in,
           n_out        = gene_total - n_in,
           n_out_other  = N - sub_total - (gene_total - n_in)) %>%
    mutate(fit = pmap(list(n_in, n_in_other, n_out, n_out_other),
                      function(a, b, c, d) {
                        ft <- fisher.test(matrix(c(a, b, c, d), nrow = 2,
                                                 byrow = TRUE))
                        tibble(p_fisher = ft$p.value,
                               or_cmle  = unname(ft$estimate),
                               ci_lo    = ft$conf.int[1],
                               ci_hi    = ft$conf.int[2])
                      })) %>%
    unnest(fit) %>%
    mutate(chain = chain_label,
           n_clones_in_subset = n_in,
           pct_subset = 100 * n_in / (n_in + n_in_other),
           pct_rest = 100 * n_out / (n_out + n_out_other),
           log2fc = log2((pct_subset + pseudo) / (pct_rest + pseudo)),
           or_haldane = ((n_in + 0.5) * (n_out_other + 0.5)) /
             ((n_in_other + 0.5) * (n_out + 0.5))) %>%
    select(chain, subset_label, gene, n_clones_in_subset, sub_total, gene_total,
           pct_subset, pct_rest, log2fc, or_cmle, or_haldane,
           ci_lo, ci_hi, p_fisher)
}

volcano_res <- bind_rows(volcano_tests(vdj_clones, "VH.geneID", "VH"),
                         volcano_tests(vdj_clones, "VL.geneID", "VL")) %>%
  mutate(chain = factor(chain, levels = c("VH", "VL")))

# ── STEP 5: BH correction and classification ──────────────────────────────
group_vars <- if (bh_scope == "within_subset") c("chain", "subset_label") else "chain"

volcano_res <- volcano_res %>%
  group_by(across(all_of(group_vars))) %>%
  mutate(q_value = p.adjust(p_fisher, method = "BH"), n_tests = n()) %>%
  ungroup() %>%
  mutate(neg_log10_q = -log10(q_value),
         sig_class = case_when(
           q_value < alpha & log2fc >=  lfc_line ~ "Enriched (q<0.05, >2-fold)",
           q_value < alpha & log2fc <= -lfc_line ~ "Depleted (q<0.05, >2-fold)",
           q_value < alpha                       ~ "Significant, <2-fold",
           TRUE                                  ~ "Not significant"),
         sig_class = factor(sig_class,
                            levels = c("Enriched (q<0.05, >2-fold)", "Depleted (q<0.05, >2-fold)",
                                       "Significant, <2-fold", "Not significant"))) %>%
  arrange(chain, subset_label, q_value)

print(count(volcano_res, chain, sig_class) %>% as.data.frame())

write.csv(volcano_res,
          paste0(graphs.dir.out, "Stats_5_volcano_perSubset_CLONOTYPE.csv"),
          row.names = FALSE)

# ── STEP 6: figure ────────────────────────────────────────────────────────
label_df <- volcano_res %>%
  filter(q_value < alpha) %>%
  group_by(chain, subset_label) %>%
  slice_min(q_value, n = label_n, with_ties = FALSE) %>%
  ungroup() %>%
  distinct(chain, subset_label, gene, .keep_all = TRUE)

sig_cols <- c("Enriched (q<0.05, >2-fold)" = "#B2182B",
              "Depleted (q<0.05, >2-fold)" = "#2166AC",
              "Significant, <2-fold"       = "#F4A582",
              "Not significant"            = "grey75")

x_lim <- max(abs(volcano_res$log2fc), na.rm = TRUE) * 1.05

p_volcano <- ggplot(volcano_res, aes(log2fc, neg_log10_q)) +
  geom_hline(yintercept = -log10(alpha), linetype = 2, colour = "grey45") +
  geom_vline(xintercept = c(-lfc_line, lfc_line), linetype = 3, colour = "grey60") +
  geom_vline(xintercept = 0, colour = "grey30", linewidth = 0.35) +
  geom_point(aes(fill = sig_class, size = pct_subset),
             shape = 21, colour = "grey25", alpha = 0.9) +
  geom_text_repel(data = label_df, aes(label = gene), size = 4.5,
                  min.segment.length = 0, segment.colour = "grey55",
                  max.overlaps = 30, seed = 1234) +
  facet_grid(chain ~ subset_label, scales = "free_y") +
  scale_fill_manual(values = sig_cols, name = NULL, drop = FALSE) +
  scale_size_continuous(range = c(1, 6.5), name = "% of clones") +
  scale_x_continuous(limits = c(-x_lim, x_lim)) +
  guides(fill = guide_legend(override.aes = list(size = 4), nrow = 2)) +
  labs(title = "V gene enrichment per memory subset (clonotype-level)",
       subtitle = "Each gene in each subset tested against all other subsets pooled (2x2 Fisher)",
       x = expression(log[2]~"(% in subset / % in others)"),
       y = expression(-log[10]~"BH q-value"),
       caption = paste0("Genes with \u2265", min_clones_pooled,
                        " clonotypes pooled; pseudocount ", pseudo_pct, " pp. ",
                        "BH applied ", sub("_", " ", bh_scope), ".")) +
  theme_bw(base_size = 11) +
  theme(strip.text = element_text(face = "bold", size = 9),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 14),
        plot.caption = element_text(hjust = 0, size = 7.5, colour = "grey25"),
        plot.caption.position = "plot")

ggsave(paste0(graphs.dir.out, "Volcano_VH_VL_perSubset_CLONOTYPE.png"),
       plot = p_volcano, width = 17, height = 9.5, units = "in", dpi = 300)

volcano_hits <- volcano_res %>%
  filter(q_value < alpha) %>%
  transmute(chain, subset_label, gene, n_clones_in_subset,
            pct_subset = round(pct_subset, 2), pct_rest = round(pct_rest, 2),
            log2fc = round(log2fc, 3), fold = round(2^log2fc, 2),
            or_haldane = round(or_haldane, 2),
            ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2),
            p_fisher, q_value, sig_class)

write.csv(volcano_hits,
          paste0(graphs.dir.out, "Stats_6_volcano_significantHits.csv"),
          row.names = FALSE)

message("Done. ", nrow(volcano_hits), " significant hits. Output: ", graphs.dir.out)

#SUPP FIGURE S16A isotype stacked bar chart per cluster

# ===== STACKED BAR CHART: Isotype by CLUSTER =====, LMC, old version, but still use code to generate sortpop cluster identities 

# Prepare data
isotype_cluster_data <- seurat.obj@meta.data %>%
  filter(!is.na(seurat_clusters), !is.na(isotype.IgH)) %>%
  filter(isotype.IgH %in% color.vh.isotype.df$levels) %>%
  group_by(seurat_clusters, isotype.IgH) %>%
  summarise(count = n()) %>%
  group_by(seurat_clusters) %>%
  mutate(proportion = count / sum(count))

# Reorder factors
cluster.levels.char <- as.character(cluster.levels)
isotype_cluster_data$seurat_clusters <- factor(isotype_cluster_data$seurat_clusters, 
                                               levels = cluster.levels.char)
isotype_cluster_data$isotype.IgH <- factor(isotype_cluster_data$isotype.IgH, 
                                           levels = color.vh.isotype.df$levels)

# Create stacked bar plot
p_isotype_cluster <- ggplot(isotype_cluster_data, 
                            aes(x = seurat_clusters, y = proportion, fill = isotype.IgH)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  scale_fill_manual(values = setNames(color.vh.isotype.df$colors, 
                                      color.vh.isotype.df$levels),
                    name = "Isotype") +
  labs(title = "Isotype Distribution by Cluster",
       x = "Cluster",
       y = "Proportion") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y = element_text(size = 12),
        axis.title = element_text(size = 14, face = "bold"),
        plot.title = element_text(size = 16, face = "bold"),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text = element_text(size = 10))

p_isotype_cluster

ggsave("Isotype_by_cluster_stacked_bar.png", 
       plot = p_isotype_cluster,
       path = graphs.dir.out,
       device = "png",
       width = 10,
       height = 6,
       units = "in",
       dpi = 300)

#FIGURE 5A isotype stacked bar chart per cluster_sortpop

# ===== STACKED BAR CHART: Isotype by seurat_clusters_sortpop =====
# Only clusters with >= 50 cells are included

# ---------------------------
# Custom cluster order
# ---------------------------
#custom_cluster_order <- c(2, 5, 13, 17, 0, 1, 3, 8, 16, 4, 7, 10, 6, 11, 14)
custom_cluster_order <- as.vector(t(outer(c(2, 5, 13, 17, 0, 1, 3, 8, 16, 4, 7, 10, 6, 11, 14),
                                          c("P5", "P6", "P8", "P9"),
                                          FUN = function(n, p) paste(n, p, sep = "_"))))
# ---------------------------
# Identify clusters with >= 50 cells
# ---------------------------
clusters_min50 <- seurat.obj@meta.data %>%
  filter(!is.na(seurat_clusters_sortpop)) %>%
  count(seurat_clusters_sortpop) %>%
  filter(n >= 50) %>%
  pull(seurat_clusters_sortpop)

# Keep only clusters that exist AND passed the >= 50 threshold, preserving custom order
clusters_ordered <- custom_cluster_order[custom_cluster_order %in% clusters_min50]

cat("Clusters with >= 50 cells in custom order (n =", length(clusters_ordered), "):\n")
print(clusters_ordered)

# ---------------------------
# Prepare data
# ---------------------------
isotype_scs_data <- seurat.obj@meta.data %>%
  filter(!is.na(seurat_clusters_sortpop), !is.na(isotype.IgH)) %>%
  filter(seurat_clusters_sortpop %in% clusters_ordered) %>%
  filter(isotype.IgH %in% color.vh.isotype.df$levels) %>%
  group_by(seurat_clusters_sortpop, isotype.IgH) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(seurat_clusters_sortpop) %>%
  mutate(proportion = count / sum(count)) %>%
  ungroup()

# ---------------------------
# Reorder factors
# ---------------------------
isotype_scs_data$seurat_clusters_sortpop <- factor(isotype_scs_data$seurat_clusters_sortpop,
                                                   levels = clusters_ordered)
isotype_scs_data$isotype.IgH <- factor(isotype_scs_data$isotype.IgH,
                                       levels = color.vh.isotype.df$levels)

# ---------------------------
# Confirm cell counts per group before plotting
# ---------------------------
print(isotype_scs_data %>%
        group_by(seurat_clusters_sortpop) %>%
        summarise(total_cells = sum(count)))

# ---------------------------
# Plot
# ---------------------------
p_isotype_scs <- ggplot(isotype_scs_data,
                        aes(x = seurat_clusters_sortpop,
                            y = proportion,
                            fill = isotype.IgH)) +
  geom_bar(stat = "identity", position = "stack", width = 0.8) +
  scale_fill_manual(values = setNames(color.vh.isotype.df$colors,
                                      color.vh.isotype.df$levels),
                    name = "Isotype") +
  labs(title = "Isotype Distribution by Seurat Cluster Sort Pop",
       subtitle = paste0("Only clusters with \u2265 50 cells shown (n = ",
                         length(clusters_ordered), " clusters)"),
       x = "Cluster",
       y = "Proportion") +
  scale_y_continuous(expand = c(0, 0)) +
  theme_classic() +
  theme(axis.text.x  = element_text(angle = 45, hjust = 1, size = 12),
        axis.text.y  = element_text(size = 12),
        axis.title   = element_text(size = 14, face = "bold"),
        plot.title   = element_text(size = 16, face = "bold"),
        plot.subtitle = element_text(size = 12),
        legend.title = element_text(size = 12, face = "bold"),
        legend.text  = element_text(size = 10))

p_isotype_scs

# ---------------------------
# Save plot
# ---------------------------
ggsave("Isotype_by_SeuratClusterSortPop_stacked_bar.png",
       plot = p_isotype_scs, path = graphs.dir.out, device = "png",
       width  = 12, height = 6, units = "in", dpi = 300)

# ---------------------------
# Save summary table
# ---------------------------
isotype_scs_summary <- isotype_scs_data %>%
  select(seurat_clusters_sortpop, isotype.IgH, count, proportion) %>%
  arrange(seurat_clusters_sortpop, desc(proportion))

write.csv(isotype_scs_summary,
          file = paste0(graphs.dir.out, "Isotype_by_SeuratClusterSortPop_summary.csv"),
          row.names = FALSE)

cat("Plot and summary table saved to:", graphs.dir.out, "\n")

#FIGURE 5B % isotype switch across atypical and memory subsets
# ─────────────────────────────────────────────────────────────────────────────
# LEB — % class switching by B cell subset
# Beta-binomial GLMM on counts: uses ALL donors, no complete-block requirement.
# Donor random intercept supplies the pairing; each donor x subset observation
# is weighted by the number of cells it rests on.
# ─────────────────────────────────────────────────────────────────────────────

# ══════════════════════════════════════════════════════════════════════════════
# ANALYSIS SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells  <- 20        # min cells per donor x subset for an observation to be used
subset_col <- "subset"  # metadata column holding subset labels
iso_col    <- "isotype.IgH"

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# ══════════════════════════════════════════════════════════════════════════════
# SUBSETS AND COLOURS
# ══════════════════════════════════════════════════════════════════════════════
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")

# Use subset.colors if already defined upstream; otherwise fall back
if (exists("subset.colors") && all(subset.levels %in% names(subset.colors))) {
  pop_colours <- subset.colors[subset.levels]
} else {
  pop_colours <- c("dn2" = "#00BA42",
                   "atyp4" = "#00BBDB",
                   "atyp7" = "#00D4A1",
                   "atyp10" = "#9B8EFF",
                   "mem_classic" = "#529EFF")
}

# ══════════════════════════════════════════════════════════════════════════════
# PREPARE COUNTS — seurat.obj is NEVER modified
# ══════════════════════════════════════════════════════════════════════════════
cs_counts_all <- seurat.obj@meta.data %>%
  mutate(.pop = as.character(.data[[subset_col]]),
         .iso = as.character(.data[[iso_col]])) %>%
  filter(.pop %in% subset.levels) %>%
  filter(!is.na(.iso), .iso != "", .iso != "allelic_includer") %>%
  transmute(donor,
            pop = factor(.pop, levels = subset.levels),
            switched = !.iso %in% c("IGHM", "IGHD")) %>%
  group_by(donor, pop) %>%
  summarise(n_switched = sum(switched),
            n_total = n(),
            .groups = "drop") %>%
  mutate(n_unswitched = n_total - n_switched,
         prop_switched = 100 * n_switched / n_total,
         included_in_model = n_total >= min_cells)

cat("Donor x subset observations (all):", nrow(cs_counts_all), "\n")
cat("Observations meeting >=", min_cells, "cells:",
    sum(cs_counts_all$included_in_model), "\n")

write.csv(cs_counts_all,
          paste0(graphs.dir.out, "ClassSwitch_subsets_counts_by_donor_ALL.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
fit_ok <- function(mod) {
  !is.null(mod) && isTRUE(mod$sdr$pdHess) && is.finite(logLik(mod))
}

# emmeans response-scale table with version-agnostic column names
tidy_emm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj, type = "response"))
  est <- intersect(c("prob", "response"),             names(s))[1]
  lo  <- intersect(c("asymp.LCL", "lower.CL", "LCL"), names(s))[1]
  hi  <- intersect(c("asymp.UCL", "upper.CL", "UCL"), names(s))[1]
  s$prob_pct <- 100 * s[[est]]
  s$lcl_pct  <- 100 * s[[lo]]
  s$ucl_pct  <- 100 * s[[hi]]
  s
}

star <- function(p) case_when(p <= 0.0001 ~ "****",
                              p <= 0.001  ~ "***",
                              p <= 0.01   ~ "**",
                              p <= 0.05   ~ "*",
                              TRUE        ~ "ns")

# ══════════════════════════════════════════════════════════════════════════════
# 1. MODELLING DATA
# ══════════════════════════════════════════════════════════════════════════════
dat <- cs_counts_all %>%
  filter(n_total >= min_cells) %>%
  mutate(pop = factor(as.character(pop), levels = subset.levels)) %>%
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors = n_distinct(donor),
            total_cells = sum(n_total),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))

cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 2. FIT MODEL — beta-binomial, fallback binomial + obs-level RE
# ══════════════════════════════════════════════════════════════════════════════
dat$obs <- factor(seq_len(nrow(dat)))

m <- tryCatch(glmmTMB(cbind(n_switched, n_unswitched) ~ pop + (1 | donor),
                      family = betabinomial, data = dat),
              error = function(e) { message("Beta-binomial errored: ", e$message); NULL })
model_used <- "betabinomial + (1|donor)"
  
if (!fit_ok(m)) {
  message("Beta-binomial unstable — using binomial + observation-level RE.")
  m <- tryCatch( glmmTMB(cbind(n_switched, n_unswitched) ~ pop + (1 | donor) + (1 | obs),
                         family = binomial, data = dat),
                 error = function(e) { message("Fallback errored: ", e$message); NULL })
  model_used <- "binomial + (1|donor) + (1|obs)"
}
   
if (is.null(m)) stop("Model failed to fit — inspect dat before proceeding.")

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))

# ══════════════════════════════════════════════════════════════════════════════
# 3. OMNIBUS LRT (null model refit explicitly, not via update)
# ══════════════════════════════════════════════════════════════════════════════
m0 <- if (grepl("^binomial", model_used)) {
  glmmTMB(cbind(n_switched, n_unswitched) ~ 1 + (1 | donor) + (1 | obs),
          family = binomial, data = dat)
} else {
  glmmTMB(cbind(n_switched, n_unswitched) ~ 1 + (1 | donor),
          family = betabinomial, data = dat)
}

omnibus <- as.data.frame(anova(m0, m))
omnibus$model <- rownames(omnibus)
p_col     <- grep("^Pr", names(omnibus), value = TRUE)[1]
omnibus_p <- if (length(p_col)) omnibus[[p_col]][2] else NA_real_

cat("\n--- OMNIBUS LRT (effect of B cell subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 4. MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════
emm      <- emmeans(m, ~ pop)
emm_resp <- tidy_emm(emm) %>% left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL % CLASS-SWITCHED ---\n")
print(as.data.frame(emm_resp %>%
                      select(pop, n_donors, total_cells,
                             prob_pct, lcl_pct, ucl_pct)))

pwc_link <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
pwc_or   <- as.data.frame(contrast(emm, "pairwise", adjust = "BH",
                                   type = "response"))

stat_col <- intersect(c("z.ratio", "t.ratio"), names(pwc_link))[1]

pwc <- pwc_link %>%
  select(contrast, estimate_logOR = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  left_join(pwc_or %>% select(contrast,
                              odds.ratio = any_of(c("odds.ratio", "ratio"))),
            by = "contrast") %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"),
           sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = star(p.adj)) %>%
  arrange(p.adj)

cat("\nSignificant contrasts (BH p.adj < 0.05):",
    sum(pwc$p.adj < 0.05), "of", nrow(pwc), "\n")
print(as.data.frame(pwc))

# ══════════════════════════════════════════════════════════════════════════════
# 5. FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
# bracket spacing shrinks if many contrasts are significant (up to 10 possible)
n_sig <- sum(pwc$p.adj < 0.05)
step  <- if (n_sig > 6) 5 else 7

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = 104 + step * seq_len(n()))

y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else 105

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = prop_switched)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_total), width = 0.15, alpha = 0.75,
              colour = "grey15") +
  geom_errorbar(data = emm_resp,
                aes(x = pop, ymin = lcl_pct, ymax = ucl_pct),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = prob_pct),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name = "Cells", range = c(1.5, 6), trans = "log10", breaks = c(20, 100, 200, 400, 1000, 4000), limits = c(20, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, y_top)) +
  labs(title    = "Class-Switched B Cells by Subset",
       subtitle = sprintf(
         "Beta-binomial GLMM, donor random intercept | %d donors, %d obs (\u2265%d cells) | omnibus LRT p = %s",
         n_distinct(dat$donor), nrow(dat), min_cells,
         format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Diamonds = model-based marginal mean \u00b1 95% CI. Point size = cells sequenced.\nBrackets = BH-adjusted pairwise contrasts across all five subsets.",
       x = "B cell subset (n donors)",
       y = "% Class-Switched (IgG/IgA/IgE)") +
  theme_classic() +
  theme(axis.text.x     = element_text(size = 11),
        axis.text.y     = element_text(size = 12),
        axis.title      = element_text(size = 13, face = "bold"),
        plot.title      = element_text(size = 15, face = "bold"),
        plot.subtitle   = element_text(size = 9),
        plot.caption    = element_text(size = 8, hjust = 0),
        legend.position = "right")

print(p)

ggsave("ClassSwitch_subsets_GLMM_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 6.5, units = "in", dpi = 300)

# ══════════════════════════════════════════════════════════════════════════════
# 6. DIAGNOSTICS
# ══════════════════════════════════════════════════════════════════════════════
if (requireNamespace("DHARMa", quietly = TRUE)) {
  tryCatch({
    sim_res <- DHARMa::simulateResiduals(m, n = 1000)
    png(paste0(graphs.dir.out, "ClassSwitch_subsets_GLMM_DHARMa.png"),
        width = 10, height = 5, units = "in", res = 300)
    plot(sim_res); dev.off()
    cat("\n--- DHARMa tests ---\n")
    print(DHARMa::testDispersion(sim_res, plot = FALSE))
    print(DHARMa::testUniformity(sim_res, plot = FALSE))
  }, error = function(e) message("DHARMa failed: ", e$message))
}

# ══════════════════════════════════════════════════════════════════════════════
# 7. OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "ClassSwitch_subsets_")

write.csv(omnibus,  paste0(pre, "omnibusLRT.csv"),    row.names = FALSE)
write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)

write.csv(as.data.frame(summary(m)$coefficients$cond) %>% rownames_to_column("term"),
          paste0(pre, "coefficients.csv"), row.names = FALSE)

write.csv(dat %>% select(-obs), paste0(pre, "counts_by_donor_USED.csv"),
          row.names = FALSE)

write.csv(
  dat %>% group_by(pop) %>%
    summarise(n_donors        = n_distinct(donor),
              total_cells     = sum(n_total),
              median_cells    = median(n_total),
              mean_switched   = mean(prop_switched),
              sd_switched     = sd(prop_switched),
              sem_switched    = sd(prop_switched) / sqrt(n()),
              median_switched = median(prop_switched),
              q25_switched    = quantile(prop_switched, .25),
              q75_switched    = quantile(prop_switched, .75),
              min_switched    = min(prop_switched),
              max_switched    = max(prop_switched),
              .groups = "drop"),
  paste0(pre, "observed_summary_stats.csv"), row.names = FALSE)

donor_sd <- tryCatch(sqrt(as.numeric(VarCorr(m)$cond$donor)[1]),
                     error = function(e) NA_real_)

info <- data.frame(
  analysis           = "ClassSwitch_by_subset",
  subsets            = paste(subset.levels, collapse = "; "),
  model              = model_used,
  formula            = paste(deparse(formula(m)), collapse = " "),
  min_cells_per_obs  = min_cells,
  n_donors           = n_distinct(dat$donor),
  n_observations     = nrow(dat),
  n_subsets_modelled = n_distinct(dat$pop),
  total_cells        = sum(dat$n_total),
  omnibus_p          = omnibus_p,
  n_comparisons      = nrow(pwc),
  n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
  donor_SD_logit     = donor_sd)
write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# FINAL REPORT
# ══════════════════════════════════════════════════════════════════════════════
cat("\n\n=== CLASS SWITCH SUBSET ANALYSIS COMPLETE ===\n")
print(info %>% select(model, n_donors, n_observations, total_cells,
                      omnibus_p, n_comparisons, n_sig_BH0.05, donor_SD_logit))
cat("Files saved to:", graphs.dir.out, "\n")

#SUPP FIGURES S16B %of IgG and IgA subtypes by atypical and memory subsets

# ─────────────────────────────────────────────────────────────────────────────
# % isotype (loop) by B cell subset
# Beta-binomial GLMM on donor-level counts (donor random intercept),
# with fallback binomial + observation-level RE if needed.
#
# Uses complete() within donor x subset so that:
#   - donor has cells in subset but 0 of isotype -> proportion = 0 (kept)
#   - donor has 0 cells in subset                -> proportion = NA (excluded)
# ─────────────────────────────────────────────────────────────────────────────

# ══════════════════════════════════════════════════════════════════════════════
# SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells     <- 20
subset_col    <- "subset"
iso_col       <- "isotype.IgH"
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")

# loop targets
isotypes_interest <- c("IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGHA2")

# isotypes used for denominators when building totals inside donor x subset
major_isotypes <- c("IGHM","IGHD","IGHG1","IGHG2","IGHG3","IGHG4","IGHA1","IGHA2","IGHE")

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# colours
if (exists("subset.colors") && all(subset.levels %in% names(subset.colors))) {
  pop_colours <- subset.colors[subset.levels]
} else {
  pop_colours <- c("dn2"="#00BA42","atyp4"="#00BBDB","atyp7"="#00D4A1",
                   "atyp10"="#9B8EFF","mem_classic"="#529EFF")
}

# ══════════════════════════════════════════════════════════════════════════════
# 0) CELL-LEVEL TABLE (once)
# ══════════════════════════════════════════════════════════════════════════════
isotype_donor_data <- seurat.obj@meta.data %>%
  transmute(donor  = .data$donor,
            subset = as.character(.data[[subset_col]]),
            isotype.IgH = as.character(.data[[iso_col]])) %>%
  filter(subset %in% subset.levels) %>%
  filter(!is.na(isotype.IgH), isotype.IgH != "", isotype.IgH != "allelic_includer") %>%
  mutate(subset = factor(subset, levels = subset.levels))

# ══════════════════════════════════════════════════════════════════════════════
# 1) COUNTS + COMPLETE() WITHIN DONOR x SUBSET (once)
# ══════════════════════════════════════════════════════════════════════════════
isotype_proportions <- isotype_donor_data %>%
  group_by(donor, subset, isotype.IgH) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(donor, subset) %>%
  complete(isotype.IgH = major_isotypes, fill = list(count = 0)) %>%
  mutate(total      = sum(count),
         proportion = ifelse(total == 0, NA_real_, count / total * 100)) %>%
  ungroup() %>%
  mutate(subset = factor(subset, levels = subset.levels))

write.csv(isotype_proportions,
          paste0(graphs.dir.out, "Isotypes_proportions_by_donor_subset_LONG.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# MAIN LOOP: run the same GLMM + plot for each isotype of interest
# ══════════════════════════════════════════════════════════════════════════════
for (target_iso in isotypes_interest) {
  cat("\n=======================================================\n")
  cat("Isotype:", target_iso, "\n")
  cat("=======================================================\n")
  
  # ── 2) Extract target isotype + build binomial counts for GLMM ─────────────
  iso_counts_all <- isotype_proportions %>%
    filter(isotype.IgH == target_iso) %>%
    transmute(donor, pop = subset, n_iso = count, n_total = total,
              prop_iso = proportion) %>%
    mutate(n_not_iso = n_total - n_iso, included_in_model = n_total >= min_cells)
      
  cat("Donor x subset observations (all):", nrow(iso_counts_all), "\n")
  cat("Observations meeting >=", min_cells, "cells:",
      sum(iso_counts_all$included_in_model, na.rm = TRUE), "\n")
  
  pre <- paste0(graphs.dir.out, target_iso, "_subsets_")
  write.csv(iso_counts_all, paste0(pre, "counts_by_donor_ALL.csv"), row.names = FALSE)
  
  # ── 3) Modelling data ──────────────────────────────────────────────────────
  dat <- iso_counts_all %>%
    filter(!is.na(n_total), n_total >= min_cells) %>%
    mutate(pop = factor(as.character(pop), levels = subset.levels)) %>%
    droplevels()
  
  if (nrow(dat) == 0 || n_distinct(dat$pop) < 2) {
    message("Skipping ", target_iso, " (insufficient data after filtering).")
    next
  }
  
  pop_n <- dat %>%
    group_by(pop) %>%
    summarise(n_donors = n_distinct(donor),
              total_cells = sum(n_total),
              .groups = "drop") %>%
    complete(pop = factor(subset.levels, levels = subset.levels),
             fill = list(n_donors = 0L, total_cells = 0L))
  
  # ── 4) Fit model: beta-binomial, fallback binomial + obs-level RE ─────────
  dat$obs <- factor(seq_len(nrow(dat)))
  
  m <- tryCatch(glmmTMB(cbind(n_iso, n_not_iso) ~ pop + (1 | donor),
            family = betabinomial, data = dat),
    error = function(e) { message("Beta-binomial errored: ", e$message); NULL })
  
  model_used <- "betabinomial + (1|donor)"
  if (!fit_ok(m)) {
    message("Beta-binomial unstable — using binomial + observation-level RE.")
    m <- tryCatch(glmmTMB(cbind(n_iso, n_not_iso) ~ pop + (1 | donor) + (1 | obs),
                          family = binomial, data = dat),
                  error = function(e) { message("Fallback errored: ", e$message); NULL })
    model_used <- "binomial + (1|donor) + (1|obs)"
  }
  
  if (is.null(m)) {
    message("Model failed for ", target_iso, " — skipping.")
    next
  }
  
  cat("\n--- MODEL:", model_used, "---\n")
  print(summary(m))
  
  # ── 5) Omnibus LRT ─────────────────────────────────────────────────────────
  m0 <- if (grepl("^binomial", model_used)) {
    glmmTMB(cbind(n_iso, n_not_iso) ~ 1 + (1 | donor) + (1 | obs),
            family = binomial, data = dat)
  } else {
    glmmTMB(cbind(n_iso, n_not_iso) ~ 1 + (1 | donor),
            family = betabinomial, data = dat)
  }
  
  omnibus <- as.data.frame(anova(m0, m))
  omnibus$model <- rownames(omnibus)
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- if (length(p_col)) omnibus[[p_col]][2] else NA_real_
  
  # ── 6) Marginal means + pairwise contrasts (BH) ───────────────────────────
  emm <- emmeans(m, ~ pop)
  emm_resp <- tidy_emm(emm) %>% left_join(pop_n, by = "pop")
  
  pwc_link <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
  pwc_or <- as.data.frame(contrast(emm, "pairwise", adjust = "BH", type = "response"))
  stat_col <- intersect(c("z.ratio", "t.ratio"), names(pwc_link))[1]
  
  pwc <- pwc_link %>%
    select(contrast, estimate_logOR = estimate, SE, df,
           stat = all_of(stat_col), p.adj = p.value) %>%
    left_join(pwc_or %>% select(contrast,
                                odds.ratio = any_of(c("odds.ratio", "ratio"))),
              by = "contrast") %>%
    mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
    separate(contrast_clean, into = c("group1", "group2"),
             sep = " - ", remove = TRUE) %>%
    mutate(p.adj.signif = star(p.adj)) %>%
    arrange(p.adj)
  
  # ── 7) Plot ────────────────────────────────────────────────────────────────
  n_sig <- sum(pwc$p.adj < 0.05)
  step <- if (n_sig > 6) 5 else 7
  
  pwc_sig <- pwc %>%
    filter(p.adj < 0.05) %>%
    mutate(group1 = factor(group1, levels = levels(dat$pop)),
           group2 = factor(group2, levels = levels(dat$pop))) %>%
    arrange(group1, group2) %>%
    mutate(y.position = 55 + step * seq_len(n()))
  
  y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else 105
  
  x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                     as.character(pop_n$pop))
  
  p <- ggplot(dat, aes(x = pop, y = prop_iso)) +
    geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
                 colour = "grey30", width = 0.6) +
    geom_jitter(aes(size = n_total), width = 0.15, alpha = 0.75,
                colour = "grey15") +
    geom_errorbar(data = emm_resp,
                  aes(x = pop, ymin = lcl_pct, ymax = ucl_pct),
                  width = 0.2, linewidth = 0.7, colour = "black",
                  inherit.aes = FALSE) +
    geom_point(data = emm_resp, aes(x = pop, y = prob_pct),
               shape = 23, size = 3.5, fill = "white", colour = "black",
               stroke = 1, inherit.aes = FALSE) +
    {if (nrow(pwc_sig) > 0)
      stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                         tip.length = 0.01, hide.ns = TRUE,
                         size = 6, bracket.size = 0.6, vjust = 0.4)} +
    scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
    scale_size_continuous(name   = "Cells",
                          range  = c(1.5, 6),
                          trans  = "log10",
                          breaks = c(20, 100, 200, 400, 1000, 4000),
                          limits = c(20, 4000)) +
    scale_x_discrete(labels = x_labs, drop = FALSE) +
    scale_y_continuous(breaks = seq(0, 50, 10)) +
    coord_cartesian(ylim = c(0, y_top)) +
    labs(title    = paste0("% ", target_iso, " by Subset"),
         subtitle = sprintf("%s | %d donors, %d obs (≥%d cells) | omnibus LRT p = %s",
                            model_used, n_distinct(dat$donor), nrow(dat), min_cells,
                            format.pval(omnibus_p, digits = 3, eps = 1e-16)),
      caption  = "Diamonds = model-based marginal mean ± 95% CI. Point size = cells sequenced.\nBrackets = BH-adjusted pairwise contrasts across all five subsets.",
      x = "B cell subset (n donors)",
      y = paste0("% ", target_iso)) +
    theme_classic() +
    theme(axis.text.x     = element_text(size = 11),
          axis.text.y     = element_text(size = 12),
          axis.title      = element_text(size = 13, face = "bold"),
          plot.title      = element_text(size = 15, face = "bold"),
          plot.subtitle   = element_text(size = 9),
          plot.caption    = element_text(size = 8, hjust = 0),
          legend.position = "right")
  
  print(p)
  ggsave(paste0(target_iso, "_subsets_GLMM_boxplot.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 8, height = 6.5, units = "in", dpi = 300)
  
  # ── 8) Save outputs per isotype ────────────────────────────────────────────
  write.csv(omnibus,  paste0(pre, "omnibusLRT.csv"),    row.names = FALSE)
  write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
  write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
  write.csv(dat %>% select(-obs), paste0(pre, "counts_by_donor_USED.csv"), row.names = FALSE)
  
  info <- data.frame(
    analysis           = paste0(target_iso, "_by_subset"),
    target_isotype     = target_iso,
    subsets            = paste(subset.levels, collapse = "; "),
    model              = model_used,
    formula            = paste(deparse(formula(m)), collapse = " "),
    min_cells_per_obs  = min_cells,
    n_donors           = n_distinct(dat$donor),
    n_observations     = nrow(dat),
    n_subsets_modelled = n_distinct(dat$pop),
    total_cells        = sum(dat$n_total),
    omnibus_p          = omnibus_p,
    n_comparisons      = nrow(pwc),
    n_sig_BH0.05       = sum(pwc$p.adj < 0.05))
  write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)
  
  cat("Saved outputs for ", target_iso, " to prefix: ", pre, "\n", sep = "")
}

cat("\n\n=== ISOTYPE SUBSET LOOP COMPLETE ===\n")
cat("Files saved to:", graphs.dir.out, "\n")

#FIGURE 5C % isotype switching for atypical cluster_sortpop groups-----------------

# ─────────────────────────────────────────────────────────────────────────────
# LEB — % class switching by cluster_sortpop, split into 4 separate analyses
# Beta-binomial GLMM on counts: uses ALL donors, no complete-block requirement.
# Donor random intercept supplies the pairing; each donor x cluster observation
# is weighted by the number of cells it rests on.
#
# Stats are run SEPARATELY within each cluster group, so BH adjustment and the
# omnibus test only ever involve the sort populations shown in that figure.
# ─────────────────────────────────────────────────────────────────────────────

# ── ANALYSIS SETTINGS ────────────────────────────────────────────────────────
min_cells <- 20    # min cells per donor x cluster for an observation to be used

# ensure output dir has a trailing slash
if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# ── CLUSTER GROUPS: one entry per figure ─────────────────────────────────────
cluster_groups <- list(fig1_cluster6  = c("6_P5",  "6_P6",  "6_P8", "6_P9"),
                       fig2_cluster4  = c("4_P5",  "4_P6",  "4_P8", "4_P9"),
                       fig3_cluster7  = c("7_P5",  "7_P6",  "7_P8", "7_P9"),
                       fig4_cluster10 = c("10_P5", "10_P6", "10_P9"))

group_titles <- c(fig1_cluster6  = "Cluster 6",
                  fig2_cluster4  = "Cluster 4",
                  fig3_cluster7  = "Cluster 7",
                  fig4_cluster10 = "Cluster 10")

target_clusters <- unlist(cluster_groups, use.names = FALSE)

cluster_colours <- c("6_P5" = "#1B7837", "6_P6" = "#4DAC26", "6_P8" = "#A6D96A", "6_P9" = "#D9F0A3",
                     "4_P5" = "#2166AC", "4_P6" = "#4393C3", "4_P8" = "#92C5DE", "4_P9" = "#D1E5F0",
                     "7_P5" = "#762A83", "7_P6" = "#9970AB", "7_P8" = "#C2A5CF", "7_P9" = "#E7D4E8",
                     "10_P5" = "#B2182B", "10_P6" = "#D6604D", "10_P9" = "#F4A582")

# ── PREPARE COUNTS ONCE (all clusters, no completeness filtering) ────────────

cs_counts_all <- seurat.obj@meta.data %>%
  filter(seurat_clusters_sortpop %in% target_clusters) %>%
  filter(!is.na(isotype.IgH), isotype.IgH != "", isotype.IgH != "allelic_includer") %>%
  transmute(donor,
            cluster  = factor(seurat_clusters_sortpop, levels = target_clusters),
            switched = !isotype.IgH %in% c("IGHM", "IGHD")) %>%
  group_by(donor, cluster) %>%
  summarise(n_switched = sum(switched),
            n_total    = n(),
            .groups    = "drop") %>%
  mutate(n_unswitched  = n_total - n_switched,
         prop_switched = 100 * n_switched / n_total,
         included_in_model = n_total >= min_cells)

write.csv(cs_counts_all,
          paste0(graphs.dir.out, "ClassSwitch_counts_by_donor_ALLclusters.csv"),
          row.names = FALSE)

# ── HELPERS ──────────────────────────────────────────────────────────────────

# ── MAIN WORKER: full analysis for ONE cluster group ─────────────────────────

run_cs_glmm_group <- function(group_id, clusters, plot_title) {
  
  cat("\n\n==============================================================\n")
  cat("GROUP:", group_id, "—", plot_title, "\n")
  cat("Clusters:", paste(clusters, collapse = ", "), "\n")
  cat("==============================================================\n")
  
  dat <- cs_counts_all %>%
    filter(cluster %in% clusters, n_total >= min_cells) %>%
    mutate(cluster = factor(as.character(cluster), levels = clusters)) %>%
    droplevels()
  
  # ---- feasibility checks -------------------------------------------------
  if (nrow(dat) == 0) {
    warning("No observations for ", group_id, " — skipped."); return(NULL)
  }
  if (n_distinct(dat$cluster) < 2) {
    warning("Fewer than 2 clusters with data in ", group_id,
            " — cannot model. Skipped."); return(NULL)
  }
  
  cluster_n <- dat %>%
    group_by(cluster) %>%
    summarise(n_donors    = n_distinct(donor),
              total_cells = sum(n_total),
              .groups = "drop") %>%
    complete(cluster = factor(clusters, levels = clusters),
             fill = list(n_donors = 0L, total_cells = 0L))
  
  cat("Donors contributing (n =", n_distinct(dat$donor), "):",
      paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
  cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
  print(as.data.frame(cluster_n))
  
  # ---- fit model: beta-binomial, fallback binomial + obs-level RE ---------
  dat$obs <- factor(seq_len(nrow(dat)))
  
  m <- tryCatch(glmmTMB(cbind(n_switched, n_unswitched) ~ cluster + (1 | donor),
                        family = betabinomial, data = dat),
                error = function(e) { message("Beta-binomial errored: ", e$message); NULL })
  model_used <- "betabinomial + (1|donor)"
  if (!fit_ok(m)) {
    message("Beta-binomial unstable — using binomial + observation-level RE.")
    m <- tryCatch(glmmTMB(cbind(n_switched, n_unswitched) ~ cluster + (1 | donor) + (1 | obs),
                          family = binomial, data = dat),
                  error = function(e) { message("Fallback errored: ", e$message); NULL })
    model_used <- "binomial + (1|donor) + (1|obs)"
  }
  if (is.null(m)) { warning("Model failed for ", group_id, " — skipped."); return(NULL) }
  
  cat("\n--- MODEL:", model_used, "---\n")
  print(summary(m))
  
  # ---- omnibus LRT (null model refit explicitly, not via update) ----------
  m0 <- if (grepl("^binomial", model_used)) {
    glmmTMB(cbind(n_switched, n_unswitched) ~ 1 + (1 | donor) + (1 | obs),
            family = binomial, data = dat)
  } else {
    glmmTMB(cbind(n_switched, n_unswitched) ~ 1 + (1 | donor),
            family = betabinomial, data = dat)
  }
  
  omnibus <- as.data.frame(anova(m0, m))
  omnibus$model <- rownames(omnibus)
  omnibus$group <- group_id
  p_col     <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- if (length(p_col)) omnibus[[p_col]][2] else NA_real_
  
  cat("\n--- OMNIBUS LRT (effect of sort population within", plot_title, ") ---\n")
  print(omnibus)
  cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")
  
  # ---- marginal means + WITHIN-GROUP pairwise contrasts -------------------
  emm      <- emmeans(m, ~ cluster)
  emm_resp <- tidy_emm(emm) %>% left_join(cluster_n, by = "cluster")
  
  cat("\n--- ESTIMATED MARGINAL % CLASS-SWITCHED ---\n")
  print(as.data.frame(emm_resp %>%
                        select(cluster, n_donors, total_cells,
                               prob_pct, lcl_pct, ucl_pct)))
  
  pwc_link <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
  pwc_or   <- as.data.frame(contrast(emm, "pairwise", adjust = "BH",
                                     type = "response"))
  
  stat_col <- intersect(c("z.ratio", "t.ratio"), names(pwc_link))[1]
  
  pwc <- pwc_link %>%
    select(contrast, estimate_logOR = estimate, SE, df,
           stat = all_of(stat_col), p.adj = p.value) %>%
    left_join(pwc_or %>% select(contrast,
                                odds.ratio = any_of(c("odds.ratio", "ratio"))),
              by = "contrast") %>%
    mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
    separate(contrast_clean, into = c("group1", "group2"),
             sep = " - ", remove = TRUE) %>%
    mutate(group        = group_id,
           p.adj.signif = case_when(p.adj <= 0.0001 ~ "****",
                                    p.adj <= 0.001  ~ "***",
                                    p.adj <= 0.01   ~ "**",
                                    p.adj <= 0.05   ~ "*",
                                    TRUE            ~ "ns")) %>%
    arrange(p.adj)
  
  cat("\nWithin-group significant contrasts (BH p.adj < 0.05):",
      sum(pwc$p.adj < 0.05), "of", nrow(pwc), "\n")
  
  # ---- brackets (few comparisons now, so all significant ones fit) --------
  pwc_sig <- pwc %>%
    filter(p.adj < 0.05) %>%
    mutate(group1 = factor(group1, levels = levels(dat$cluster)),
           group2 = factor(group2, levels = levels(dat$cluster))) %>%
    arrange(group1, group2) %>%
    mutate(y.position = 104 + 7 * seq_len(n()))
  
  y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + 6 else 105
  
  # ---- plot --------------------------------------------------------------
  x_labs <- setNames(paste0(cluster_n$cluster, "\n(n=", cluster_n$n_donors, ")"),
                     as.character(cluster_n$cluster))
  
  p <- ggplot(dat, aes(x = cluster, y = prop_switched)) +
    geom_boxplot(aes(fill = cluster), outlier.shape = NA, alpha = 0.6,
                 colour = "grey30", width = 0.6) +
    geom_jitter(aes(size = n_total), width = 0.15, alpha = 0.75,
                colour = "grey15") +
    geom_errorbar(data = emm_resp,
                  aes(x = cluster, ymin = lcl_pct, ymax = ucl_pct),
                  width = 0.2, linewidth = 0.7, colour = "black",
                  inherit.aes = FALSE) +
    geom_point(data = emm_resp, aes(x = cluster, y = prob_pct),
               shape = 23, size = 3.5, fill = "white", colour = "black",
               stroke = 1, inherit.aes = FALSE) +
    {if (nrow(pwc_sig) > 0)
      stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                         tip.length = 0.01, hide.ns = TRUE)} +
    scale_fill_manual(values = cluster_colours, guide = "none",
                      drop = FALSE) +
    scale_size_continuous(name = "Cells", range = c(1.5, 6), trans = "log10", breaks = c(20, 100, 200, 400, 1000, 4000), limits = c(20, 4000)) +
    scale_x_discrete(labels = x_labs, drop = FALSE) +
    scale_y_continuous(breaks = seq(0, 100, 25)) +
    coord_cartesian(ylim = c(0, y_top)) +
    labs(title    = paste0(plot_title, ": Class-Switched B Cells by Sort Population"),
         subtitle = sprintf(
           "Beta-binomial GLMM, donor random intercept | %d donors, %d obs (\u2265%d cells) | omnibus LRT p = %s",
           n_distinct(dat$donor), nrow(dat), min_cells,
           format.pval(omnibus_p, digits = 3, eps = 1e-16)),
         caption  = "Diamonds = model-based marginal mean \u00b1 95% CI. Point size = cells sequenced.\nBrackets = BH-adjusted pairwise contrasts within this cluster only.",
         x = "Sort population (n donors)",
         y = "% Class-Switched (IgG/IgA/IgE)") +
    theme_classic() +
    theme(axis.text.x     = element_text(size = 11),
          axis.text.y     = element_text(size = 12),
          axis.title      = element_text(size = 13, face = "bold"),
          plot.title      = element_text(size = 15, face = "bold"),
          plot.subtitle   = element_text(size = 9),
          plot.caption    = element_text(size = 8, hjust = 0),
          legend.position = "right")
  
  print(p)
  
  ggsave(paste0("ClassSwitch_", group_id, "_GLMM_boxplot.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 7, height = 6, units = "in", dpi = 300)
  
  # ---- diagnostics -------------------------------------------------------
  if (requireNamespace("DHARMa", quietly = TRUE)) {
    sim_res <- DHARMa::simulateResiduals(m, n = 1000)
    png(paste0(graphs.dir.out, "ClassSwitch_", group_id, "_GLMM_DHARMa.png"),
        width = 10, height = 5, units = "in", res = 300)
    plot(sim_res); dev.off()
    cat("\n--- DHARMa dispersion test ---\n")
    print(DHARMa::testDispersion(sim_res, plot = FALSE))
  }
  
  # ---- per-group CSVs ----------------------------------------------------
  pre <- paste0(graphs.dir.out, "ClassSwitch_", group_id, "_")
  
  write.csv(omnibus,  paste0(pre, "omnibusLRT.csv"),      row.names = FALSE)
  write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),     row.names = FALSE)
  write.csv(emm_resp, paste0(pre, "marginalmeans.csv"),   row.names = FALSE)
  
  coef_tab <- as.data.frame(summary(m)$coefficients$cond) %>%
    rownames_to_column("term")
  write.csv(coef_tab, paste0(pre, "coefficients.csv"), row.names = FALSE)
  
  write.csv(dat %>% select(-obs), paste0(pre, "counts_by_donor_USED.csv"),
            row.names = FALSE)
  
  write.csv(dat %>% group_by(cluster) %>%
      summarise(n_donors        = n_distinct(donor),
                total_cells     = sum(n_total),
                median_cells    = median(n_total),
                mean_switched   = mean(prop_switched),
                sd_switched     = sd(prop_switched),
                median_switched = median(prop_switched),
                min_switched    = min(prop_switched),
                max_switched    = max(prop_switched),
                .groups = "drop"),
    paste0(pre, "observed_summary_stats.csv"), row.names = FALSE)
  
  donor_sd <- tryCatch(sqrt(as.numeric(VarCorr(m)$cond$donor)[1]),
                       error = function(e) NA_real_)
  
  info <- data.frame(
    group              = group_id,
    plot_title         = plot_title,
    clusters           = paste(clusters, collapse = "; "),
    model              = model_used,
    formula            = paste(deparse(formula(m)), collapse = " "),
    min_cells_per_obs  = min_cells,
    n_donors           = n_distinct(dat$donor),
    n_observations     = nrow(dat),
    n_clusters_modelled = n_distinct(dat$cluster),
    total_cells        = sum(dat$n_total),
    omnibus_p          = omnibus_p,
    n_comparisons      = nrow(pwc),
    n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
    donor_SD_logit     = donor_sd)
  write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)
  
  list(group = group_id, data = dat, model = m, model_used = model_used,
       omnibus = omnibus, pwc = pwc, emm = emm_resp, info = info, plot = p)
}

# ── RUN ALL FOUR GROUPS ──────────────────────────────────────────────────────

results <- lapply(names(cluster_groups), function(g)
  run_cs_glmm_group(g, cluster_groups[[g]], group_titles[[g]]))
names(results) <- names(cluster_groups)
results <- results[!vapply(results, is.null, logical(1))]

# ── COMBINED CROSS-GROUP SUMMARY FILES ───────────────────────────────────────

write.csv(bind_rows(lapply(results, `[[`, "info")),
          paste0(graphs.dir.out, "ClassSwitch_ALLgroups_modelinfo.csv"),
          row.names = FALSE)

write.csv(bind_rows(lapply(results, `[[`, "omnibus")),
          paste0(graphs.dir.out, "ClassSwitch_ALLgroups_omnibusLRT.csv"),
          row.names = FALSE)

write.csv(bind_rows(lapply(results, `[[`, "pwc")),
          paste0(graphs.dir.out, "ClassSwitch_ALLgroups_pairwise_BHwithingroup.csv"),
          row.names = FALSE)

write.csv(bind_rows(lapply(results, function(r)
  r$emm %>% mutate(group = r$group))),
  paste0(graphs.dir.out, "ClassSwitch_ALLgroups_marginalmeans.csv"),
  row.names = FALSE)

# ── OPTIONAL: 2x2 combined panel figure ──────────────────────────────────────

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  combined <- wrap_plots(lapply(results, function(r)
    r$plot + theme(legend.position = "none")),
    ncol = 2) +
    plot_annotation(tag_levels = "A")
  ggsave("ClassSwitch_ALLgroups_combined_panel.png",
         plot = combined, path = graphs.dir.out, device = "png",
         width = 14, height = 12, units = "in", dpi = 300)
} else {
  message("Install patchwork for the combined panel: install.packages('patchwork')")
}

# ── FINAL REPORT ─────────────────────────────────────────────────────────────

cat("\n\n=== ALL GROUP ANALYSES COMPLETE ===\n")
print(bind_rows(lapply(results, `[[`, "info")) %>%
        select(group, model, n_donors, n_observations, total_cells,
               omnibus_p, n_comparisons, n_sig_BH0.05))
cat("Files saved to:", graphs.dir.out, "\n")

#FIGURE 6A violin plot %VH SHM across clusters--------------------------
# ── Violin plot: VH SHM by cluster ───────────────────────────────────
# Ensure shm.VH is numeric and seurat_clusters is factor
seurat.obj@meta.data[["shm.VH"]] <- as.numeric(seurat.obj@meta.data[["shm.VH"]])
seurat.obj@meta.data[["seurat_clusters"]] <- as.factor(seurat.obj@meta.data[["seurat_clusters"]])

# Set identity to seurat_clusters
Idents(seurat.obj) <- "seurat_clusters"

# Define cluster order
cluster.levels <- c("2", "5", "13", "17", "0", "1", "3", "8", "16", "4", "7", "10", "6", "11", "14")

# Reorder factor levels
seurat.obj@meta.data[["seurat_clusters"]] <- factor(seurat.obj@meta.data[["seurat_clusters"]],
                                                    levels = cluster.levels)

# Filter out NA values in shm.VH and retain only defined cluster levels
seurat.obj.shm <- subset(seurat.obj,
                         subset = !is.na(shm.VH) &
                           seurat_clusters %in% cluster.levels)

# Check how many NAs were removed
cat("Cells retained after NA filter:", ncol(seurat.obj.shm), "\n")
cat("Cells removed (NA shm.VH):", ncol(seurat.obj) - ncol(seurat.obj.shm), "\n")

# ── Violin plot: SHM by seurat_clusters (all cells) ──────────────────────────
p_shm_clusters <- VlnPlot(seurat.obj.shm,
                          features = "shm.VH",
                          group.by = "seurat_clusters",
                          pt.size  = 0) +
  labs(title = "VH SHM by Cluster", x = "Cluster", y = "% SHM") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        plot.title  = element_text(face = "bold", size = 14))
print(p_shm_clusters)

ggsave("SHM_by_cluster_violin.png", plot = p_shm_clusters, path = graphs.dir.out,
       device = "png", width = 10, height = 5, units = "in", dpi = 300)

# ── Clean up ──────────────────────────────────────────────────────────────────
rm(seurat.obj.shm)

#FIGURE 6B participant level %VH SHM by cluster 

#box plot of donor level for all clusters but no stats run (descriptive figure)

# ══════════════════════════════════════════════════════════════════════════════
# DONOR-LEVEL DESCRIPTIVE FIGURE — VH SHM by cluster
# No statistical testing. Descriptive summary only.
# ══════════════════════════════════════════════════════════════════════════════

# ── SETTINGS ──────────────────────────────────────────────────────────────────
cluster_col <- "seurat_clusters"   # <-- change if your column has another name
min_cells   <- 20                  # set to e.g. 20 to hide very noisy donor means
size_by_n   <- TRUE               # scale points by cells contributing to the mean

cluster.levels <- c("2", "5", "13", "17", "0", "1", "3", "8", "16",
                    "4", "7", "10", "6", "11", "14")

# Seurat default palette, assigned in cluster.levels order
cluster.colors <- setNames(hue_pal()(length(cluster.levels)), cluster.levels)

cat("Palette (cluster = hex):\n"); print(cluster.colors)

# ── Filter to a COPY — seurat.obj is never modified ───────────────────────────
seurat.obj.shm <- subset(seurat.obj,
                         subset = !is.na(shm.VH) & !!rlang::sym(cluster_col) %in% cluster.levels)

cat("Cells retained after NA filter:", ncol(seurat.obj.shm), "\n")
cat("Cells removed (NA shm.VH or not in defined clusters):",
    ncol(seurat.obj) - ncol(seurat.obj.shm), "\n")

# ── Extract metadata ──────────────────────────────────────────────────────────
# Safe numeric coercion (guards against factor -> integer-code corruption)
.shm_raw <- seurat.obj.shm@meta.data[["shm.VH"]]
shm_num  <- if (is.factor(.shm_raw)) as.numeric(as.character(.shm_raw)) else as.numeric(.shm_raw)

df <- seurat.obj.shm@meta.data %>%
  mutate(.shm = shm_num,
         cluster = factor(as.character(.data[[cluster_col]]),
                          levels = cluster.levels)) %>%
  select(donor, cluster, .shm) %>%
  filter(!is.na(.shm), !is.na(cluster))

# ══════════════════════════════════════════════════════════════════════════════
# 1. PSEUDOBULK — mean SHM per donor per cluster (ALL donors retained)
# ══════════════════════════════════════════════════════════════════════════════
pseudo <- df %>%
  group_by(donor, cluster) %>%
  summarise(n_cells  = n(),
            mean_SHM = mean(.shm),
            .groups  = "drop") %>%
  filter(n_cells >= min_cells)

cat("Donors represented:", n_distinct(pseudo$donor), "\n")
cat("Donor x cluster observations:", nrow(pseudo), "\n")

write.csv(pseudo,
          file.path(graphs.dir.out, "SHM_by_cluster_donor_means.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 2. DESCRIPTIVE SUMMARY STATISTICS (donor level)
# ══════════════════════════════════════════════════════════════════════════════
summary_stats <- pseudo %>%
  group_by(cluster) %>%
  summarise(n_donors    = n(),
            total_cells = sum(n_cells),
            mean        = mean(mean_SHM),
            median      = median(mean_SHM),
            sd          = sd(mean_SHM),
            sem         = sd / sqrt(n_donors),
            q25         = quantile(mean_SHM, 0.25),
            q75         = quantile(mean_SHM, 0.75),
            min         = min(mean_SHM),
            max         = max(mean_SHM),
            .groups     = "drop") %>%
    
  tidyr::complete(cluster = factor(cluster.levels, levels = cluster.levels))

print(as.data.frame(summary_stats))
write.csv(summary_stats,
          file.path(graphs.dir.out, "SHM_by_cluster_donor_summary_stats.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 3. DONOR-LEVEL BOXPLOT (descriptive)
# ══════════════════════════════════════════════════════════════════════════════
y_data_max <- max(pseudo$mean_SHM, na.rm = TRUE)
y_upper    <- ceiling(y_data_max) + 1

# x-axis labels annotated with donor counts
n_lab <- summary_stats %>%
  mutate(lab = paste0(cluster, "\n(n=", ifelse(is.na(n_donors), 0, n_donors), ")"))
x_labs <- setNames(n_lab$lab, as.character(n_lab$cluster))

p_shm_donor <- ggplot(pseudo, aes(x = cluster, y = mean_SHM, fill = cluster)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, colour = "black") +
  {if (size_by_n)
    geom_point(aes(size = n_cells), colour = "black", alpha = 0.7,
               position = position_jitter(width = 0.12, seed = 42))
    else
      geom_point(size = 2.5, colour = "black", alpha = 0.7,
                 position = position_jitter(width = 0.12, seed = 42))} +
  scale_fill_manual(values = cluster.colors, guide = "none", drop = FALSE) +
  {if (size_by_n)
    scale_size_continuous(
      name   = "Cells",
      range  = c(1.5, 6),
      trans  = "log10",
      breaks = c(20, 100, 200, 400, 1000, 4000),
      limits = c(20, 4000))} +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  scale_y_continuous(breaks = seq(0, ceiling(y_data_max), by = 2),
                     expand = c(0, 0)) +
  coord_cartesian(ylim = c(0, y_upper)) +
  labs(title    = "VH SHM by Cluster — Donor Level",
       subtitle = paste0("Descriptive only, no statistical testing  |  n donors = ",
                         n_distinct(pseudo$donor),
                         "  |  ", nrow(pseudo), " donor \u00d7 cluster observations"),
       caption  = "Each point = mean % VH SHM for one donor within one cluster.\nBoxes = median and IQR across donors. Clusters with few donors are not directly comparable.",
       x        = "Cluster (n donors)",
       y        = "Mean % VH SHM per Donor") +
  theme_classic() +
  theme(legend.position = if (size_by_n) "right" else "none",
        axis.text.x     = element_text(size = 10),
        axis.text.y     = element_text(size = 11),
        axis.title      = element_text(size = 12, face = "bold"),
        plot.title      = element_text(face = "bold", size = 14),
        plot.subtitle   = element_text(size = 9),
        plot.caption    = element_text(size = 8, hjust = 0))

print(p_shm_donor)

ggsave("SHM_by_cluster_donor_boxplot.png", plot = p_shm_donor, path = graphs.dir.out,
       device = "png", width = 10, height = 6, units = "in", dpi = 300)

# ── Clean up ──────────────────────────────────────────────────────────────────
rm(seurat.obj.shm, df, pseudo, summary_stats, p_shm_donor,
   y_data_max, y_upper, x_labs, n_lab, .shm_raw, shm_num)

#FIGURE 6C % VH SHM for atypical and memory subsets
# ══════════════════════════════════════════════════════════════════════════════
# VH SHM by B cell subset — weighted LMM on donor-level means
#
#     mean_shm ~ pop + (1 | donor),  weights = n_cells
#
# Uses ALL donors — no complete-block requirement. The donor random intercept
# supplies the pairing; each donor x subset observation is weighted by the
# number of cells its mean rests on.
#
# residual diagnostic plot retained.
# ══════════════════════════════════════════════════════════════════════════════
emm_options(lmerTest.limit = 20000, pbkrtest.limit = 20000)

# ══════════════════════════════════════════════════════════════════════════════
# ANALYSIS SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells   <- 20
shm_var     <- "shm.VH"
subset_col  <- "subset"
shm_trans   <- "none"    # "none" or "sqrt"

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# ══════════════════════════════════════════════════════════════════════════════
# SUBSETS AND COLOURS
# ══════════════════════════════════════════════════════════════════════════════
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")
pop_colours <- c("dn2"         = "#00BA42",
                 "atyp4"       = "#00BBDB",
                 "atyp7"       = "#00D4A1",
                 "atyp10"      = "#9B8EFF",
                 "mem_classic" = "#529EFF")
  
# ══════════════════════════════════════════════════════════════════════════════
# PREPARE DATA — seurat.obj is NEVER modified
# ══════════════════════════════════════════════════════════════════════════════
.shm_raw    <- seurat.obj@meta.data[[shm_var]]
shm_numeric <- if (is.factor(.shm_raw)) as.numeric(as.character(.shm_raw)) else as.numeric(.shm_raw)

shm_cells <- seurat.obj@meta.data %>%
  mutate(.shm = shm_numeric, .pop = as.character(.data[[subset_col]])) %>%
  filter(.pop %in% subset.levels, !is.na(.shm)) %>%
  transmute(donor, pop = factor(.pop, levels = subset.levels), shm = .shm)

cat("Cells retained (non-NA SHM, defined subsets):", nrow(shm_cells), "\n")
cat("Cells removed:", ncol(seurat.obj) - nrow(shm_cells), "\n")

# Donor x subset pseudobulk — modelling unit
shm_donor_all <- shm_cells %>%
  group_by(donor, pop) %>%
  summarise(n_cells    = n(),
            mean_shm   = mean(shm),
            median_shm = median(shm),
            sd_shm     = sd(shm),
            .groups    = "drop") %>%
  mutate(sem_shm = sd_shm / sqrt(n_cells), 
         included_in_model = n_cells >= min_cells)

write.csv(shm_donor_all,
          paste0(graphs.dir.out, "SHM_subsets_donor_means_ALL.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
.tf  <- function(y) if (shm_trans == "sqrt") sqrt(pmax(y, 0)) else y
.itf <- function(y) if (shm_trans == "sqrt") pmax(y, 0)^2      else y

tidy_emm_lmm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj))
  est <- intersect(c("emmean", "response", "estimate"), names(s))[1]
  lo  <- intersect(c("lower.CL", "asymp.LCL", "LCL"),   names(s))[1]
  hi  <- intersect(c("upper.CL", "asymp.UCL", "UCL"),   names(s))[1]
  s$shm_est <- .itf(s[[est]])
  s$lcl     <- .itf(s[[lo]])
  s$ucl     <- .itf(s[[hi]])
  s
}

# ══════════════════════════════════════════════════════════════════════════════
# 1) MODELLING DATA
# ══════════════════════════════════════════════════════════════════════════════
dat <- shm_donor_all %>%
  filter(n_cells >= min_cells) %>%
  mutate(pop = factor(as.character(pop), levels = subset.levels),
         y   = .tf(mean_shm)) %>%
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors    = n_distinct(donor),
            total_cells = sum(n_cells),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))

cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 2) FIT MODEL — weighted LMM, fallback weighted LM
# ══════════════════════════════════════════════════════════════════════════════
m <- tryCatch(lmerTest::lmer(y ~ pop + (1 | donor), data = dat,
                             weights = n_cells, REML = TRUE),
              error = function(e) { message("LMM errored: ", e$message); NULL })

model_used <- "weighted LMM: y ~ pop + (1|donor)"
singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)

if (is.null(m) || singular) {
  if (singular) message("Donor variance ~ 0 (singular fit) — dropping random intercept.")
  m <- lm(y ~ pop, data = dat, weights = n_cells)
  model_used <- "weighted LM: y ~ pop (donor RE singular / LMM failed)"
}

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))
is_mm <- inherits(m, "merMod")

# ══════════════════════════════════════════════════════════════════════════════
# 3) OMNIBUS TEST
# ══════════════════════════════════════════════════════════════════════════════
if (is_mm) {
  m_ml  <- update(m, REML = FALSE)
  m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                          weights = n_cells, REML = FALSE)
  omnibus <- as.data.frame(anova(m0_ml, m_ml))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "LRT (ML refit)"
  
  cat("\n--- Type III F test (Satterthwaite) ---\n")
  print(anova(m, type = "III"))
} else {
  m0 <- lm(y ~ 1, data = dat, weights = n_cells)
  omnibus <- as.data.frame(anova(m0, m))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "F test"
}

cat("\n--- OMNIBUS", omnibus_type, "(effect of subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 4) MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════
dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
emm   <- emmeans(m, ~ pop, df = dendf)

emm_resp <- tidy_emm_lmm(emm) %>% left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL MEAN % VH SHM ---\n")
print(as.data.frame(emm_resp %>% select(pop, n_donors, total_cells, shm_est, lcl, ucl)))

pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]

pwc <- pwc_raw %>%
  select(contrast, estimate_diff = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = star(p.adj)) %>%
  arrange(p.adj)

# ══════════════════════════════════════════════════════════════════════════════
# 5) FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
y_data_max <- max(c(dat$mean_shm, emm_resp$ucl), na.rm = TRUE)
step <- max(0.07 * y_data_max, 0.4)

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = y_data_max + step * seq_len(n()))

y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else y_data_max * 1.08

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = mean_shm)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.75, colour = "grey15") +
  geom_errorbar(data = emm_resp, aes(x = pop, ymin = lcl, ymax = ucl),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = shm_est),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name   = "Cells",
                        range  = c(1.5, 6),
                        trans  = "log10",
                        breaks = c(20, 100, 200, 400, 1000, 4000),
                        limits = c(20, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  coord_cartesian(ylim = c(0, y_top)) +
  labs(title    = "VH SHM by B Cell Subset",
       subtitle = sprintf(
         "Weighted LMM, donor random intercept | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
         n_distinct(dat$donor), nrow(dat), min_cells, omnibus_type,
         format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Points = donor mean % SHM (size = cells sequenced, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
       x = "B cell subset (n donors)",
       y = "Mean % VH SHM per donor") +
  theme_classic()

print(p)

ggsave("SHM_subsets_LMM_donor_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 6, units = "in", dpi = 300)

# ══════════════════════════════════════════════════════════════════════════════
# 6) DIAGNOSTICS — residual plot only 
# ══════════════════════════════════════════════════════════════════════════════
png(paste0(graphs.dir.out, "SHM_subsets_LMM_residuals.png"),
    width = 9, height = 4.5, units = "in", res = 300)

op <- par(mfrow = c(1, 2))
rs <- residuals(m)
ft <- fitted(m)
plot(ft, rs, xlab = "Fitted", ylab = "Residual",
     main = "Residuals vs fitted"); abline(h = 0, lty = 2)
qqnorm(rs, main = "Normal Q-Q"); qqline(rs)
par(op); dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# 7) OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "SHM_subsets_")
write.csv(omnibus,  paste0(pre, "omnibus.csv"), row.names = FALSE)
write.csv(pwc,  paste0(pre, "pairwise_BH.csv"), row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(m)$coefficients) %>% rownames_to_column("term"),
          paste0(pre, "coefficients.csv"), row.names = FALSE)
write.csv(dat %>% select(-y), paste0(pre, "donor_means_USED.csv"), row.names = FALSE)

write.csv(dat %>% group_by(pop) %>%
            summarise(n_donors     = n_distinct(donor),
                      total_cells  = sum(n_cells),
                      median_cells = median(n_cells),
                      mean_shm     = mean(mean_shm),
                      sd_shm       = sd(mean_shm),
                      sem_shm      = sd(mean_shm) / sqrt(n()),
                      median_shm   = median(mean_shm),
                      q25_shm      = quantile(mean_shm, .25),
                      q75_shm      = quantile(mean_shm, .75),
                      min_shm      = min(mean_shm),
                      max_shm      = max(mean_shm),
                      .groups = "drop"),
          paste0(pre, "observed_donorlevel_stats.csv"),
          row.names = FALSE)

donor_sd <- if (is_mm) tryCatch(as.data.frame(VarCorr(m))$sdcor[1],
                                error = function(e) NA_real_) else NA_real_
resid_sd <- sigma(m)
icc <- if (is.finite(donor_sd)) donor_sd^2 / (donor_sd^2 + resid_sd^2) else NA_real_

info <- data.frame(analysis           = "SHM_by_subset",
                   subsets            = paste(subset.levels, collapse = "; "),
                   model              = model_used,
                   transform          = shm_trans,
                   formula            = paste(deparse(formula(m)), collapse = " "),
                   min_cells_per_obs  = min_cells,
                   n_donors           = n_distinct(dat$donor),
                   n_observations     = nrow(dat),
                   n_subsets_modelled = n_distinct(dat$pop),
                   total_cells        = sum(dat$n_cells),
                   omnibus_type       = omnibus_type,
                   omnibus_p          = omnibus_p,
                   contrast_stat      = stat_col,
                   n_comparisons      = nrow(pwc),
                   n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
                   donor_SD           = donor_sd,
                   residual_SD        = resid_sd,
                   ICC_donor          = icc)

write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

cat("\n\n=== SHM SUBSET ANALYSIS COMPLETE ===\n")
print(info %>% select(model, n_donors, n_observations, total_cells,
                      omnibus_p, contrast_stat, n_comparisons, n_sig_BH0.05))
cat("Files saved to:", graphs.dir.out, "\n")

rm(shm_numeric, .shm_raw)

#FIGURE 6D %VH SHM by cluster_sortpop-------------------------------------

# ══════════════════════════════════════════════════════════════════════════════
# VH SHM by seurat_clusters_sortpop cluster-groups — weighted LMM on donor means
#
# Model within each group:
#   mean_shm ~ cluster + (1 | donor), weights = n_cells
#
# Requirements:
#   - min_cells per donor x cluster observation
#   - (optional) min_donors_per_cluster per cluster level within each group
#
# Data restricted to seurat.obj@meta.data$seurat_clusters_sortpop %in% target_clusters.
# Produces one plot + outputs per cluster-group.
# ════════════════════════════════════════════════════════════════════════

emm_options(lmerTest.limit = 20000, pbkrtest.limit = 20000)

# ══════════════════════════════════════════════════════════════════════════════
# SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells <- 20
min_donors_per_cluster <- 1   # set to 1 to disable donor-per-level filtering

shm_var     <- "shm.VH"
cluster_col <- "seurat_clusters_sortpop"
shm_trans   <- "none"   # "none" or "sqrt"

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

cluster_groups <- list(fig1_cluster6  = c("6_P5",  "6_P6",  "6_P8", "6_P9"),
                       fig2_cluster4  = c("4_P5",  "4_P6",  "4_P8", "4_P9"),
                       fig3_cluster7  = c("7_P5",  "7_P6",  "7_P8", "7_P9"),
                       fig4_cluster10 = c("10_P5", "10_P6", "10_P9"))

group_titles <- c(fig1_cluster6  = "Cluster 6",
                  fig2_cluster4  = "Cluster 4",
                  fig3_cluster7  = "Cluster 7",
                  fig4_cluster10 = "Cluster 10")
  
target_clusters <- unlist(cluster_groups, use.names = FALSE)

cluster_colours <- c(
  "6_P5"  = "#1B7837", "6_P6"  = "#4DAC26", "6_P8"  = "#A6D96A", "6_P9"  = "#D9F0A3",
  "4_P5"  = "#2166AC", "4_P6"  = "#4393C3", "4_P8"  = "#92C5DE", "4_P9"  = "#D1E5F0",
  "7_P5"  = "#762A83", "7_P6"  = "#9970AB", "7_P8"  = "#C2A5CF", "7_P9"  = "#E7D4E8",
  "10_P5" = "#B2182B", "10_P6" = "#D6604D", "10_P9" = "#F4A582")

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
.tf  <- function(y) if (shm_trans == "sqrt") sqrt(pmax(y, 0)) else y
.itf <- function(y) if (shm_trans == "sqrt") pmax(y, 0)^2      else y

tidy_emm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj))
  est <- intersect(c("emmean", "response", "estimate"), names(s))[1]
  lo  <- intersect(c("lower.CL", "asymp.LCL", "LCL"), names(s))[1]
  hi  <- intersect(c("upper.CL", "asymp.UCL", "UCL"), names(s))[1]
  s$shm_est <- .itf(s[[est]])
  s$lcl     <- .itf(s[[lo]])
  s$ucl     <- .itf(s[[hi]])
  s
}

# ══════════════════════════════════════════════════════════════════════════════
# 0) Cell-level input restricted to target clusters
# ══════════════════════════════════════════════════════════════════════════════
.shm_raw <- seurat.obj@meta.data[[shm_var]]
shm_numeric <- if (is.factor(.shm_raw)) as.numeric(as.character(.shm_raw)) else as.numeric(.shm_raw)

shm_cells <- seurat.obj@meta.data %>%
  mutate(
    .shm = shm_numeric,
    .cl  = as.character(.data[[cluster_col]])
  ) %>%
  filter(.cl %in% target_clusters, !is.na(.shm)) %>%
  transmute(
    donor,
    cluster = .cl,
    shm = .shm
  )

cat("Cells retained (non-NA SHM, in target clusters):", nrow(shm_cells), "\n")
cat("Cells removed:", ncol(seurat.obj) - nrow(shm_cells), "\n")

# donor × cluster pseudobulk
shm_donor_all <- shm_cells %>%
  group_by(donor, cluster) %>%
  summarise(n_cells  = n(), mean_shm = mean(shm),
            sd_shm = sd(shm), .groups = "drop") %>%
  mutate(sem_shm = sd_shm / sqrt(n_cells),
         included_in_model = n_cells >= min_cells)

write.csv(shm_donor_all,
          paste0(graphs.dir.out, "SHM_clusterGroups_donor_means_ALL.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# 1) RUN PER GROUP
# ══════════════════════════════════════════════════════════════════════════════
for (group_id in names(cluster_groups)) {
  
  clusters <- cluster_groups[[group_id]]
  plot_title <- group_titles[[group_id]]
  
  cat("\n=======================================================\n")
  cat("Group:", group_id, "—", plot_title, "\n")
  cat("Clusters:", paste(clusters, collapse = ", "), "\n")
  cat("=======================================================\n")
  
  dat <- shm_donor_all %>%
    filter(cluster %in% clusters, n_cells >= min_cells) %>%
    mutate(cluster = factor(as.character(cluster), levels = clusters),
           y = .tf(mean_shm)) %>%
    droplevels()
  
  if (nrow(dat) == 0 || n_distinct(dat$cluster) < 2) {
    warning("Skipping ", group_id, ": insufficient data after filtering.")
    next
  }
  
  # donor counts per level
  cluster_n <- dat %>%
    group_by(cluster) %>%
    summarise(n_donors    = n_distinct(donor),
              total_cells = sum(n_cells),
              .groups     = "drop") %>%
      
    tidyr::complete(cluster = factor(clusters, levels = clusters),
                    fill = list(n_donors = 0L, total_cells = 0L))
  
  # optional: require >= min_donors_per_cluster donors per cluster level
  keep_levels <- cluster_n %>%
    filter(n_donors >= min_donors_per_cluster) %>%
    pull(cluster) %>%
    as.character()
  
  dat <- dat %>% filter(as.character(cluster) %in% keep_levels) %>% droplevels()
  cluster_n <- cluster_n %>% filter(as.character(cluster) %in% keep_levels) %>% droplevels()
  
  if (nrow(dat) == 0 || n_distinct(dat$cluster) < 2) {
    warning("Skipping ", group_id, ": <2 cluster levels with ≥",
            min_donors_per_cluster, " donors after filtering.")
    next
  }
  
  cat("Keeping levels:", paste(levels(dat$cluster), collapse = ", "), "\n")
  print(as.data.frame(cluster_n))
  
  # ════════════════════════════════════════════════════════════════════════════
  # 2) FIT MODEL — weighted LMM (fallback weighted LM if singular)
  # ════════════════════════════════════════════════════════════════════════════
  m <- tryCatch(lmerTest::lmer(y ~ cluster + (1 | donor), data = dat,
                               weights = n_cells, REML = TRUE),
                error = function(e) { message("LMM errored: ", e$message); NULL })
  
  model_used <- "weighted LMM: y ~ cluster + (1|donor)"
  singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)
  
  if (is.null(m) || singular) {
    if (singular) message("Donor variance ~ 0 (singular fit) — dropping random intercept.")
    m <- lm(y ~ cluster, data = dat, weights = n_cells)
    model_used <- "weighted LM: y ~ cluster (donor RE singular / LMM failed)"
  }
  
  is_mm <- inherits(m, "merMod")
  cat("\n--- MODEL:", model_used, "---\n")
  print(summary(m))
  
  # ════════════════════════════════════════════════════════════════════════════
  # 3) OMNIBUS TEST
  # ════════════════════════════════════════════════════════════════════════════
  if (is_mm) {
    m_ml  <- update(m, REML = FALSE)
    m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                            weights = n_cells, REML = FALSE)
    omnibus <- as.data.frame(anova(m0_ml, m_ml))
    p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
    omnibus_p <- omnibus[[p_col]][2]
    omnibus_type <- "LRT (ML refit)"
  } else {
    m0 <- lm(y ~ 1, data = dat, weights = n_cells)
    omnibus <- as.data.frame(anova(m0, m))
    p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
    omnibus_p <- omnibus[[p_col]][2]
    omnibus_type <- "F test"
  }
  
  # ════════════════════════════════════════════════════════════════════════════
  # 4) EMMEANS + PAIRWISE (BH)
  # ════════════════════════════════════════════════════════════════════════════
  dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
  emm <- emmeans(m, ~ cluster, df = dendf)
  emm_resp <- tidy_emm(emm) %>% left_join(cluster_n, by = "cluster")
  
  pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
  stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]
  pwc <- pwc_raw %>%
    select(contrast, estimate_diff = estimate, SE, df,
           stat = all_of(stat_col), p.adj = p.value) %>%
    mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
    separate(contrast_clean, into = c("group1", "group2"),
             sep = " - ", remove = TRUE) %>%
    mutate(p.adj.signif = star(p.adj)) %>%
    arrange(p.adj)
  
  # ════════════════════════════════════════════════════════════════════════════
  # 5) PLOT
  # ════════════════════════════════════════════════════════════════════════════
  y_data_max <- max(c(dat$mean_shm, emm_resp$ucl), na.rm = TRUE)
  step <- max(0.07 * y_data_max, 0.4)
  
  pwc_sig <- pwc %>%
    filter(p.adj < 0.05) %>%
    mutate(group1 = factor(group1, levels = levels(dat$cluster)),
           group2 = factor(group2, levels = levels(dat$cluster))) %>%
    arrange(group1, group2) %>%
    mutate(y.position = y_data_max + step * seq_len(n()))
  
  y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else y_data_max * 1.08
  
  x_labs <- setNames(paste0(cluster_n$cluster, "\n(n=", cluster_n$n_donors, ")"),
                     as.character(cluster_n$cluster))
  
  p <- ggplot(dat, aes(x = cluster, y = mean_shm)) +
    geom_boxplot(aes(fill = cluster), outlier.shape = NA, alpha = 0.6,
                 colour = "grey30", width = 0.6) +
    geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.75, colour = "grey15") +
    geom_errorbar(data = emm_resp,
                  aes(x = cluster, ymin = lcl, ymax = ucl),
                  width = 0.2, linewidth = 0.7, colour = "black",
                  inherit.aes = FALSE) +
    geom_point(data = emm_resp, aes(x = cluster, y = shm_est),
               shape = 23, size = 3.5, fill = "white", colour = "black",
               stroke = 1, inherit.aes = FALSE) +
    {if (nrow(pwc_sig) > 0)
      stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                         tip.length = 0.01, hide.ns = TRUE,
                         size = 6, bracket.size = 0.6, vjust = 0.4)} +
    scale_fill_manual(values = cluster_colours, guide = "none", drop = FALSE) +
    scale_size_continuous(name   = "Cells",
                          range  = c(1.5, 6),
                          trans  = "log10",
                          breaks = c(20, 100, 200, 400, 1000, 4000),
                          limits = c(20, 4000)) +
      
    scale_x_discrete(labels = x_labs, drop = FALSE) +
    coord_cartesian(ylim = c(0, y_top)) +
    labs(title    = paste0(plot_title, ": VH SHM by Sort Population"),
         subtitle = sprintf(
           "%s | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
           model_used, n_distinct(dat$donor), nrow(dat), min_cells,
           omnibus_type, format.pval(omnibus_p, digits = 3, eps = 1e-16)),
         caption  = "Points = donor mean % SHM (size = cells sequenced, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts within group.",
         x = "seurat_clusters_sortpop (n donors)",
         y = "Mean % VH SHM per donor") +
    theme_classic()
  
  print(p)
  
  ggsave(paste0("SHM_", group_id, "_weightedLMM_boxplot.png"),
         plot = p, path = graphs.dir.out, device = "png",
         width = 8, height = 6, units = "in", dpi = 300)
  # ══════════════════════════════════════════════════════════════════════════════
  # DIAGNOSTICS — residual plot only 
  # ══════════════════════════════════════════════════════════════════════════════
  png(paste0(graphs.dir.out, "SHM_", group_id, "_LLM_residuals.png"),
      width = 9, height = 4.5, units = "in", res = 300)
  
  op <- par(mfrow = c(1, 2))
  rs <- residuals(m)
  ft <- fitted(m)
  plot(ft, rs, xlab = "Fitted", ylab = "Residual",
       main = "Residuals vs fitted"); abline(h = 0, lty = 2)
  qqnorm(rs, main = "Normal Q-Q"); qqline(rs)
  par(op); dev.off()
  # outputs
  pre <- paste0(graphs.dir.out, "SHM_", group_id, "_")
  write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
  write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
  write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
  write.csv(dat %>% select(-y), paste0(pre, "donor_means_USED.csv"), row.names = FALSE)
  write.csv(as.data.frame(summary(m)$coefficients) %>% rownames_to_column("term"),
            paste0(pre, "coefficients.csv"), row.names = FALSE)
  
  info <- data.frame(analysis            = "SHM_by_clusterGroup",
                     group_id            = group_id,
                     plot_title          = plot_title,
                     clusters            = paste(levels(dat$cluster), collapse = "; "),
                     model               = model_used,
                     transform           = shm_trans,
                     formula             = paste(deparse(formula(m)), collapse = " "),
                     min_cells_per_obs   = min_cells,
                     min_donors_per_lvl  = min_donors_per_cluster,
                     n_donors            = n_distinct(dat$donor),
                     n_observations      = nrow(dat),
                     n_clusters_modelled = n_distinct(dat$cluster),
                     total_cells         = sum(dat$n_cells),
                     omnibus_type        = omnibus_type,
                     omnibus_p           = omnibus_p,
                     contrast_stat       = stat_col,
                     n_comparisons       = nrow(pwc),
                     n_sig_BH0.05        = sum(pwc$p.adj < 0.05))
    
  write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)
  
  cat("Saved outputs for ", group_id, " to: ", pre, "\n", sep = "")
}

cat("\n=== SHM CLUSTER-GROUP ANALYSIS (weighted LMM) COMPLETE ===\n")
rm(shm_numeric, .shm_raw)

#FIGURES 3A, 3C, S7 Key gene expression boxplot by atypical and classical memory-------------

# ══════════════════════════════════════════════════════════════════════════════
# Normalized gene expression by B cell subset — weighted LMM on donor-level means
#
#   mean_expr ~ pop + (1 | donor), weights = n_cells
#
# - Uses donor x subset pseudobulk means (one point per donor per subset)
# - Weight = number of cells contributing to that mean
# - Model: lmerTest::lmer with donor random intercept; falls back to weighted lm
# - Plot: boxplot + jitter sized by n_cells + marginal mean ± 95% CI +
#         BH-adjusted pairwise brackets
# ══════════════════════════════════════════════════════════════════════════════

emm_options(lmerTest.limit = 20000, pbkrtest.limit = 20000)

# ══════════════════════════════════════════════════════════════════════════════
# ANALYSIS SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells    <- 20
subset_col   <- "subset"
assay_use    <- "RNA"

genes_of_interest <- c("TBX21","ITGAX","ZEB2","FCRL5","FGR","SOX5","CD27","AIM2",
                       "TNFRSF13B","ARID3A","KLF6","JUNB","POU2F2","PLEK","LITAF")

# ONLY normalized expression
lyr <- list(layer = "data",
            label = "normalized",
            y_label = "Mean normalized expression (log)",
            title_suffix = "Normalized expression",
            file_suffix = "normalized")

expr_trans <- "none"   # keep "none" for normalized; "sqrt" optional

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# ══════════════════════════════════════════════════════════════════════════════
# SUBSETS + COLOURS
# ══════════════════════════════════════════════════════════════════════════════
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic")
pop_colours <- c("dn2"         = "#00BA42",
                 "atyp4"       = "#00BBDB",
                 "atyp7"       = "#00D4A1",
                 "atyp10"      = "#9B8EFF",
                 "mem_classic" = "#529EFF")
  
# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
.tf  <- function(y) if (expr_trans == "sqrt") sqrt(pmax(y, 0)) else y
.itf <- function(y) if (expr_trans == "sqrt") pmax(y, 0)^2      else y

tidy_emm_lmm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj))
  est <- intersect(c("emmean", "response", "estimate"), names(s))[1]
  lo  <- intersect(c("lower.CL", "asymp.LCL", "LCL"),   names(s))[1]
  hi  <- intersect(c("upper.CL", "asymp.UCL", "UCL"),   names(s))[1]
  s$expr_est <- .itf(s[[est]])
  s$lcl      <- .itf(s[[lo]])
  s$ucl      <- .itf(s[[hi]])
  s
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN LOOP: gene (normalized layer only)
# ══════════════════════════════════════════════════════════════════════════════
for (gene in genes_of_interest) {
  
  cat("\n=======================================================\n")
  cat("Gene:", gene, "\n")
  cat("=======================================================\n")
  
  # ── 0) Extract normalized expression vector for this gene ───────────────────
  expr_vec <- GetAssayData(seurat.obj, assay = assay_use, layer = lyr$layer)[gene, ]
  expr_vec <- as.numeric(expr_vec)
  
  # ── 1) Cell-level table (never modifies seurat.obj) ─────────────────────────
  expr_cells <- seurat.obj@meta.data %>%
    transmute(
      donor = .data$donor,
      pop   = as.character(.data[[subset_col]]),
      expr  = expr_vec
    ) %>%
    filter(pop %in% subset.levels, !is.na(expr)) %>%
    mutate(pop = factor(pop, levels = subset.levels))
  
  cat("  Cells retained (non-NA expr, defined subsets):", nrow(expr_cells), "\n")
  cat("  Cells removed:", ncol(seurat.obj) - nrow(expr_cells), "\n")
  
  # ── 2) Donor x subset pseudobulk (modelling unit) ───────────────────────────
  expr_donor_all <- expr_cells %>%
    group_by(donor, pop) %>%
    summarise(n_cells     = n(),
              mean_expr   = mean(expr),
              median_expr = median(expr),
              sd_expr     = sd(expr),
              .groups     = "drop") %>%
    mutate(sem_expr = sd_expr / sqrt(n_cells), included_in_model = n_cells >= min_cells)
  
  write.csv(expr_donor_all,
            file = paste0(graphs.dir.out, gene, "_expr_donor_means_ALL_", lyr$file_suffix, ".csv"),
            row.names = FALSE)
  
  # ── 3) Modelling data ───────────────────────────────────────────────────────
  dat <- expr_donor_all %>%
    filter(n_cells >= min_cells) %>%
    mutate(pop = factor(as.character(pop), levels = subset.levels),
           y   = .tf(mean_expr)) %>%
    droplevels()
  
  if (nrow(dat) == 0 || dplyr::n_distinct(dat$pop) < 2) {
    message("  Skipping ", gene, ": insufficient data after filtering.")
    next
  }
  
  pop_n <- dat %>%
    group_by(pop) %>%
    summarise(n_donors = n_distinct(donor),
              total_cells = sum(n_cells),
              .groups = "drop") %>%
    tidyr::complete(pop = factor(subset.levels, levels = subset.levels),
                    fill = list(n_donors = 0L, total_cells = 0L))
  
  cat("  Donors contributing (n =", n_distinct(dat$donor), ")\n")
  cat("  Observations (>= ", min_cells, " cells): ", nrow(dat), "\n", sep = "")
  
  # ── 4) Fit model (weighted LMM; fallback weighted LM) ───────────────────────
  m <- tryCatch(lmerTest::lmer(y ~ pop + (1 | donor), data = dat,
                               weights = n_cells, REML = TRUE),
                error = function(e) { message("  LMM errored: ", e$message); NULL })
    
  model_used <- "weighted LMM: y ~ pop + (1|donor)"
  singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)
  
  if (is.null(m) || singular) {
    if (singular) message("  Donor variance ~ 0 (singular fit) — dropping random intercept.")
    m <- lm(y ~ pop, data = dat, weights = n_cells)
    model_used <- "weighted LM: y ~ pop (donor RE singular / LMM failed)"
  }
  
  is_mm <- inherits(m, "merMod")
  
  cat("\n  --- MODEL:", model_used, "---\n")
  print(summary(m))
  
  # ── 5) Omnibus test for subset effect ───────────────────────────────────────
  if (is_mm) {
    m_ml  <- update(m, REML = FALSE)
    m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                            weights = n_cells, REML = FALSE)
    omnibus <- as.data.frame(anova(m0_ml, m_ml))
    omnibus$model <- rownames(omnibus)
    p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
    omnibus_p <- omnibus[[p_col]][2]
    omnibus_type <- "LRT (ML refit)"
  } else {
    m0 <- lm(y ~ 1, data = dat, weights = n_cells)
    omnibus <- as.data.frame(anova(m0, m))
    omnibus$model <- c("null", "pop")
    p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
    omnibus_p <- omnibus[[p_col]][2]
    omnibus_type <- "F test"
  }
  
  cat("\n  --- OMNIBUS", omnibus_type, "(effect of subset) ---\n")
  print(omnibus)
  cat("  Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")
  
  # ── 6) Marginal means + pairwise contrasts (BH) ─────────────────────────────
  dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
  emm <- emmeans(m, ~ pop, df = dendf)
  
  emm_resp <- tidy_emm_lmm(emm) %>%
    left_join(pop_n, by = "pop")
  
  pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
  stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]
  
  contrast_stat <- ifelse(is.na(stat_col) || length(stat_col) == 0, NA_character_, stat_col)
  
  pwc <- pwc_raw %>%
    select(contrast, estimate_diff = estimate, SE, df,
           stat = all_of(stat_col), p.adj = p.value) %>%
    mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
    separate(contrast_clean, into = c("group1", "group2"),
             sep = " - ", remove = TRUE) %>%
    mutate(p.adj.signif = star(p.adj)) %>%
    arrange(p.adj)
  
  # Save stats
  pre <- paste0(graphs.dir.out, gene, "_", lyr$file_suffix, "_")
  write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
  write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
  write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
  write.csv(dat %>% select(-y), paste0(pre, "donor_means_USED.csv"), row.names = FALSE)
  write.csv(data.frame(gene = gene,
                       layer = lyr$layer,
                       model_used = model_used,
                       is_mm = is_mm,
                       singular = singular,
                       contrast_stat = contrast_stat,
                       min_cells = min_cells,
                       n_donors = n_distinct(dat$donor),
                       n_observations = nrow(dat)),
            file = paste0(pre, "modelinfo.csv"), row.names = FALSE)
  
  # ── 7) Figure ───────────────────────────────────────────────────────────────
  
  # Baseline top of the data (donor means + model CI)
  y_data_max <- max(c(dat$mean_expr, emm_resp$ucl), na.rm = TRUE)
  y_data_min <- min(dat$mean_expr, na.rm = TRUE)
  
  # Make brackets closer together:
  # - small absolute minimum (works when expression ~ 0)
  # - small relative amount (works when expression is larger)
  step <- max(0.04 * (y_data_max - y_data_min), 0.05)
  
  pwc_sig <- pwc %>%
    filter(p.adj < 0.05) %>%
    mutate(group1 = factor(group1, levels = levels(dat$pop)),
           group2 = factor(group2, levels = levels(dat$pop))) %>%
    arrange(group1, group2) %>%
    mutate(y.position = y_data_max + step * seq_len(n()),
           label_y    = y.position + 0.20 * step)   # <-- stars just above bracket; tune 0.20
  
  pwc_sig <- pwc_sig %>% mutate(blank_label = "")
  # Do NOT let brackets dictate a huge ylim.
  # Add only modest headroom above the highest of (data, brackets).
  bracket_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) else y_data_max
  y_top <- max(y_data_max * 1.05, bracket_top + step)  # small headroom
  
  x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                     as.character(pop_n$pop))
  
  p <- ggplot(dat, aes(x = pop, y = mean_expr)) +
    geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
                 colour = "grey30", width = 0.6) +
    geom_jitter(aes(size = n_cells),
                width = 0.15, alpha = 0.75, colour = "grey15") +
    geom_errorbar(data = emm_resp,
                  aes(x = pop, ymin = lcl, ymax = ucl),
                  width = 0.2, linewidth = 0.7, colour = "black",
                  inherit.aes = FALSE) +
    geom_point(data = emm_resp,
               aes(x = pop, y = expr_est),
               shape = 23, size = 3.5, fill = "white", colour = "black",
               stroke = 1, inherit.aes = FALSE) +
    {if (nrow(pwc_sig) > 0)
      stat_pvalue_manual(pwc_sig,
                         label = "blank_label",  # <- brackets only (no stars)
                         tip.length = 0.008,
                         hide.ns = TRUE,
                         bracket.size = 0.6)} +
    {if (nrow(pwc_sig) > 0)
      geom_text(data = pwc_sig,
                aes(x = (as.numeric(group1) + as.numeric(group2))/2,
                    y = label_y,
                    label = p.adj.signif),
                inherit.aes = FALSE,
                size = 6)} +
    scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
    scale_size_continuous(name   = "Cells",
                          range  = c(1.5, 6),
                          trans  = "log10",
                          breaks = c(20, 100, 200, 400, 1000, 4000),
                          limits = c(20, 4000)) +
    scale_x_discrete(labels = x_labs, drop = FALSE) +
    coord_cartesian(ylim = c(min(0, y_data_min), y_top)) +
    labs(title = paste0(gene, " expression by B cell subset"),
         subtitle = sprintf("%s | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
                            model_used, n_distinct(dat$donor), nrow(dat), 
                            min_cells, omnibus_type,
                            format.pval(omnibus_p, digits = 3, eps = 1e-16)),
      caption  = "Points = donor mean expression (size = cells sequenced, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
      x = "B cell subset (n donors)",
      y = lyr$y_label) +
    theme_classic() +
    theme(axis.text.x     = element_text(size = 11),
          axis.text.y     = element_text(size = 12),
          axis.title      = element_text(size = 13, face = "bold"),
          plot.title      = element_text(size = 15, face = "bold"),
          plot.subtitle   = element_text(size = 9),
          plot.caption    = element_text(size = 8, hjust = 0),
          legend.position = "right")
  
  print(p)
  
  ggsave(paste0(graphs.dir.out, gene, "_expr_LMM_donor_boxplot_", lyr$file_suffix, ".png"),
         plot = p, device = "png", width = 8, height = 6, units = "in", dpi = 300)
  
  cat("  Saved plot for ", gene, "\n", sep = "")
}

cat("\n=== NORMALIZED GENE EXPRESSION SUBSET ANALYSIS COMPLETE ===\n")

#FIGURE 4B, 4C, S9, S10, S11, S12 key gene expression box plots by cluster_sortpop

# ══════════════════════════════════════════════════════════════════════════════
# Normalized gene expression by SORTPOP within cluster-groups — weighted LMM
#
#   mean_expr ~ sortpop + (1 | donor), weights = n_cells
#
# - Uses donor x sortpop pseudobulk means (one point per donor per sortpop)
# - Cells are restricted to each cluster-group (cluster6/4/7/10) defined by
#   values in seurat.obj@meta.data$seurat_clusters_sortpop (e.g., "6_P6")
# - sortpop is parsed from the suffix (P5/P6/P8/P9)
# - Model: lmerTest::lmer with donor random intercept; fallback weighted lm
# - Plot: same structure as your subset plots (box + jitter sized by n_cells +
#   marginal mean ± 95% CI + BH pairwise brackets)
# ══════════════════════════════════════════════════════════════════════════════

emm_options(lmerTest.limit = 20000, pbkrtest.limit = 20000)

# ══════════════════════════════════════════════════════════════════════════════
# SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells <- 20
assay_use <- "RNA"
layer_use <- "data"         # normalized expression
expr_trans <- "none"        # "none" or "sqrt" (usually "none" for normalized)

genes_of_interest <- c("TBX21","ITGAX","ZEB2","FCRL5","FGR","SOX5","CD27","AIM2",
                       "TNFRSF13B","ARID3A","KLF6","JUNB","POU2F2","PLEK","LITAF")

cluster_groups <- list(list(name = "cluster6",  clusters = c("6_P5",  "6_P6",  "6_P8",  "6_P9")),
                       list(name = "cluster4",  clusters = c("4_P5",  "4_P6",  "4_P8",  "4_P9")),
                       list(name = "cluster7",  clusters = c("7_P5",  "7_P6",  "7_P8",  "7_P9")),
                       list(name = "cluster10", clusters = c("10_P5", "10_P6", "10_P9")))

sortpop_colors <- c("P5" = "#E69F00","P6" = "#56B4E9", "P8" = "#009E73", "P9" = "#CC79A7")

# This is the metadata column containing labels like "6_P6"
cluster_col <- "seurat_clusters_sortpop"

if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS
# ══════════════════════════════════════════════════════════════════════════════
.tf  <- function(y) if (expr_trans == "sqrt") sqrt(pmax(y, 0)) else y
.itf <- function(y) if (expr_trans == "sqrt") pmax(y, 0)^2      else y

tidy_emm_lmm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj))
  est <- intersect(c("emmean", "response", "estimate"), names(s))[1]
  lo  <- intersect(c("lower.CL", "asymp.LCL", "LCL"),   names(s))[1]
  hi  <- intersect(c("upper.CL", "asymp.UCL", "UCL"),   names(s))[1]
  s$expr_est <- .itf(s[[est]])
  s$lcl      <- .itf(s[[lo]])
  s$ucl      <- .itf(s[[hi]])
  s
}

# ══════════════════════════════════════════════════════════════════════════════
# MAIN: cluster-group x gene
# ══════════════════════════════════════════════════════════════════════════════
for (grp in cluster_groups) {
  
  grp_name <- grp$name
  grp_clusters <- grp$clusters
  
  cat("\n=======================================================\n")
  cat("Cluster group:", grp_name, "\n")
  cat("Using labels:", paste(grp_clusters, collapse = ", "), "\n")
  cat("=======================================================\n")
  
  # Identify which cells are in this cluster group based on seurat_clusters_sortpop
  cl_all <- as.character(seurat.obj@meta.data[[cluster_col]])
  in_grp <- cl_all %in% grp_clusters
  
  if (!any(in_grp)) {
    message("No cells found for ", grp_name, " in meta column '", cluster_col, "'. Skipping.")
    next
  }
  
  # sortpop = suffix after "_": "6_P6" -> "P6"
  sortpop_all <- sub("^.*_", "", cl_all[in_grp])
  sortpop_levels <- intersect(c("P5","P6","P8","P9"), sort(unique(sortpop_all)))
  sortpop_colors_use <- sortpop_colors[sortpop_levels]
  
  for (gene in genes_of_interest) {
    
    cat("\n  Gene:", gene, "\n")
    
    # ── 0) Extract expression vector and subset to group cells ────────────────
    expr_all <- GetAssayData(seurat.obj, assay = assay_use, layer = layer_use)[gene, ]
    expr_all <- as.numeric(expr_all)
    
    expr_cells <- seurat.obj@meta.data[in_grp, , drop = FALSE] %>%
      transmute(donor   = .data$donor,
                sortpop = sortpop_all,
                expr    = expr_all[in_grp]) %>%
      filter(!is.na(expr), sortpop %in% sortpop_levels) %>%
      mutate(sortpop = factor(sortpop, levels = sortpop_levels))
    
    if (nrow(expr_cells) == 0) {
      message("  No data after filtering for ", gene, " in ", grp_name, ". Skipping gene.")
      next
    }
    
    # ── 1) Donor x sortpop pseudobulk means ───────────────────────────────────
    expr_donor_all <- expr_cells %>%
      group_by(donor, sortpop) %>%
      summarise(n_cells     = n(),
                mean_expr   = mean(expr),
                median_expr = median(expr),
                sd_expr     = sd(expr),
                .groups     = "drop") %>%
      mutate(sem_expr          = sd_expr / sqrt(n_cells),
             included_in_model = n_cells >= min_cells)
    
    pre <- paste0(graphs.dir.out, grp_name, "_", gene, "_", layer_use, "_")
    
    write.csv(expr_donor_all, paste0(pre, "donor_means_ALL.csv"), row.names = FALSE)
    
    # ── 2) Modelling data ─────────────────────────────────────────────────────
    dat <- expr_donor_all %>%
      filter(n_cells >= min_cells) %>%
      mutate(sortpop = factor(as.character(sortpop), levels = sortpop_levels),
             y = .tf(mean_expr)) %>%
      droplevels()
        
    if (nrow(dat) == 0 || dplyr::n_distinct(dat$sortpop) < 2) {
      message("  Skipping ", grp_name, " / ", gene, ": insufficient data after min_cells filter.")
      next
    }
    
    pop_n <- dat %>%
      group_by(sortpop) %>%
      summarise(n_donors = n_distinct(donor),
                total_cells = sum(n_cells),
                .groups = "drop") %>%
      tidyr::complete(sortpop = factor(sortpop_levels, levels = sortpop_levels),
                      fill = list(n_donors = 0L, total_cells = 0L))
    
    # ── 3) Fit model (weighted LMM; fallback weighted LM) ─────────────────────
    m <- tryCatch(lmerTest::lmer(y ~ sortpop + (1 | donor), data = dat, 
                                 weights = n_cells, REML = TRUE),
                  error = function(e) { message("  LMM errored: ", e$message); NULL })
    
    model_used <- "weighted LMM: y ~ sortpop + (1|donor)"
    singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)
    
    if (is.null(m) || singular) {
      if (singular) message("  Donor variance ~ 0 (singular fit) — dropping random intercept.")
      m <- lm(y ~ sortpop, data = dat, weights = n_cells)
      model_used <- "weighted LM: y ~ sortpop (donor RE singular / LMM failed)"
    }
    
    is_mm <- inherits(m, "merMod")
    cat("  Model:", model_used, "\n")
    
    # ── 4) Omnibus test ───────────────────────────────────────────────────────
    if (is_mm) {
      m_ml  <- update(m, REML = FALSE)
      m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat, weights = n_cells, REML = FALSE)
      omnibus <- as.data.frame(anova(m0_ml, m_ml))
      p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
      omnibus_p <- omnibus[[p_col]][2]
      omnibus_type <- "LRT (ML refit)"
    } else {
      m0 <- lm(y ~ 1, data = dat, weights = n_cells)
      omnibus <- as.data.frame(anova(m0, m))
      p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
      omnibus_p <- omnibus[[p_col]][2]
      omnibus_type <- "F test"
    }
    
    # ── 5) Marginal means + pairwise contrasts (BH) ───────────────────────────
    dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
    emm <- emmeans(m, ~ sortpop, df = dendf)
    
    emm_resp <- tidy_emm_lmm(emm) %>%
      left_join(pop_n, by = "sortpop")
    
    pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
    stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]
    contrast_stat <- ifelse(is.na(stat_col) || length(stat_col) == 0, NA_character_, stat_col)
    
    pwc <- pwc_raw %>%
      select(contrast, estimate_diff = estimate, SE, df,
             stat = all_of(stat_col), p.adj = p.value) %>%
      mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
      separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
      mutate(p.adj.signif = star(p.adj)) %>%
      arrange(p.adj)
    
    # ── Save outputs ──────────────────────────────────────────────────────────
    write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
    write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
    write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
    write.csv(dat %>% select(-y), paste0(pre, "donor_means_USED.csv"), row.names = FALSE)
    
    write.csv(data.frame(cluster_group  = grp_name,
                         gene           = gene,
                         layer          = layer_use,
                         model_used     = model_used,
                         is_mm          = is_mm,
                         singular       = singular,
                         contrast_stat  = contrast_stat,
                         min_cells      = min_cells,
                         n_donors       = n_distinct(dat$donor),
                         n_observations = nrow(dat),
                         omnibus_type   = omnibus_type,
                         omnibus_p      = omnibus_p),
    file = paste0(pre, "modelinfo.csv"), row.names = FALSE)
      
    # ── 6) Plot ───────────────────────────────────────────────────────────────
    y_data_max <- max(c(dat$mean_expr, emm_resp$ucl), na.rm = TRUE)
    y_data_min <- min(dat$mean_expr, na.rm = TRUE)
    
    step <- max(0.04 * (y_data_max - y_data_min), 0.05)
    
    pwc_sig <- pwc %>%
      filter(p.adj < 0.05) %>%
      mutate(group1 = factor(group1, levels = sortpop_levels),
             group2 = factor(group2, levels = sortpop_levels)) %>%
      arrange(group1, group2) %>%
      mutate(y.position  = y_data_max + step * seq_len(n()),
             label_y     = y.position + 0.20 * step,
             blank_label = "")
    
    bracket_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) else y_data_max
    y_top <- max(y_data_max * 1.05, bracket_top + step)
    
    x_labs <- setNames(paste0(pop_n$sortpop, "\n(n=", pop_n$n_donors, ")"),
                       as.character(pop_n$sortpop))
    
    p <- ggplot(dat, aes(x = sortpop, y = mean_expr)) +
      geom_boxplot(aes(fill = sortpop), outlier.shape = NA, alpha = 0.6,
                   colour = "grey30", width = 0.6) +
      geom_jitter(aes(size = n_cells),
                  width = 0.15, alpha = 0.75, colour = "grey15") +
      geom_errorbar(data = emm_resp,
                    aes(x = sortpop, ymin = lcl, ymax = ucl),
                    width = 0.2, linewidth = 0.7, colour = "black",
                    inherit.aes = FALSE) +
      geom_point(data = emm_resp,
                 aes(x = sortpop, y = expr_est),
                 shape = 23, size = 3.5, fill = "white", colour = "black",
                 stroke = 1, inherit.aes = FALSE) +
      {if (nrow(pwc_sig) > 0)
        stat_pvalue_manual(pwc_sig,
                           label = "blank_label",  # brackets only
                           tip.length = 0.008,
                           hide.ns = TRUE,
                           bracket.size = 0.6)} +
      {if (nrow(pwc_sig) > 0)
        geom_text(data = pwc_sig,
                  aes(x = (as.numeric(group1) + as.numeric(group2)) / 2,
                      y = label_y,
                      label = p.adj.signif),
                  inherit.aes = FALSE,
                  size = 6)} +
      scale_fill_manual(values = sortpop_colors_use, guide = "none", drop = FALSE) +
      scale_size_continuous(name   = "Cells",
                            range  = c(1.5, 6),
                            trans  = "log10",
                            breaks = c(20, 100, 200, 400, 1000, 4000),
                            limits = c(min_cells, 4000)) +
      scale_x_discrete(labels = x_labs, drop = FALSE) +
      coord_cartesian(ylim = c(min(0, y_data_min), y_top)) +
      labs(title    = paste0(gene, " normalized expression — ", grp_name),
           subtitle = sprintf("%s | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
                              model_used, n_distinct(dat$donor), nrow(dat), min_cells, omnibus_type,
                              format.pval(omnibus_p, digits = 3, eps = 1e-16)),
           caption  = paste0("Cells restricted to: ", paste(grp_clusters, collapse = ", "), "\n",
                             "Points = donor mean expression (size = cells sequenced, log scale).\n",
                             "Diamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts."),
           x = "Sort population (n donors)",
           y = "Mean normalized expression (log)") +
      theme_classic() +
      theme(axis.text.x     = element_text(size = 11),
            axis.text.y     = element_text(size = 12),
            axis.title      = element_text(size = 13, face = "bold"),
            plot.title      = element_text(size = 15, face = "bold"),
            plot.subtitle   = element_text(size = 9),
            plot.caption    = element_text(size = 8, hjust = 0),
            legend.position = "right")
    
    print(p)
    
    ggsave(paste0(pre, "boxplot.png"), plot = p, device = "png",
           width = 8, height = 6, units = "in", dpi = 300)
    
    cat("  Saved:", paste0(pre, "boxplot.png"), "\n")
  }
}

cat("\n=== CLUSTER-GROUP EXPRESSION ANALYSIS COMPLETE ===\n")

#FIGURE 7A Shannon Diversity of subsets

#Need bcr.fun.df for clonotype analysis below
# ── Rebuild bcr.fun.df with donor and fewer_clusters_sortpop ─────────────────

bcr.fun.df <- data.frame(barcodes                = colnames(seurat.obj@assays[["RNA"]]),
                         donor                   = seurat.obj@meta.data[["donor"]],
                         clonal_expansion        = seurat.obj@meta.data[["clonal.expansion"]],
                         shmVH                   = seurat.obj@meta.data[["shm.VH"]],
                         shmVL                   = seurat.obj@meta.data[["shm.VL"]],
                         donor_clonotype         = seurat.obj@meta.data[["donor.clonotype"]],
                         isotypeVH               = seurat.obj@meta.data[["isotype.IgH"]],
                         isotypeVL               = seurat.obj@meta.data[["isotype.IgL"]],
                         vh_geneID               = seurat.obj@meta.data[["VH.geneID"]],
                         vl_geneID               = seurat.obj@meta.data[["VL.geneID"]],
                         seurat_clusters         = seurat.obj@meta.data[["seurat_clusters"]],
                         subset                  = seurat.obj@meta.data[["subset"]],
                         seurat_clusters_sortpop = seurat.obj@meta.data[["seurat_clusters_sortpop"]])
  
dim(bcr.fun.df) 
head(bcr.fun.df)
#NOTE before you do any diversity or shared clonotype analysis make sure you generate a new bcr.clone.df that removes any clones with NA values anywhere in it

# ══════════════════════════════════════════════════════════════════════════════
# BUILD bcr.clono.df — validated clonotype IDs only
# ══════════════════════════════════════════════════════════════════════════════
clonal.subsets <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")
STRICT <- TRUE   # <<< TRUE  = reject any ID containing "NA" anywhere
#     FALSE = keep VH-only clones (..._280_NA), reject only
#             fully unassigned IDs (..._NA_NA / -NA_NA)

is_valid_clonotype <- function(x, strict = STRICT) {
  base <- !is.na(x) & x != ""
  if (strict) {
    base & !grepl("NA", x, fixed = TRUE)
  } else {
    base & !grepl("(_|-)NA_NA$", x)
  }
}

n_before <- nrow(bcr.fun.df)

bcr.clono.df <- bcr.fun.df %>%
  filter(is_valid_clonotype(donor_clonotype))

n_after <- nrow(bcr.clono.df)

cat("\n=== CLONOTYPE FILTER SUMMARY ===\n")
cat("Mode:            ", if (STRICT) "STRICT (no 'NA' anywhere)"
    else "LENIENT (VH-only clones retained)", "\n")
cat("Cells before:    ", n_before, "\n")
cat("Cells after:     ", n_after, "\n")
cat("Cells removed:   ", n_before - n_after,
    " (", round(100 * (n_before - n_after) / n_before, 2), "%)\n", sep = "")
cat("Donors before:   ", n_distinct(bcr.fun.df$donor), "\n")
cat("Donors after:    ", n_distinct(bcr.clono.df$donor), "\n")

# ── Per-subset impact: is any one subset disproportionately affected? ─────────
cat("\n--- Per-subset impact (clonal subsets only) ---\n")
bcr.fun.df %>%
  filter(subset %in% clonal.subsets) %>%
  group_by(subset) %>%
  dplyr::summarise(n_cells_before = n(),
                   n_cells_after  = sum(is_valid_clonotype(donor_clonotype)),
                   n_removed      = n_cells_before - n_cells_after,
                   pct_removed    = round(100 * n_removed / n_cells_before, 1),
                   .groups        = "drop") %>%
  mutate(subset = factor(subset, levels = clonal.subsets)) %>%
  arrange(subset) %>%
  print()

# ── Verify no malformed IDs survived ─────────────────────────────────────────
stopifnot(!anyNA(bcr.clono.df$donor_clonotype),
          !any(bcr.clono.df$donor_clonotype == ""),
          if (STRICT) !any(grepl("NA", bcr.clono.df$donor_clonotype, fixed = TRUE)) else TRUE)

cat("\nValidation passed: bcr.clono.df contains no malformed clonotype IDs.\n")

#FIGURE 7A Shannon Diversity--------------------------------------------------
# ── Shannon Diversity of Clonotypes by Subset — Weighted LMM (donor RE) ────────
# INPUT: bcr.clono.df (clonotype-validated; malformed "NA" IDs already removed)

# ── Define subsets + colours ─────────────────────────────────────────────────
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")
pop_colours <- c("dn2"         = "#00BA42",
                 "atyp4"       = "#00BBDB",
                 "atyp7"       = "#00D4A1",
                 "atyp10"      = "#9B8EFF",
                 "mem_classic" = "#529EFF",
                 "pb"          = "#254773")

min_cells <- 20

# ══════════════════════════════════════════════════════════════════════════════
# 0) INPUT VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
if (!exists("bcr.clono.df")) {
  stop("bcr.clono.df not found. Run the clonotype-validation block first.")
}
stopifnot(!anyNA(bcr.clono.df$donor_clonotype),
          !any(bcr.clono.df$donor_clonotype == ""),
          !any(grepl("NA", bcr.clono.df$donor_clonotype, fixed = TRUE)))

cat("Input: bcr.clono.df |", nrow(bcr.clono.df), "cells |",
    n_distinct(bcr.clono.df$donor), "donors |",
    n_distinct(bcr.clono.df$donor_clonotype), "clonotypes\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1) DONOR-LEVEL SHANNON PER SUBSET (observed) + depth stats
# ══════════════════════════════════════════════════════════════════════════════
shannon_donor_all <- bcr.clono.df %>%
  filter(subset %in% subset.levels) %>%
  group_by(donor, subset, donor_clonotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(donor, subset) %>%
  summarise(shannon      = vegan::diversity(count, index = "shannon"),
            n_clonotypes = n(),
            n_cells      = sum(count),
            .groups      = "drop") %>%
  mutate(pop = factor(as.character(subset), levels = subset.levels)) %>%
  select(donor, pop, shannon, n_cells, n_clonotypes)

cat("\n--- Cell depth per donor/subset (before threshold) ---\n")
print(shannon_donor_all %>%
        group_by(pop) %>%
        summarise(n_obs         = n(),
                  n_donors      = n_distinct(donor),
                  median_cells  = median(n_cells),
                  min_cells     = min(n_cells),
                  max_cells     = max(n_cells),
                  n_pass_thresh = sum(n_cells >= min_cells),
                  .groups       = "drop") %>%
        complete(pop = factor(subset.levels, levels = subset.levels),
                 fill = list(n_obs = 0L, n_donors = 0L,
                             median_cells = NA_real_, min_cells = NA_real_,
                             max_cells = NA_real_, n_pass_thresh = 0L)))

# ══════════════════════════════════════════════════════════════════════════════
# 2) MODELLING DATA (threshold only; LMM handles unbalanced missingness)
#   
# ══════════════════════════════════════════════════════════════════════════════
dat <- shannon_donor_all %>%
  filter(n_cells >= min_cells) %>%
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors    = n_distinct(donor),
            total_cells = sum(n_cells),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))
    
cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 3) FIT MODEL — weighted LMM on Shannon (fallback weighted LM)
#     - weights = n_cells to upweight better-sampled donor/subset observations
#     - donor random intercept accounts for within-donor correlation
# ══════════════════════════════════════════════════════════════════════════════
# (No transform by default; if you prefer, you can try log1p(shannon).)
dat <- dat %>% mutate(y = shannon)

m <- tryCatch(lmerTest::lmer(y ~ pop + (1 | donor), data = dat,
                             weights = n_cells, REML = TRUE),
              error = function(e) { message("LMM errored: ", e$message); NULL })
  
model_used <- "weighted LMM: shannon ~ pop + (1|donor)"
singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)

if (is.null(m) || singular) {
  if (singular) message("Donor variance ~ 0 (singular fit) — dropping random intercept.")
  m <- lm(y ~ pop, data = dat, weights = n_cells)
  model_used <- "weighted LM: shannon ~ pop (donor RE singular / LMM failed)"
}

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))
is_mm <- inherits(m, "merMod")

# ══════════════════════════════════════════════════════════════════════════════
# 4) OMNIBUS TEST (subset effect)
# ══════════════════════════════════════════════════════════════════════════════
if (is_mm) {
  m_ml  <- update(m, REML = FALSE)
  m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                          weights = n_cells, REML = FALSE)
  omnibus <- as.data.frame(anova(m0_ml, m_ml))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "LRT (ML refit)"
  
  cat("\n--- Type III F test (Satterthwaite) ---\n")
  print(anova(m, type = "III"))
} else {
  m0 <- lm(y ~ 1, data = dat, weights = n_cells)
  omnibus <- as.data.frame(anova(m0, m))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "F test"
}

cat("\n--- OMNIBUS", omnibus_type, "(effect of subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 5) MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════
star <- function(p) {
  cut(p,
      breaks = c(-Inf, 1e-4, 1e-3, 1e-2, 5e-2, Inf),
      labels = c("****", "***", "**", "*", "ns"))
}

dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
emm   <- emmeans(m, ~ pop, df = dendf)

emm_resp <- as.data.frame(emm) %>%
  rename(shannon_est = emmean, SE = SE, df = df, lcl = lower.CL, ucl = upper.CL) %>%
  left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL MEAN SHANNON ---\n")
print(emm_resp %>% select(pop, n_donors, total_cells, shannon_est, lcl, ucl))

pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]

pwc <- pwc_raw %>%
  select(contrast, estimate_diff = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = as.character(star(p.adj))) %>%
  arrange(p.adj)

print(pwc)

# ══════════════════════════════════════════════════════════════════════════════
# 6) FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
y_data_max <- max(c(dat$y, emm_resp$ucl), na.rm = TRUE)
step       <- max(0.09 * y_data_max, 0.15)

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = y_data_max + step * seq_len(n()))
    
y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else y_data_max * 1.08

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = y)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.75, colour = "grey15") +
  geom_errorbar(data = emm_resp, aes(x = pop, ymin = lcl, ymax = ucl),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = shannon_est),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name   = "Cells",
                        range  = c(1.5, 6),
                        trans  = "log10",
                        breaks = c(20, 100, 200, 400, 1000, 4000),
                        limits = c(min_cells, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  coord_cartesian(ylim = c(0, y_top)) +
  labs(title    = "Shannon Diversity of Clonotypes by B Cell Subset",
       subtitle = sprintf(
         "Weighted LMM, donor random intercept | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
         n_distinct(dat$donor), nrow(dat), min_cells, omnibus_type,
         format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Points = donor Shannon (size = cells, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
       x = "B cell subset (n donors)",
       y = "Shannon diversity (clonotypes)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
print(p)

ggsave("Shannon_subsets_weightedLMM_donor_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 8, units = "in", dpi = 300)
# ══════════════════════════════════════════════════════════════════════════════
# 6) DIAGNOSTICS — residual plot only 
# ══════════════════════════════════════════════════════════════════════════════
png(paste0(graphs.dir.out, "Shannon_LLM_residuals.png"),
    width = 9, height = 4.5, units = "in", res = 300)

op <- par(mfrow = c(1, 2))
rs <- residuals(m)
ft <- fitted(m)
plot(ft, rs, xlab = "Fitted", ylab = "Residual",
     main = "Residuals vs fitted"); abline(h = 0, lty = 2)
qqnorm(rs, main = "Normal Q-Q"); qqline(rs)
par(op); dev.off()
# ══════════════════════════════════════════════════════════════════════════════
# 7) OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "Shannon_subsets_")

write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(m)$coefficients) %>% tibble::rownames_to_column("term"),
          paste0(pre, "coefficients.csv"), row.names = FALSE)
  
write.csv(dat %>% select(-y), paste0(pre, "donor_shannon_USED.csv"), row.names = FALSE)

donor_sd <- if (is_mm) tryCatch(as.data.frame(VarCorr(m))$sdcor[1],
                                error = function(e) NA_real_) else NA_real_
resid_sd <- sigma(m)
icc <- if (is.finite(donor_sd)) donor_sd^2 / (donor_sd^2 + resid_sd^2) else NA_real_

info <- data.frame(analysis           = "Shannon_by_subset",
                   subsets            = paste(subset.levels, collapse = "; "),
                   model              = model_used,
                   formula            = paste(deparse(formula(m)), collapse = " "),
                   min_cells_per_obs  = min_cells,
                   n_donors           = n_distinct(dat$donor),
                   n_observations     = nrow(dat),
                   n_subsets_modelled = n_distinct(dat$pop),
                   total_cells        = sum(dat$n_cells),
                   omnibus_type       = omnibus_type,
                   omnibus_p          = omnibus_p,
                   contrast_stat      = stat_col,
                   n_comparisons      = nrow(pwc),
                   n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
                   donor_SD           = donor_sd,
                   residual_SD        = resid_sd,
                   ICC_donor          = icc)

write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

cat("\n\n=== SHANNON SUBSET LMM ANALYSIS COMPLETE ===\n")
print(info %>% select(model, n_donors, n_observations, total_cells,
                      omnibus_p, contrast_stat, n_comparisons, n_sig_BH0.05))
cat("Files saved to:", graphs.dir.out, "\n")

#FIGURE 7B Pielou' evenness---------------------------------------------------------
# ── Pielou’s Evenness (J') of Clonotypes by Subset — Weighted LMM (donor RE) ───
# INPUT: bcr.clono.df (clonotype-validated; malformed "NA" IDs already removed)

# ── Define subsets + colours ─────────────────────────────────────────────────
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")
pop_colours <- c("dn2"         = "#00BA42",
                 "atyp4"       = "#00BBDB",
                 "atyp7"       = "#00D4A1",
                 "atyp10"      = "#9B8EFF",
                 "mem_classic" = "#529EFF",
                 "pb"          = "#254773")
  
min_cells <- 20

# ══════════════════════════════════════════════════════════════════════════════
# 0) INPUT VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
if (!exists("bcr.clono.df")) {
  stop("bcr.clono.df not found. Run the clonotype-validation block first.")
}
stopifnot(!anyNA(bcr.clono.df$donor_clonotype),
          !any(bcr.clono.df$donor_clonotype == ""),
          !any(grepl("NA", bcr.clono.df$donor_clonotype, fixed = TRUE)))

cat("Input: bcr.clono.df |", nrow(bcr.clono.df), "cells |",
    n_distinct(bcr.clono.df$donor), "donors |",
    n_distinct(bcr.clono.df$donor_clonotype), "clonotypes\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1) DONOR-LEVEL PSEUDOBULK EVENNESS PER SUBSET (observed) + depth stats
#    Pielou's J' = H' / log(S), undefined when S <= 1
# ══════════════════════════════════════════════════════════════════════════════
even_donor_all <- bcr.clono.df %>%
  filter(subset %in% subset.levels) %>%
  group_by(donor, subset, donor_clonotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(donor, subset) %>%
  summarise(shannon      = vegan::diversity(count, index = "shannon"),
            n_clonotypes = n(),
            n_cells      = sum(count),
            .groups      = "drop") %>%
  mutate(evenness = if_else(n_clonotypes > 1, shannon / log(n_clonotypes), NA_real_),
         pop      = factor(as.character(subset), levels = subset.levels)) %>%
  select(donor, pop, evenness, shannon, n_cells, n_clonotypes)
    
cat("\n--- Cell depth per donor/subset (before threshold) ---\n")
print( even_donor_all %>%
         group_by(pop) %>%
         summarise(n_obs         = n(),
                   n_donors      = n_distinct(donor),
                   median_cells  = median(n_cells),
                   min_cells     = min(n_cells),
                   max_cells     = max(n_cells),
                   n_pass_thresh = sum(n_cells >= min_cells),
                   n_even_na     = sum(is.na(evenness)),
                   .groups       = "drop") %>%
         complete(pop = factor(subset.levels, levels = subset.levels),
                  fill = list(n_obs = 0L, n_donors = 0L, median_cells = NA_real_,
                              min_cells = NA_real_, max_cells = NA_real_,
                              n_pass_thresh = 0L, n_even_na = 0L)))
    
# ══════════════════════════════════════════════════════════════════════════════
# 2) MODELLING DATA (threshold + defined evenness only)
# ══════════════════════════════════════════════════════════════════════════════
dat <- even_donor_all %>%
  filter(n_cells >= min_cells) %>%
  filter(!is.na(evenness)) %>%     # drop S<=1 donor/subset
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors    = n_distinct(donor),
            total_cells = sum(n_cells),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))
    
cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells and S>1):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 3) FIT MODEL — weighted LMM on evenness (fallback weighted LM)
#     weights = n_cells
# ══════════════════════════════════════════════════════════════════════════════
dat <- dat %>% mutate(y = evenness)

m <- tryCatch(lmerTest::lmer(y ~ pop + (1 | donor), data = dat,
                             weights = n_cells, REML = TRUE),
              error = function(e) { message("LMM errored: ", e$message); NULL })

model_used <- "weighted LMM: evenness ~ pop + (1|donor)"
singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)

if (is.null(m) || singular) {
  if (singular) message("Donor variance ~ 0 (singular fit) — dropping random intercept.")
  m <- lm(y ~ pop, data = dat, weights = n_cells)
  model_used <- "weighted LM: evenness ~ pop (donor RE singular / LMM failed)"
}

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))
is_mm <- inherits(m, "merMod")

# ══════════════════════════════════════════════════════════════════════════════
# 4) OMNIBUS TEST (subset effect)
# ══════════════════════════════════════════════════════════════════════════════
if (is_mm) {
  m_ml  <- update(m, REML = FALSE)
  m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                          weights = n_cells, REML = FALSE)
  omnibus <- as.data.frame(anova(m0_ml, m_ml))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "LRT (ML refit)"
  
  cat("\n--- Type III F test (Satterthwaite) ---\n")
  print(anova(m, type = "III"))
} else {
  m0 <- lm(y ~ 1, data = dat, weights = n_cells)
  omnibus <- as.data.frame(anova(m0, m))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "F test"
}

cat("\n--- OMNIBUS", omnibus_type, "(effect of subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 5) MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════

dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
emm   <- emmeans(m, ~ pop, df = dendf)

emm_resp <- as.data.frame(emm) %>%
  rename(even_est = emmean, SE = SE, df = df, lcl = lower.CL, ucl = upper.CL) %>%
  left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL MEAN EVENNESS (J') ---\n")
print(emm_resp %>% select(pop, n_donors, total_cells, even_est, lcl, ucl))

pwc_raw  <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]

pwc <- pwc_raw %>%
  select(contrast, estimate_diff = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = as.character(star(p.adj))) %>%
  arrange(p.adj)

print(pwc)

# ══════════════════════════════════════════════════════════════════════════════
# 6) FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
y_data_max <- max(c(dat$y, emm_resp$ucl), na.rm = TRUE)
step       <- max(0.09 * y_data_max, 0.05)  # evenness is often 0-1; smaller absolute min is useful

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = y_data_max + step * seq_len(n()))

y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else y_data_max * 1.08

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = y)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.75, colour = "grey15") +
  geom_errorbar(data = emm_resp, aes(x = pop, ymin = lcl, ymax = ucl),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = even_est),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name   = "Cells",
                        range  = c(1.5, 6),
                        trans  = "log10",
                        breaks = c(20, 100, 200, 400, 1000, 4000),
                        limits = c(min_cells, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  coord_cartesian(ylim = c(0, y_top)) + 
  labs(title = "Pielou’s Evenness (J') of Clonotypes by B Cell Subset",
       subtitle = sprintf("Weighted LMM, donor random intercept | %d donors, %d obs (≥%d cells; S>1) | omnibus %s p = %s",
                          n_distinct(dat$donor), nrow(dat), min_cells, omnibus_type,
                          format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Points = donor evenness J' (size = cells, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
       x = "B cell subset (n donors)",
       y = "Pielou’s evenness J' = H'/log(S)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p)

ggsave("Evenness_subsets_weightedLMM_donor_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 8, units = "in", dpi = 300)

# ══════════════════════════════════════════════════════════════════════════════
# 7) DIAGNOSTICS — residual plot only
# ══════════════════════════════════════════════════════════════════════════════
png(file.path(graphs.dir.out, "Evenness_LMM_residuals.png"),
    width = 9, height = 4.5, units = "in", res = 300)
op <- par(mfrow = c(1, 2))
rs <- residuals(m)
ft <- fitted(m)
plot(ft, rs, xlab = "Fitted", ylab = "Residual",
     main = "Residuals vs fitted"); abline(h = 0, lty = 2)
qqnorm(rs, main = "Normal Q-Q"); qqline(rs)
par(op); dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# 8) OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "Evenness_subsets_")

write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
write.csv(dat %>% select(-y), paste0(pre, "donor_evenness_USED.csv"), row.names = FALSE)

donor_sd <- if (is_mm) tryCatch(as.data.frame(VarCorr(m))$sdcor[1],
                                error = function(e) NA_real_) else NA_real_
resid_sd <- sigma(m)
icc <- if (is.finite(donor_sd)) donor_sd^2 / (donor_sd^2 + resid_sd^2) else NA_real_

info <- data.frame(analysis           = "Evenness_by_subset",
                   subsets            = paste(subset.levels, collapse = "; "),
                   model              = model_used,
                   formula            = paste(deparse(formula(m)), collapse = " "),
                   min_cells_per_obs  = min_cells,
                   n_donors           = n_distinct(dat$donor),
                   n_observations     = nrow(dat),
                   n_subsets_modelled = n_distinct(dat$pop),
                   total_cells        = sum(dat$n_cells),
                   omnibus_type       = omnibus_type,
                   omnibus_p          = omnibus_p,
                   contrast_stat      = stat_col,
                   n_comparisons      = nrow(pwc),
                   n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
                   donor_SD           = donor_sd,
                   residual_SD        = resid_sd,
                   ICC_donor          = icc)

write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

cat("\n\n=== EVENNESS SUBSET LMM ANALYSIS COMPLETE ===\n")
print(info %>% select(model, n_donors, n_observations, total_cells,
                      omnibus_p, contrast_stat, n_comparisons, n_sig_BH0.05))
cat("Files saved to:", graphs.dir.out, "\n")

#FIGURE 7C Gini Simpson------------------------------------------------------
# ── Gini-Simpson Diversity of Clonotypes by Subset — Weighted LMM (donor RE) ───
# INPUT: bcr.clono.df (clonotype-validated; malformed "NA" IDs already removed)

# ── Define subsets + colours ─────────────────────────────────────────────────
subset.levels <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")
pop_colours <- c("dn2"         = "#00BA42",
                 "atyp4"       = "#00BBDB",
                 "atyp7"       = "#00D4A1",
                 "atyp10"      = "#9B8EFF",
                 "mem_classic" = "#529EFF",
                 "pb"          = "#254773")

min_cells <- 20

# ══════════════════════════════════════════════════════════════════════════════
# 0) INPUT VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
if (!exists("bcr.clono.df")) {
  stop("bcr.clono.df not found. Run the clonotype-validation block first.")
}
stopifnot(!anyNA(bcr.clono.df$donor_clonotype),
          !any(bcr.clono.df$donor_clonotype == ""),
          !any(grepl("NA", bcr.clono.df$donor_clonotype, fixed = TRUE)))

cat("Input: bcr.clono.df |", nrow(bcr.clono.df), "cells |",
    n_distinct(bcr.clono.df$donor), "donors |",
    n_distinct(bcr.clono.df$donor_clonotype), "clonotypes\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1) DONOR-LEVEL GINI-SIMPSON PER SUBSET (observed) + depth stats
#     vegan::diversity(index="simpson") returns Gini-Simpson = 1 - sum(p_i^2)
# ══════════════════════════════════════════════════════════════════════════════
gini_donor_all <- bcr.clono.df %>%
  filter(subset %in% subset.levels) %>%
  group_by(donor, subset, donor_clonotype) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(donor, subset) %>%
  summarise(gini_simpson = vegan::diversity(count, index = "simpson"),
            n_clonotypes = n(),
            n_cells      = sum(count),
            .groups      = "drop") %>%
  mutate(pop = factor(as.character(subset), levels = subset.levels)) %>%
  select(donor, pop, gini_simpson, n_cells, n_clonotypes)

cat("\n--- Cell depth per donor/subset (before threshold) ---\n")
print(gini_donor_all %>%
        group_by(pop) %>%
        summarise(
          n_obs         = n(),
          n_donors      = n_distinct(donor),
          median_cells  = median(n_cells),
          min_cells     = min(n_cells),
          max_cells     = max(n_cells),
          n_pass_thresh = sum(n_cells >= min_cells),
          .groups       = "drop") %>%
        complete(pop = factor(subset.levels, levels = subset.levels),
                 fill = list(n_obs = 0L, n_donors = 0L,
                             median_cells = NA_real_, min_cells = NA_real_,
                             max_cells = NA_real_, n_pass_thresh = 0L)))
        
# ══════════════════════════════════════════════════════════════════════════════
# 2) MODELLING DATA (threshold only; LMM handles unbalanced missingness)
# ══════════════════════════════════════════════════════════════════════════════
dat <- gini_donor_all %>%
  filter(n_cells >= min_cells) %>%
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors = n_distinct(donor),
            total_cells = sum(n_cells),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))

cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 3) FIT MODEL — weighted LMM on Gini-Simpson (fallback weighted LM)
# ══════════════════════════════════════════════════════════════════════════════
dat <- dat %>% mutate(y = gini_simpson)

m <- tryCatch(lmerTest::lmer(y ~ pop + (1 | donor), data = dat,
                             weights = n_cells, REML = TRUE),
              error = function(e) { message("LMM errored: ", e$message); NULL })

model_used <- "weighted LMM: gini_simpson ~ pop + (1|donor)"
singular <- !is.null(m) && lme4::isSingular(m, tol = 1e-4)

if (is.null(m) || singular) {
  if (singular) message("Donor variance ~ 0 (singular fit) — dropping random intercept.")
  m <- lm(y ~ pop, data = dat, weights = n_cells)
  model_used <- "weighted LM: gini_simpson ~ pop (donor RE singular / LMM failed)"
}

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))
is_mm <- inherits(m, "merMod")

# ══════════════════════════════════════════════════════════════════════════════
# 4) OMNIBUS TEST (subset effect)
# ══════════════════════════════════════════════════════════════════════════════
if (is_mm) {
  m_ml  <- update(m, REML = FALSE)
  m0_ml <- lmerTest::lmer(y ~ 1 + (1 | donor), data = dat,
                          weights = n_cells, REML = FALSE)
  omnibus <- as.data.frame(anova(m0_ml, m_ml))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "LRT (ML refit)"
  
  cat("\n--- Type III F test (Satterthwaite) ---\n")
  print(anova(m, type = "III"))
} else {
  m0 <- lm(y ~ 1, data = dat, weights = n_cells)
  omnibus <- as.data.frame(anova(m0, m))
  p_col <- grep("^Pr", names(omnibus), value = TRUE)[1]
  omnibus_p <- omnibus[[p_col]][2]
  omnibus_type <- "F test"
}

cat("\n--- OMNIBUS", omnibus_type, "(effect of subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 5) MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════
dendf <- if (is_mm) anova(m, type = "III")$DenDF[1] else df.residual(m)
emm   <- emmeans(m, ~ pop, df = dendf)

emm_resp <- as.data.frame(emm) %>%
  rename(gini_est = emmean, SE = SE, df = df, lcl = lower.CL, ucl = upper.CL) %>%
  left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL MEAN GINI-SIMPSON ---\n")
print(emm_resp %>% select(pop, n_donors, total_cells, gini_est, lcl, ucl))

pwc_raw <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
stat_col <- intersect(c("t.ratio", "z.ratio"), names(pwc_raw))[1]

pwc <- pwc_raw %>%
  select(contrast, estimate_diff = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = as.character(star(p.adj))) %>%
  arrange(p.adj)

print(pwc)

# ══════════════════════════════════════════════════════════════════════════════
# 6) FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
y_data_max <- max(c(dat$y, emm_resp$ucl), na.rm = TRUE)
step <- max(0.09 * y_data_max, 0.05) # Gini-Simpson is 0-1; small abs step helps

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = y_data_max + step * seq_len(n()))

y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else y_data_max * 1.08

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = y)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_cells), width = 0.15, alpha = 0.75, colour = "grey15") +
  geom_errorbar(data = emm_resp, aes(x = pop, ymin = lcl, ymax = ucl),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = gini_est),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name   = "Cells",
                        range  = c(1.5, 6),
                        trans  = "log10",
                        breaks = c(20, 100, 200, 400, 1000, 4000),
                        limits = c(min_cells, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  coord_cartesian(ylim = c(0.5, y_top)) +
  labs(title = "Gini-Simpson Diversity of Clonotypes by B Cell Subset",
       subtitle = sprintf("Weighted LMM, donor random intercept | %d donors, %d obs (≥%d cells) | omnibus %s p = %s",
                          n_distinct(dat$donor), nrow(dat), min_cells, omnibus_type,
                          format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Points = donor Gini-Simpson (size = cells, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
       x = "B cell subset (n donors)",
       y = "Gini-Simpson diversity (1 - Σ p²)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
print(p)

ggsave("GiniSimpson_subsets_weightedLMM_donor_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 8, units = "in", dpi = 300)

# ══════════════════════════════════════════════════════════════════════════════
# 7) DIAGNOSTICS — residual plot only
# ══════════════════════════════════════════════════════════════════════════════
png(file.path(graphs.dir.out, "GiniSimpson_LMM_residuals.png"),
    width = 9, height = 4.5, units = "in", res = 300)
op <- par(mfrow = c(1, 2))
rs <- residuals(m)
ft <- fitted(m)
plot(ft, rs, xlab = "Fitted", ylab = "Residual",
     main = "Residuals vs fitted"); abline(h = 0, lty = 2)
qqnorm(rs, main = "Normal Q-Q"); qqline(rs)
par(op); dev.off()

# ══════════════════════════════════════════════════════════════════════════════
# 8) OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "GiniSimpson_subsets_")

write.csv(omnibus,  paste0(pre, "omnibus.csv"),       row.names = FALSE)
write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
write.csv(dat %>% select(-y), paste0(pre, "donor_ginisimpson_USED.csv"), row.names = FALSE)

donor_sd <- if (is_mm) tryCatch(as.data.frame(VarCorr(m))$sdcor[1],
                                error = function(e) NA_real_) else NA_real_
resid_sd <- sigma(m)
icc <- if (is.finite(donor_sd)) donor_sd^2 / (donor_sd^2 + resid_sd^2) else NA_real_

info <- data.frame(analysis           = "GiniSimpson_by_subset",
                   subsets            = paste(subset.levels, collapse = "; "),
                   model              = model_used,
                   formula            = paste(deparse(formula(m)), collapse = " "),
                   min_cells_per_obs  = min_cells,
                   n_donors           = n_distinct(dat$donor),
                   n_observations     = nrow(dat),
                   n_subsets_modelled = n_distinct(dat$pop),
                   total_cells        = sum(dat$n_cells),
                   omnibus_type       = omnibus_type,
                   omnibus_p          = omnibus_p,
                   contrast_stat      = stat_col,
                   n_comparisons      = nrow(pwc),
                   n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
                   donor_SD           = donor_sd,
                   residual_SD        = resid_sd,
                   ICC_donor          = icc)
  
write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

cat("\n\n=== GINI-SIMPSON SUBSET LMM ANALYSIS COMPLETE ===\n")
print(info %>% dplyr::select(model, n_donors, n_observations, total_cells,
                             omnibus_p, contrast_stat, n_comparisons, n_sig_BH0.05))
cat("Files saved to:", graphs.dir.out, "\n")

#FIGURE 7D % clonal expanded

# ── Proportion of clonally expanded cells by subset — GLMM (donor RE) ──────────
# Uses: clonal_exp_donor_clono block you provided + class-switching GLMM pattern

# ══════════════════════════════════════════════════════════════════════════════
# ANALYSIS SETTINGS
# ══════════════════════════════════════════════════════════════════════════════
min_cells <- 20
if (!grepl("/$", graphs.dir.out)) graphs.dir.out <- paste0(graphs.dir.out, "/")

# Subsets (use your existing object if present)
subset.levels <-  c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")

# Colours 
pop_colours <- c("dn2" = "#00BA42","atyp4" = "#00BBDB","atyp7" = "#00D4A1",
                 "atyp10" = "#9B8EFF", "mem_classic" = "#529EFF","pb" = "#254773")

# ══════════════════════════════════════════════════════════════════════════════
# 0) DONOR-LEVEL COUNTS (from your code), but keep counts for binomial GLMM
#     expanded = clonal_expansion != "singlets"
# ══════════════════════════════════════════════════════════════════════════════
# Build bcr.clono.eligible on-the-fly from bcr.clono.df (or whatever your base is)
# Assumes you already have a per-cell column called "clonal_expansion".
# If your column name differs, change EXP_COL below.

BASE_OBJ <- "bcr.clono.df"   # change if your base object has a different name
EXP_COL  <- "clonal_expansion"

if (!exists(BASE_OBJ)) {
  stop(BASE_OBJ, " not found. Provide a per-cell data frame with donor, subset, and ", EXP_COL, ".")
}

bcr.clono.eligible <- get(BASE_OBJ)

# Validate required columns
req <- c("donor", "subset", EXP_COL)
miss <- setdiff(req, colnames(bcr.clono.eligible))
if (length(miss) > 0) {
  stop("Missing required columns in ", BASE_OBJ, ": ", paste(miss, collapse = ", "))
}

# Optional: restrict to your modelled subsets if subset.levels exists
if (exists("subset.levels")) {
  bcr.clono.eligible <- bcr.clono.eligible %>% filter(.data$subset %in% subset.levels)
}

# Create donor×subset pseudobulk proportions
clonal_exp_donor_clono <- bcr.clono.eligible %>%
  filter(!is.na(.data[[EXP_COL]]), .data[[EXP_COL]] != "") %>%
  group_by(donor, subset) %>%
  summarise(n_total    = n(),
            n_expanded = sum(.data[[EXP_COL]] != "singlets"),
            n_singlets = sum(.data[[EXP_COL]] == "singlets"),
            proportion = n_expanded / n_total,
            .groups    = "drop") %>%
  mutate(subset = factor(as.character(subset),
                         levels = if (exists("subset.levels")) subset.levels else unique(as.character(subset))))

cat("Dimensions:", dim(clonal_exp_donor_clono), "\n")
print(clonal_exp_donor_clono)

# add “failures” column for GLMM
clonal_exp_donor_clono <- clonal_exp_donor_clono %>%
  mutate(n_not_expanded = n_total - n_expanded,
         prop_expanded_pct = 100 * proportion,
         included_in_model = n_total >= min_cells)

cat("\nDonor x subset observations (all):", nrow(clonal_exp_donor_clono), "\n")
cat("Observations meeting >=", min_cells, "cells:",
    sum(clonal_exp_donor_clono$included_in_model), "\n")

write.csv(clonal_exp_donor_clono,
          paste0(graphs.dir.out, "ClonalExp_subsets_counts_by_donor_ALL.csv"),
          row.names = FALSE)

# ══════════════════════════════════════════════════════════════════════════════
# HELPERS (same pattern as class-switching)
# ══════════════════════════════════════════════════════════════════════════════
tidy_emm <- function(emm_obj) {
  s   <- as.data.frame(summary(emm_obj, type = "response"))
  est <- intersect(c("prob", "response"),             names(s))[1]
  lo  <- intersect(c("asymp.LCL", "lower.CL", "LCL"), names(s))[1]
  hi  <- intersect(c("asymp.UCL", "upper.CL", "UCL"), names(s))[1]
  s$prob_pct <- 100 * s[[est]]
  s$lcl_pct  <- 100 * s[[lo]]
  s$ucl_pct  <- 100 * s[[hi]]
  s
}
star <- function(p) dplyr::case_when(p <= 0.0001 ~ "****",
                                     p <= 0.001  ~ "***",
                                     p <= 0.01   ~ "**",
                                     p <= 0.05   ~ "*",
                                     TRUE        ~ "ns")
  
# ══════════════════════════════════════════════════════════════════════════════
# 1) MODELLING DATA
# ══════════════════════════════════════════════════════════════════════════════
dat <- clonal_exp_donor_clono %>%
  filter(n_total >= min_cells) %>%
  transmute(donor,
            pop = factor(as.character(subset), levels = subset.levels),
            n_expanded,
            n_not_expanded,
            n_total,
            prop_expanded = 100 * n_expanded / n_total) %>%
    
  droplevels()

stopifnot(nrow(dat) > 0, n_distinct(dat$pop) >= 2)

pop_n <- dat %>%
  group_by(pop) %>%
  summarise(n_donors = n_distinct(donor),
            total_cells = sum(n_total),
            .groups = "drop") %>%
  complete(pop = factor(subset.levels, levels = subset.levels),
           fill = list(n_donors = 0L, total_cells = 0L))

cat("\nDonors contributing (n =", n_distinct(dat$donor), "):",
    paste(sort(unique(as.character(dat$donor))), collapse = ", "), "\n")
cat("Observations (>=", min_cells, "cells):", nrow(dat), "\n\n")
print(as.data.frame(pop_n))

# ══════════════════════════════════════════════════════════════════════════════
# 2) FIT MODEL — beta-binomial, fallback binomial + obs-level RE
# ══════════════════════════════════════════════════════════════════════════════
dat$obs <- factor(seq_len(nrow(dat)))

m <- tryCatch(glmmTMB(cbind(n_expanded, n_not_expanded) ~ pop + (1 | donor),
                      family = betabinomial, data = dat),
              error = function(e) { message("Beta-binomial errored: ", e$message); NULL })

model_used <- "betabinomial + (1|donor)"

if (!fit_ok(m)) {
  message("Beta-binomial unstable — using binomial + observation-level RE.")
  m <- tryCatch(glmmTMB(cbind(n_expanded, n_not_expanded) ~ pop + (1 | donor) + (1 | obs),
                        family = binomial, data = dat),
                error = function(e) { message("Fallback errored: ", e$message); NULL })
  model_used <- "binomial + (1|donor) + (1|obs)"
}

if (is.null(m)) stop("Model failed to fit — inspect dat before proceeding.")

cat("\n--- MODEL:", model_used, "---\n")
print(summary(m))

# ══════════════════════════════════════════════════════════════════════════════
# 3) OMNIBUS LRT
# ══════════════════════════════════════════════════════════════════════════════
m0 <- if (grepl("^binomial", model_used)) {
  glmmTMB(cbind(n_expanded, n_not_expanded) ~ 1 + (1 | donor) + (1 | obs),
          family = binomial, data = dat)
} else {
  glmmTMB(cbind(n_expanded, n_not_expanded) ~ 1 + (1 | donor),
          family = betabinomial, data = dat)
}

omnibus <- as.data.frame(anova(m0, m))
omnibus$model <- rownames(omnibus)
p_col     <- grep("^Pr", names(omnibus), value = TRUE)[1]
omnibus_p <- if (length(p_col)) omnibus[[p_col]][2] else NA_real_

cat("\n--- OMNIBUS LRT (effect of subset) ---\n")
print(omnibus)
cat("Omnibus p =", format.pval(omnibus_p, digits = 4, eps = 1e-16), "\n")

# ══════════════════════════════════════════════════════════════════════════════
# 4) MARGINAL MEANS + PAIRWISE CONTRASTS (BH)
# ══════════════════════════════════════════════════════════════════════════════
emm      <- emmeans(m, ~ pop)
emm_resp <- tidy_emm(emm) %>% left_join(pop_n, by = "pop")

cat("\n--- ESTIMATED MARGINAL % CLONALLY EXPANDED ---\n")
print(as.data.frame(emm_resp %>% select(pop, n_donors, total_cells, prob_pct, lcl_pct, ucl_pct)))

pwc_link <- as.data.frame(contrast(emm, "pairwise", adjust = "BH"))
pwc_or   <- as.data.frame(contrast(emm, "pairwise", adjust = "BH", type = "response"))
stat_col <- intersect(c("z.ratio", "t.ratio"), names(pwc_link))[1]

pwc <- pwc_link %>%
  select(contrast, estimate_logOR = estimate, SE, df,
         stat = all_of(stat_col), p.adj = p.value) %>%
  left_join(pwc_or %>% select(contrast,
                              odds.ratio = any_of(c("odds.ratio", "ratio"))),
            by = "contrast") %>%
  mutate(contrast_clean = gsub("[()]", "", contrast)) %>%
  separate(contrast_clean, into = c("group1", "group2"), sep = " - ", remove = TRUE) %>%
  mutate(p.adj.signif = star(p.adj)) %>%
  arrange(p.adj)

cat("\nSignificant contrasts (BH p.adj < 0.05):",
    sum(pwc$p.adj < 0.05), "of", nrow(pwc), "\n")
print(as.data.frame(pwc))

# ══════════════════════════════════════════════════════════════════════════════
# 5) FIGURE — donor-level boxplot + model overlay
# ══════════════════════════════════════════════════════════════════════════════
n_sig <- sum(pwc$p.adj < 0.05)
step  <- if (n_sig > 6) 5 else 7

pwc_sig <- pwc %>%
  filter(p.adj < 0.05) %>%
  mutate(group1 = factor(group1, levels = levels(dat$pop)),
         group2 = factor(group2, levels = levels(dat$pop))) %>%
  arrange(group1, group2) %>%
  mutate(y.position = 104 + step * seq_len(n()))

y_top <- if (nrow(pwc_sig) > 0) max(pwc_sig$y.position) + step else 105

x_labs <- setNames(paste0(pop_n$pop, "\n(n=", pop_n$n_donors, ")"),
                   as.character(pop_n$pop))

p <- ggplot(dat, aes(x = pop, y = prop_expanded)) +
  geom_boxplot(aes(fill = pop), outlier.shape = NA, alpha = 0.6,
               colour = "grey30", width = 0.6) +
  geom_jitter(aes(size = n_total), width = 0.15, alpha = 0.75, colour = "grey15") +
  geom_errorbar(data = emm_resp,
                aes(x = pop, ymin = lcl_pct, ymax = ucl_pct),
                width = 0.2, linewidth = 0.7, colour = "black",
                inherit.aes = FALSE) +
  geom_point(data = emm_resp, aes(x = pop, y = prob_pct),
             shape = 23, size = 3.5, fill = "white", colour = "black",
             stroke = 1, inherit.aes = FALSE) +
  {if (nrow(pwc_sig) > 0)
    stat_pvalue_manual(pwc_sig, label = "p.adj.signif",
                       tip.length = 0.01, hide.ns = TRUE,
                       size = 6, bracket.size = 0.6, vjust = 0.4)} +
  scale_fill_manual(values = pop_colours, guide = "none", drop = FALSE) +
  scale_size_continuous(name = "Cells", range = c(1.5, 6), trans = "log10",
                        breaks = c(20, 100, 200, 400, 1000, 4000),
                        limits = c(min_cells, 4000)) +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  scale_y_continuous(breaks = seq(0, 100, 25)) +
  coord_cartesian(ylim = c(0, y_top)) +
  labs(title = "Clonal Expansion by B Cell Subset",
       subtitle = sprintf("%s GLMM, donor random intercept | %d donors, %d obs (≥%d cells) | omnibus LRT p = %s",
                          ifelse(grepl("^beta", model_used), "Beta-binomial", "Binomial"),
                          n_distinct(dat$donor), nrow(dat), min_cells,
                          format.pval(omnibus_p, digits = 3, eps = 1e-16)),
       caption  = "Points = donor % clonally expanded (size = cells, log scale).\nDiamonds = model-based marginal mean ± 95% CI. Brackets = BH-adjusted pairwise contrasts.",
       x = "B cell subset (n donors)",
       y = "% Clonally expanded (non-singlets)") +
  theme_classic()

print(p)

ggsave("ClonalExpansion_subsets_GLMM_boxplot.png",
       plot = p, path = graphs.dir.out, device = "png",
       width = 8, height = 8, units = "in", dpi = 300)

# ══════════════════════════════════════════════════════════════════════════════
# 6) DIAGNOSTICS (DHARMa)
# ══════════════════════════════════════════════════════════════════════════════
if (requireNamespace("DHARMa", quietly = TRUE)) {
  tryCatch({
    sim_res <- DHARMa::simulateResiduals(m, n = 1000)
    png(paste0(graphs.dir.out, "ClonalExpansion_subsets_GLMM_DHARMa.png"),
        width = 10, height = 5, units = "in", res = 300)
    plot(sim_res); dev.off()
    cat("\n--- DHARMa tests ---\n")
    print(DHARMa::testDispersion(sim_res, plot = FALSE))
    print(DHARMa::testUniformity(sim_res, plot = FALSE))
  }, error = function(e) message("DHARMa failed: ", e$message))
}

# ══════════════════════════════════════════════════════════════════════════════
# 7) OUTPUT FILES
# ══════════════════════════════════════════════════════════════════════════════
pre <- paste0(graphs.dir.out, "ClonalExpansion_subsets_")

write.csv(omnibus,  paste0(pre, "omnibusLRT.csv"),    row.names = FALSE)
write.csv(pwc,      paste0(pre, "pairwise_BH.csv"),   row.names = FALSE)
write.csv(emm_resp, paste0(pre, "marginalmeans.csv"), row.names = FALSE)
write.csv(as.data.frame(summary(m)$coefficients$cond) %>% rownames_to_column("term"),
          paste0(pre, "coefficients.csv"), row.names = FALSE)
write.csv(dat %>% select(-obs), paste0(pre, "counts_by_donor_USED.csv"),
          row.names = FALSE)

write.csv(dat %>%
            group_by(pop) %>%
            summarise(n_donors          = n_distinct(donor),
                      total_cells       = sum(n_total),
                      median_cells      = median(n_total),
                      mean_expanded_pct = mean(prop_expanded),
                      sd_expanded_pct   = sd(prop_expanded),
                      sem_expanded_pct  = sd(prop_expanded) / sqrt(n()),
                      median_expanded   = median(prop_expanded),
                      q25_expanded      = quantile(prop_expanded, .25),
                      q75_expanded      = quantile(prop_expanded, .75),
                      min_expanded      = min(prop_expanded),
                      max_expanded      = max(prop_expanded),
                      .groups = "drop"),
          paste0(pre, "observed_summary_stats.csv"),
          row.names = FALSE)

donor_sd <- tryCatch(sqrt(as.numeric(VarCorr(m)$cond$donor)[1]),
                     error = function(e) NA_real_)

info <- data.frame(analysis           = "ClonalExpansion_by_subset",
                   subsets            = paste(subset.levels, collapse = "; "),
                   model              = model_used,
                   formula            = paste(deparse(formula(m)), collapse = " "),
                   min_cells_per_obs  = min_cells,
                   n_donors           = n_distinct(dat$donor),
                   n_observations     = nrow(dat),
                   n_subsets_modelled = n_distinct(dat$pop),
                   total_cells        = sum(dat$n_total),
                   omnibus_p          = omnibus_p,
                   n_comparisons      = nrow(pwc),
                   n_sig_BH0.05       = sum(pwc$p.adj < 0.05),
                   donor_SD_logit     = donor_sd)
  
write.csv(info, paste0(pre, "modelinfo.csv"), row.names = FALSE)

cat("\n\n=== CLONAL EXPANSION SUBSET ANALYSIS COMPLETE ===\n")
print(info %>% select(model, n_donors, n_observations, total_cells,
                      omnibus_p, n_comparisons, n_sig_BH0.05, donor_SD_logit))
cat("Files saved to:", graphs.dir.out, "\n")

#SUPP FIGURE S18A %clonal expansion across all clusters
# ── Proportion of each cluster that is clonally expanded — bcr.clono.df, MIN_CELLS filtered ──

# ── SETTINGS ──────────────────────────────────────────────────────────────────
cluster_col <- "seurat_clusters"   # <-- change if bcr.clono.df uses another name
MIN_CELLS   <- 20                  # minimum cells per donor/cluster for inclusion

cluster.levels <- as.character(c(2, 5, 13, 17, 0, 1, 3, 8, 16,
                                 4, 7, 10, 6, 11, 14))

# Seurat default palette, assigned in cluster.levels order
cluster.colors <- setNames(hue_pal()(length(cluster.levels)), cluster.levels)

cat("Palette (cluster = hex):\n"); print(cluster.colors)

# ── Report how many cells are dropped for a missing expansion call ────────────
na_report <- bcr.clono.df %>%
  mutate(.clust = as.character(.data[[cluster_col]])) %>%
  filter(.clust %in% cluster.levels) %>%
  group_by(cluster = factor(.clust, levels = cluster.levels)) %>%
  summarise(n_cells      = n(),
            n_NA_expan   = sum(is.na(clonal_expansion)),
            pct_NA_expan = round(100 * n_NA_expan / n_cells, 1),
            .groups = "drop")

cat("\nCells with NA clonal_expansion (excluded from denominator):\n")
print(as.data.frame(na_report))
cat("Total excluded:", sum(na_report$n_NA_expan), "of",
    sum(na_report$n_cells), "cells\n\n")

# ── Identify donor/cluster combinations meeting MIN_CELLS threshold ──────────
# (based on NA-free cells, i.e. cells actually usable in the proportion calc)
donor_cluster_counts <- bcr.clono.df %>%
  mutate(.clust = as.character(.data[[cluster_col]])) %>%
  filter(!is.na(.clust),
         .clust %in% cluster.levels,
         !is.na(clonal_expansion)) %>%
  count(donor, cluster = factor(.clust, levels = cluster.levels), name = "n_cells")

eligible_donor_cluster <- donor_cluster_counts %>%
  filter(n_cells >= MIN_CELLS)

excluded_donor_cluster <- donor_cluster_counts %>%
  filter(n_cells < MIN_CELLS)

cat("=== DONOR/CLUSTER INCLUSION (MIN_CELLS =", MIN_CELLS, ") ===\n")
cat("Included donor/cluster combinations:", nrow(eligible_donor_cluster), "\n")
cat("Excluded donor/cluster combinations:", nrow(excluded_donor_cluster), "\n")
if (nrow(excluded_donor_cluster) > 0) {
  cat("\n--- Excluded (below MIN_CELLS) ---\n")
  print(as.data.frame(excluded_donor_cluster %>% arrange(cluster, donor)))
}

write.csv(excluded_donor_cluster, file.path(graphs.dir.out,
                    "ClonalExpansion_excluded_donor_cluster_MINCELLS.csv"),
          row.names = FALSE)

# ── Per-donor proportion of each cluster that is clonally expanded ────────────
# (restricted to eligible donor/cluster combinations)
clonal_exp_by_donor_cluster <- bcr.clono.df %>%
  mutate(.clust = as.character(.data[[cluster_col]])) %>%
  filter(!is.na(.clust),
         .clust %in% cluster.levels,
         !is.na(clonal_expansion)) %>%
  mutate(cluster = factor(.clust, levels = cluster.levels)) %>%
  semi_join(eligible_donor_cluster, by = c("donor", "cluster")) %>%
  group_by(donor, cluster) %>%
  summarise(n_total    = n(),                                    # NA-free denominator
            n_expanded = sum(clonal_expansion != "singlets"),    # no na.rm needed now
            proportion = n_expanded / n_total,
            .groups    = "drop")

# Confirm it looks right
cat("\nDimensions:", dim(clonal_exp_by_donor_cluster), "\n")
print(head(clonal_exp_by_donor_cluster))

# ── Group-level mean proportion + number of individuals per cluster ──────────
clonal_exp_by_cluster <- clonal_exp_by_donor_cluster %>%
  group_by(cluster) %>%
  summarise(n_donors        = n_distinct(donor),   # <-- number of individuals in this cluster
            total_cells     = sum(n_total),
            median_cells    = median(n_total),
            mean_proportion = mean(proportion),
            sd_proportion   = sd(proportion),
            sem_proportion  = sd_proportion / sqrt(n_donors),
            .groups = "drop") %>%
  tidyr::complete(cluster = factor(cluster.levels, levels = cluster.levels))

print(as.data.frame(clonal_exp_by_cluster))

# ── Write to file ─────────────────────────────────────────────────────────────
write.csv(clonal_exp_by_donor_cluster,
          file.path(graphs.dir.out,
                    "ClonalExpansion_proportion_by_donor_cluster_clono.csv"),
          row.names = FALSE)

write.csv(clonal_exp_by_cluster,
          file.path(graphs.dir.out,
                    "ClonalExpansion_proportion_mean_by_cluster_clono.csv"),
          row.names = FALSE)

write.csv(na_report,
          file.path(graphs.dir.out,
                    "ClonalExpansion_NA_excluded_by_cluster_clono.csv"),
          row.names = FALSE)

# ── Plot ──────────────────────────────────────────────────────────────────────
p_clonal_cluster <- ggplot() +
  geom_col(data  = clonal_exp_by_cluster,
           aes(x = cluster, y = mean_proportion, fill = cluster),
           width = 0.8, alpha = 0.8) +
  geom_jitter(data  = clonal_exp_by_donor_cluster,
              aes(x = cluster, y = proportion),
              width = 0.15, size = 2.5, alpha = 0.9, colour = "black",
              seed = 42) +
  scale_fill_manual(values = cluster.colors, drop = FALSE) +
  scale_y_continuous(expand = c(0, 0),
                     labels = percent_format(accuracy = 1)) +
  scale_x_discrete(drop = FALSE) +
  coord_cartesian(ylim = c(0, max(clonal_exp_by_donor_cluster$proportion,
                                  na.rm = TRUE) * 1.15)) +
  labs(title    = "Proportion of Each Cluster That Is Clonally Expanded",
       subtitle = paste0("Cells with no clonal_expansion call excluded  |  min ",
                         MIN_CELLS, " cells/donor/cluster  |  n donors (total) = ",
                         n_distinct(clonal_exp_by_donor_cluster$donor)),
       x        = "Cluster",
       y        = "% Clonally Expanded") +
  theme_custom() +
  theme(axis.text.x     = element_text(angle = 45, hjust = 1),
        plot.subtitle   = element_text(size = 9),
        legend.position = "none")

p_clonal_cluster

ggsave("ClonalExpansion_proportion_by_cluster_clono_donor_dots_LEB.png",
       plot   = p_clonal_cluster, path   = graphs.dir.out, device = "png",
       width  = 8, height = 4, units = "in", dpi = 300)

#FIGURE 7E and S18B Clonal sharing -----------------------------------------------

# ── Shared Clonotypes Across B Cell Subsets — Counts & Prevalence ─────────────
# INPUT: bcr.clono.df (clonotype-validated; malformed "NA" IDs already removed)
# NOTE: no complete-donor requirement — this is descriptive, not a paired test.

# ── Subsets and settings ──────────────────────────────────────────────────────
clonal.subsets <- c("dn2", "atyp4", "atyp7", "atyp10", "mem_classic", "pb")

subset.labels <- c("dn2"         = "DN2",
                   "atyp4"       = "Atypical 4",
                   "atyp7"       = "Atypical 7",
                   "atyp10"      = "Atypical 10",
                   "mem_classic" = "Classical Memory",
                   "pb" = "Plasmablast")

MIN_CELLS     <- 20
MIN_CLONES    <- 1         # pure NaN guard; confidence handled by CONF_MIN below
CONF_MIN      <- 5         # <<< clonotypes needed in BOTH subsets for a confident tile
EXPANDED_ONLY <- TRUE
DENOM         <- "jaccard" # "donor_total" | "subset_a" | "jaccard" | "overlap"

# ══════════════════════════════════════════════════════════════════════════════
# 0. INPUT VALIDATION
# ══════════════════════════════════════════════════════════════════════════════
if (!exists("bcr.clono.df")) {
  stop("bcr.clono.df not found. Run the clonotype-validation block first.")
}

stopifnot(!anyNA(bcr.clono.df$donor_clonotype),
          !any(bcr.clono.df$donor_clonotype == ""),
          !any(grepl("NA", bcr.clono.df$donor_clonotype, fixed = TRUE)))

cat("Input: bcr.clono.df |", nrow(bcr.clono.df), "cells |",
    n_distinct(bcr.clono.df$donor), "donors |",
    n_distinct(bcr.clono.df$donor_clonotype), "clonotypes\n")

# ══════════════════════════════════════════════════════════════════════════════
# 1. CLONOTYPE x SUBSET PRESENCE, PER DONOR
# ══════════════════════════════════════════════════════════════════════════════
cells <- bcr.clono.df %>%
  filter(subset %in% clonal.subsets)

# ── Depth filter ─────────────────────────────────────────────────────────────
depth <- cells %>% count(donor, subset, name = "n_cells")

cat("\n--- Cell depth per donor/subset ---\n")
print(depth %>%
        group_by(subset) %>%
        dplyr::summarise(n_donors      = n(),
                         median_cells  = median(n_cells),
                         min_cells     = min(n_cells),
                         n_pass_thresh = sum(n_cells >= MIN_CELLS),
                         .groups = "drop"))

cells <- cells %>%
  semi_join(depth %>% filter(n_cells >= MIN_CELLS) %>% select(donor, subset),
            by = c("donor", "subset"))

# ── Optional: restrict to clonally expanded clonotypes ───────────────────────
if (EXPANDED_ONLY) {
  expanded <- cells %>%
    count(donor, donor_clonotype, name = "n_cells_clone") %>%
    filter(n_cells_clone >= 2) %>%
    select(donor, donor_clonotype)
  cells <- cells %>% semi_join(expanded, by = c("donor", "donor_clonotype"))
}

presence <- cells %>% distinct(donor, subset, donor_clonotype)

# ── Clonotype-count filter (NaN guard only) ──────────────────────────────────
clone_counts <- presence %>% count(donor, subset, name = "n_clono")

cat("\n--- Clonotypes available to share, per subset ---\n")
print(clone_counts %>%
        group_by(subset) %>%
        dplyr::summarise(n_donors      = n(),
                         median_clono  = median(n_clono),
                         min_clono     = min(n_clono),
                         n_ge_conf_min = sum(n_clono >= CONF_MIN),
                         .groups = "drop"))

presence <- presence %>%
  semi_join(clone_counts %>% filter(n_clono >= MIN_CLONES),
            by = c("donor", "subset"))

# ── Cell counts per donor x subset x clonotype (for the CSV) ──────────────────
clone_cells <- cells %>%
  count(donor, subset, donor_clonotype, name = "n_cells_in_subset") %>%
  semi_join(presence, by = c("donor", "subset", "donor_clonotype"))

# ── Denominators ─────────────────────────────────────────────────────────────
donor_totals <- presence %>%
  group_by(donor) %>%
  dplyr::summarise(n_clono_donor = n_distinct(donor_clonotype), .groups = "drop")

subset_totals <- presence %>% count(donor, subset, name = "n_clono_subset")

# ══════════════════════════════════════════════════════════════════════════════
# 1b. DONOR INCLUSION — no complete-donor requirement  <<< CHANGED
# Any donor retaining >=2 subsets can contribute at least one pairwise
# comparison. Donors are included for whichever subsets they do have.
# ══════════════════════════════════════════════════════════════════════════════
usable_donors <- subset_totals %>%
  group_by(donor) %>%
  filter(n_distinct(subset) >= 2) %>%
  pull(donor) %>% unique()

complete_donors <- subset_totals %>%          # reported only, not used to filter
  group_by(donor) %>%
  filter(n_distinct(subset) == length(clonal.subsets)) %>%
  pull(donor) %>% unique()

cat("\nDonors contributing >=1 pair: ", length(usable_donors), "\n", sep = "")
cat("Donors with all 5 subsets:    ", length(complete_donors),
    "  (reported for reference only)\n", sep = "")

cat("\n--- Subsets retained per donor ---\n")
print(subset_totals %>%
        group_by(donor) %>%
        dplyr::summarise(n_subsets = n_distinct(subset),
                         subsets   = paste(sort(unique(subset)), collapse = ", "),
                         .groups = "drop") %>%
        arrange(n_subsets),
      n = 30)

if (length(usable_donors) < 3) {
  warning("Only ", length(usable_donors), " donors contribute a pair. ",
          "Consider lowering MIN_CELLS or setting EXPANDED_ONLY = FALSE.")
}

# ══════════════════════════════════════════════════════════════════════════════
# 2. PAIRWISE SHARING COUNTS
# ══════════════════════════════════════════════════════════════════════════════
shared <- presence %>%
  rename(subset_a = subset) %>%
  inner_join(presence %>% rename(subset_b = subset),
             by = c("donor", "donor_clonotype"),
             relationship = "many-to-many") %>%
  count(donor, subset_a, subset_b, name = "n_shared")

# ── Per-donor grid  <<< CHANGED ──────────────────────────────────────────────
# Only pairs among the subsets that each donor actually retained. Prevents NA
# denominators and phantom zero tiles for subsets the donor never had.
donor_subsets <- subset_totals %>%
  filter(donor %in% usable_donors) %>%
  select(donor, subset) %>%
  mutate(subset = factor(subset, levels = clonal.subsets))

grid <- donor_subsets %>%
  rename(subset_a = subset) %>%
  inner_join(donor_subsets %>% rename(subset_b = subset), by = "donor")

sharing <- grid %>%
  left_join(shared %>% mutate(subset_a = factor(subset_a, clonal.subsets),
                              subset_b = factor(subset_b, clonal.subsets)),
            by = c("donor", "subset_a", "subset_b")) %>%
  mutate(n_shared = tidyr::replace_na(n_shared, 0)) %>%
  left_join(donor_totals, by = "donor") %>%
  left_join(subset_totals %>% rename(subset_a = subset, n_a = n_clono_subset),
            by = c("donor", "subset_a")) %>%
  left_join(subset_totals %>% rename(subset_b = subset, n_b = n_clono_subset),
            by = c("donor", "subset_b"))

# ── Denominator as an explicit column ────────────────────────────────────────
sharing$denom_val <- if (DENOM == "donor_total") {
  sharing$n_clono_donor
} else if (DENOM == "subset_a") {
  sharing$n_a
} else if (DENOM == "jaccard") {
  sharing$n_a + sharing$n_b - sharing$n_shared
} else if (DENOM == "overlap") {
  pmin(sharing$n_a, sharing$n_b)
} else {
  stop("Unknown DENOM: ", DENOM)
}

sharing <- sharing %>%
  mutate(pct         = 100 * n_shared / denom_val,
         confident   = n_a >= CONF_MIN & n_b >= CONF_MIN,   # <<< low-confidence flag
         pct_display = if_else(confident, pct, NA_real_))
    
cat("\nDonor/pair observations: ", nrow(sharing),
    "  |  confident (>=", CONF_MIN, " clonotypes in both): ",
    sum(sharing$confident), "\n", sep = "")

# ══════════════════════════════════════════════════════════════════════════════
# 3. PAIRWISE COUNT SUMMARY (the basis for the dot plot)
# ══════════════════════════════════════════════════════════════════════════════
share_counts <- sharing %>%
  filter(subset_a != subset_b) %>%
  group_by(subset_a, subset_b) %>%
  dplyr::summarise(total_shared    = sum(n_shared),            # clonotypes summed across donors
                   n_donors_shared = sum(n_shared > 0),        # donors with >=1 shared clonotype
                   n_donors_tested = n(),                      # donors where BOTH subsets passed
                   median_shared   = median(n_shared),
                   max_shared      = max(n_shared),
                   mean_pct        = mean(pct, na.rm = TRUE),
                   median_denom    = median(denom_val, na.rm = TRUE),
                   .groups = "drop") %>%
  mutate(pct_donors = 100 * n_donors_shared / n_donors_tested)

cat("\n--- Pairwise sharing counts, ranked ---\n")
print(share_counts %>% arrange(desc(total_shared)), n = 20)

# ── Lower triangle only: the count matrix is symmetric ───────────────────────
share_tri <- share_counts %>%
  filter(as.integer(factor(subset_a, clonal.subsets)) <
           as.integer(factor(subset_b, clonal.subsets)))

# ══════════════════════════════════════════════════════════════════════════════
# 4. DOT PLOT — count (size) x donor prevalence (fill)   <<< PRIMARY FIGURE
# ══════════════════════════════════════════════════════════════════════════════
if (nrow(share_tri) > 0 && sum(share_tri$total_shared) > 0) {
  p_dot <- ggplot(share_tri, aes(x = subset_b, y = subset_a)) +
    geom_point(aes(size = total_shared, fill = pct_donors),
               shape = 21, colour = "grey20", stroke = 0.5) +
    geom_text(aes(label  = total_shared,
                  colour = pct_donors > 50),          # black/white for contrast
              size = 3.6, fontface = "bold", show.legend = FALSE) +
    scale_size_area(max_size = 20, name = "Shared\nclonotypes",
                    breaks = pretty_breaks(4)) +
    scale_fill_gradient(low = "#FFF5EB", high = "#A50F15",
                        name = "% donors\nwith sharing", limits = c(0, 100)) +
    scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white")) +
    scale_x_discrete(labels = subset.labels, limits = clonal.subsets[-1]) +
    scale_y_discrete(labels = subset.labels,
                     limits = rev(clonal.subsets[-length(clonal.subsets)])) +
    labs(title    = "Clonotypes Shared Between B Cell Subsets",
         subtitle = paste0("Point size & label = total shared clonotypes (summed across donors)",
                           "  |  fill = % of tested donors with >=1 shared clonotype\n",
                           if (EXPANDED_ONLY) "Expanded clonotypes (>=2 cells)" else "All clonotypes",
                           "  |  ", length(usable_donors), " donors",
                           "  |  >=", MIN_CELLS, " cells per donor/subset",
                           "  |  no complete-donor requirement"),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x      = element_text(angle = 45, hjust = 1, size = 12),
          axis.text.y      = element_text(size = 12),
          panel.grid.major = element_line(colour = "grey92"),
          panel.grid.minor = element_blank(),
          plot.title       = element_text(size = 15, face = "bold"),
          plot.subtitle    = element_text(size = 9, colour = "grey40"),
          legend.position  = "right")
  
  print(p_dot)
  
  ggsave("SharedClonotypes_dotplot_LEB.png", plot = p_dot,
         path = graphs.dir.out, device = "png",
         width = 9, height = 6.5, units = "in", dpi = 300)
} else {
  message("No shared clonotypes found between any subset pair — dot plot skipped.")
}

# ══════════════════════════════════════════════════════════════════════════════
# 5. COMPANION BAR CHART — donor prevalence per pair
# ══════════════════════════════════════════════════════════════════════════════
if (nrow(share_tri) > 0) {
  pair_prev <- share_tri %>%
    mutate(pair = paste0(subset.labels[as.character(subset_a)], " <-> ",
                         subset.labels[as.character(subset_b)])) %>%
    arrange(n_donors_shared, total_shared) %>%
    mutate(pair = factor(pair, levels = pair))

  p_prev <- ggplot(pair_prev, aes(x = n_donors_shared, y = pair)) +
    geom_col(aes(fill = total_shared), width = 0.7,
             colour = "grey20", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%d/%d donors  (%d clonotypes)",
                                  n_donors_shared, n_donors_tested, total_shared)),
              hjust = -0.05, size = 3.2) +
    scale_fill_gradient(low = "#FEE0D2", high = "#A50F15",
                        name = "Total shared\nclonotypes") +
    scale_x_continuous(expand = expansion(mult = c(0, 0.5))) +
    labs(title    = "Donor Prevalence of Clonotype Sharing",
         subtitle = paste0("Bar = donors with >=1 shared clonotype; denominator = ",
                           "donors where both subsets passed filters"),
         x = "Number of donors", y = NULL) +
    theme_classic() +
    theme(axis.text        = element_text(size = 11),
          axis.title.x     = element_text(size = 13, face = "bold"),
          plot.title       = element_text(size = 15, face = "bold"),
          plot.subtitle    = element_text(size = 9, colour = "grey40"),
          legend.position  = "right")
  
  print(p_prev)
  
  ggsave("SharedClonotypes_donor_prevalence_LEB.png", plot = p_prev,
         path = graphs.dir.out, device = "png",
         width = 9.5, height = 5.5, units = "in", dpi = 300)
}

# ══════════════════════════════════════════════════════════════════════════════
# 6. PER-DONOR COUNT HEATMAP — upper triangle only, low-confidence tiles greyed
# ══════════════════════════════════════════════════════════════════════════════

# Keep one triangle only: the sharing matrix is symmetric and the diagonal is
# self-comparison. Same index rule as share_tri. `sharing` itself is left
# untouched so the CSVs in section 7 remain the full matrix.
sharing_tri <- sharing %>%
  filter(as.integer(factor(subset_a, clonal.subsets)) <
           as.integer(factor(subset_b, clonal.subsets)))

cat("\nPer-donor tiles: ", nrow(sharing), " full matrix -> ",
    nrow(sharing_tri), " upper triangle\n", sep = "")

p_donor <- ggplot(sharing_tri, aes(x = subset_b, y = subset_a)) +
  geom_tile(aes(fill = ifelse(confident, n_shared, NA_real_)),
            colour = "grey40", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d/%d", n_shared, denom_val)),
            size = 2.4, colour = "grey15") +
  facet_wrap(~ donor, ncol = 8) +
  scale_fill_gradient(low = "white", high = "#A50F15",
                      name = "Shared\nclonotypes", limits = c(0, NA),
                      na.value = "grey85") +
  # x drops the first subset, y drops the last — neither occurs in this triangle
  scale_x_discrete(labels = subset.labels, position = "top",
                   limits = clonal.subsets[-1]) +
  scale_y_discrete(labels = subset.labels,
                   limits = rev(clonal.subsets[-length(clonal.subsets)])) +
  coord_fixed() +
  labs(title    = "Shared Clonotype Counts Between Subsets, Per Donor",
       subtitle = paste0(
         "Upper triangle only (matrix is symmetric; diagonal omitted)",
         "  |  tile labels: shared / denominator (", DENOM, ")\n",
         "grey = <", CONF_MIN, " clonotypes in one or both subsets",
         "  |  blank = subset absent for that donor  |  ",
         if (EXPANDED_ONLY) "expanded clonotypes (>=2 cells)" else "all clonotypes",
         "  |  ", length(usable_donors), " donors"),
       x = NULL, y = NULL) +
  theme_bw() +
  theme(axis.text.x      = element_text(angle = 90, hjust = 0, vjust = 0.5, size = 7.5),
        axis.text.y      = element_text(size = 7.5),
        strip.text       = element_text(size = 8, face = "bold"),
        strip.background = element_rect(fill = "grey92", colour = "black"),
        panel.grid       = element_blank(),
        plot.title       = element_text(size = 14, face = "bold"),
        plot.subtitle    = element_text(size = 8.5, colour = "grey40"))
    
p_donor

ggsave("SharedClonotypes_counts_perdonor_LEB.png",
       plot = p_donor, path = graphs.dir.out, device = "png",
       width = 17, height = 9, units = "in", dpi = 300)
# ══════════════════════════════════════════════════════════════════════════════
# 7. SAVE TABLES
# ══════════════════════════════════════════════════════════════════════════════
write.csv(sharing,
          file.path(graphs.dir.out, "SharedClonotypes_per_donor_pairwise.csv"),
          row.names = FALSE)

write.csv(share_counts,
          file.path(graphs.dir.out, "SharedClonotypes_pairwise_counts.csv"),
          row.names = FALSE)

# ── Wide count matrix for supplementary tables ───────────────────────────────
write.csv(share_counts %>% select(subset_a, subset_b, total_shared) %>%
            pivot_wider(names_from = subset_b, values_from = total_shared,
                        values_fill = 0),
          file.path(graphs.dir.out, "SharedClonotypes_count_matrix_wide.csv"),
          row.names = FALSE)
  
# ══════════════════════════════════════════════════════════════════════════════
# 8. MULTI-SUBSET CLONOTYPES — with cell counts
# ══════════════════════════════════════════════════════════════════════════════
cells_wide <- clone_cells %>%
  filter(donor %in% usable_donors) %>%
  mutate(subset = factor(subset, levels = clonal.subsets)) %>%
  pivot_wider(id_cols      = c(donor, donor_clonotype),
              names_from   = subset,
              values_from  = n_cells_in_subset,
              names_prefix = "ncells_",
              values_fill  = 0,
              names_expand = TRUE)

multi_subset_clones <- clone_cells %>%
  filter(donor %in% usable_donors) %>%
  group_by(donor, donor_clonotype) %>%
  dplyr::summarise(n_subsets       = n_distinct(subset),
                   subsets         = paste(sort(unique(subset)), collapse = " | "),
                   n_cells_total   = sum(n_cells_in_subset),
                   n_cells_max     = max(n_cells_in_subset),
                   cells_by_subset = paste(
                     paste0(subset[order(match(subset, clonal.subsets))], ":",
                            n_cells_in_subset[order(match(subset, clonal.subsets))]),
                     collapse = " | "),
                   .groups = "drop") %>%
  filter(n_subsets > 1) %>%
  left_join(cells_wide, by = c("donor", "donor_clonotype")) %>%
  arrange(desc(n_subsets), desc(n_cells_total), donor)

cat("\nClonotypes spanning >1 subset:", nrow(multi_subset_clones), "\n")

if (nrow(multi_subset_clones) > 0) {
  print(multi_subset_clones %>%
          select(donor, donor_clonotype, n_subsets, n_cells_total, cells_by_subset) %>%
          head(20))
  
  cat("\n--- Breakdown by number of subsets spanned ---\n")
  print(multi_subset_clones %>%
          group_by(n_subsets) %>%
          dplyr::summarise(n_clonotypes = n(),
                           n_donors     = n_distinct(donor),
                           median_cells = median(n_cells_total),
                           max_cells    = max(n_cells_total),
                           .groups = "drop"))
  
  cat("\n--- Most frequent subset combinations ---\n")
  print(multi_subset_clones %>% count(subsets, sort = TRUE) %>% head(15))
  
  stopifnot(!any(grepl("NA", multi_subset_clones$donor_clonotype, fixed = TRUE)))
} else {
  cat("None found — subsets are clonally distinct within donors.\n")
}

write.csv(multi_subset_clones,
          file.path(graphs.dir.out, "SharedClonotypes_multisubset_clones.csv"),
          row.names = FALSE)

# ── Clean up ──────────────────────────────────────────────────────────────────
rm(cells, depth, presence, clone_counts, clone_cells, cells_wide,
   donor_totals, subset_totals, donor_subsets, shared, grid, sharing,
   share_counts, share_tri, multi_subset_clones,
   usable_donors, complete_donors, sharing_tri,
   MIN_CELLS, MIN_CLONES, CONF_MIN, EXPANDED_ONLY, DENOM)

if (exists("p_dot"))  rm(p_dot)
if (exists("p_prev")) rm(p_prev, pair_prev)
rm(p_donor)

cat("\n=== SHARED CLONOTYPE ANALYSIS COMPLETE ===\n")

#SUPP FIGURE S6 trajectory analysis---------------------------------------------
#read in rds file
#seurat.obj <- readRDS(paste0(dir.in, "/6a_", project_name, "_integrated.rds"))

# ===== SLINGSHOT TRAJECTORY ANALYSIS =====
# Adapted from: https://nbisweden.github.io/workshop-scRNAseq/labs/seurat/seurat_07_trajectory.html

# ── 2. Output directory ───────────────────────────────────────────────────────
trajectory.dir <- paste0(graphs.dir.out, "/trajectory/")
if (!dir.exists(trajectory.dir)) dir.create(trajectory.dir, recursive = TRUE)

# ── 3. Inspect your object before starting ───────────────────────────────────
# Run these to decide start cluster, end clusters, and which reduction to use

cat("=== Seurat object overview ===\n")
print(seurat.obj)

cat("\nCell identities (clusters):\n")
print(table(Idents(seurat.obj)))

cat("\nAvailable reductions:\n")
print(names(seurat.obj@reductions))

cat("\nAvailable metadata columns:\n")
print(colnames(seurat.obj@meta.data))

# ── 4. Define trajectory parameters — EDIT THESE ─────────────────────────────

# Which reduction to use — UMAP recommended; swap to "pca" or "harmony" if preferred
REDUCTION_USE  <- "umap"

# Which metadata column holds your cluster labels
CLUSTER_COL    <- "seurat_clusters"   # change if you have named clusters e.g. "cell_type"

# Starting cluster — should be the most progenitor/naive B cell cluster
# Inspect the table above and set accordingly
START_CLUSTER  <- "2"                 # EDIT: set to your naive/progenitor cluster

# End clusters — terminal states (plasma cells, memory B cells etc.)
# Set to NULL to let slingshot infer them automatically
END_CLUSTERS   <- NULL                # EDIT: e.g. c("3", "5") or leave NULL

# ── 5. Extract embeddings and cluster labels ──────────────────────────────────
cat("\nExtracting UMAP embeddings and cluster labels...\n")

umap_embeddings <- seurat.obj@reductions[[REDUCTION_USE]]@cell.embeddings
cluster_labels  <- as.character(seurat.obj@meta.data[[CLUSTER_COL]])

cat("Cells:", nrow(umap_embeddings), "\n")
cat("Dimensions:", ncol(umap_embeddings), "\n")
cat("Clusters found:", length(unique(cluster_labels)), "\n")

# ── 6. Compute lineages ───────────────────────────────────────────────────────
cat("\nComputing lineages with slingshot...\n")

set.seed(42)

if (is.null(END_CLUSTERS)) {
  lineages <- as.SlingshotDataSet(getLineages(
    data          = umap_embeddings,
    clusterLabels = cluster_labels,
    dist.method   = "mnn",        # options: "simple", "scaled.full", "scaled.diag", "slingshot", "mnn"
    start.clus    = START_CLUSTER))
} else {
  lineages <- as.SlingshotDataSet(getLineages(
    data          = umap_embeddings,
    clusterLabels = cluster_labels,
    dist.method   = "mnn",
    start.clus    = START_CLUSTER,
    end.clus      = END_CLUSTERS))
}

cat("\nLineages identified:\n")
print(lineages)
cat("Number of lineages:", length(slingLineages(lineages)), "\n")

# ── 7. Plot lineages on UMAP with arrows ─────────────────────────────────────
cat("\nPlotting lineages...\n")

# ── Extract exact colours directly from Seurat DimPlot ───────────────────────
# This guarantees colours match your Seurat UMAP exactly

# Set cluster levels to match your Seurat object
Idents(seurat.obj) <- "seurat_clusters"
Idents(seurat.obj) <- factor(Idents(seurat.obj), levels = cluster.levels)

# Build the DimPlot and extract colours from ggplot internals
p_temp       <- DimPlot(seurat.obj, reduction = "umap",
                        group.by = "seurat_clusters")
p_built      <- ggplot_build(p_temp)
colour_table <- unique(p_built$data[[1]][, c("colour", "group")])

# Map group numbers back to cluster names
group_levels   <- levels(factor(Idents(seurat.obj)))
colour_table   <- colour_table[order(colour_table$group), ]
cluster_pal    <- setNames(colour_table$colour, group_levels)

cat("Extracted colours for clusters:\n")
print(cluster_pal)

# ── Map colours to cells ──────────────────────────────────────────────────────
# cluster_labels must match cluster_pal names
# cluster_pal names will be "0","1","2" etc. from group_levels
cell_colours <- cluster_pal[as.character(cluster_labels)]

# Check for NAs
n_na <- sum(is.na(cell_colours))
if (n_na > 0) {
  cat("WARNING:", n_na, "cells have no colour — check cluster label format\n")
  cat("cluster_pal names:", paste(names(cluster_pal), collapse = ", "), "\n")
  cat("cluster_labels sample:", head(cluster_labels), "\n")
} else {
  cat("Colour mapping OK — 0 NAs\n")
}

# ── Per-cluster label offsets (x, y) ─────────────────────────────────────────
# Positive x = right, negative x = left
# Positive y = up,    negative y = down
label_offsets <- data.frame(cluster = c("0",  "1",  "2",  "3",  "4",  "5",
                                        "6",  "7",  "8",  "10", "11", "13",
                                        "14", "16", "17"),
                            x_off   = c(-0.6,  0.0,  0.0, -0.5, -0.6,  0.0,
                                        -0.6,  0.6,  0.6, -0.6,  0.0,  0.6,
                                        -0.4,  0.6,  0.0),
                            y_off   = c( 0.4, -0.5,  0.5, -0.5,  0.4,  0.5,
                                         0.4,  0.4,  0.4, -0.5, -0.5,  0.4,
                                         0.4,  0.4, -0.5))
  
rownames(label_offsets) <- label_offsets$cluster

# ── Open PNG device ───────────────────────────────────────────────────────────
png(paste0(trajectory.dir, "01_slingshot_lineages.png"),
    width = 10, height = 8, units = "in", res = 300)

# ── Base scatter plot ─────────────────────────────────────────────────────────
plot(umap_embeddings,
     col  = cell_colours,
     pch  = 16, cex = 0.4,
     main = "Slingshot Lineages",
     xlab = paste0(REDUCTION_USE, "_1"),
     ylab = paste0(REDUCTION_USE, "_2"))

# ── Compute centroids ─────────────────────────────────────────────────────────
centroids <- aggregate(umap_embeddings,
                       by  = list(cluster = cluster_labels),
                       FUN = mean)       
rownames(centroids) <- centroids$cluster

# ── Draw arrows between lineage clusters ─────────────────────────────────────
lineage_list <- slingLineages(lineages)

for (i in seq_along(lineage_list)) {
  lin        <- lineage_list[[i]]
  lin_coords <- centroids[lin, 2:3]
  
  for (j in seq_len(nrow(lin_coords) - 1)) {
    x0 <- lin_coords[j,     1]
    y0 <- lin_coords[j,     2]
    x1 <- lin_coords[j + 1, 1]
    y1 <- lin_coords[j + 1, 2]
    
    arrows(x0     = x0,
           y0     = y0,
           x1     = x1,
           y1     = y1,
           lwd    = 2.5,
           col    = "black",
           length = 0.12,
           angle  = 25,
           code   = 2)
  }
}

# ── Add offset cluster labels ─────────────────────────────────────────────────
for (cl in rownames(centroids)) {
  cx <- centroids[cl, 2]
  cy <- centroids[cl, 3]
  
  if (cl %in% rownames(label_offsets)) {
    xoff <- label_offsets[cl, "x_off"]
    yoff <- label_offsets[cl, "y_off"]
  } else {
    xoff <- 0.5
    yoff <- 0.5
  }
  
  text(x      = cx + xoff,
       y      = cy + yoff,
       labels = cl,
       cex    = 0.9,
       font   = 2,
       col    = "black")
}

# ── Legend ────────────────────────────────────────────────────────────────────
legend("topright",
       legend = names(cluster_pal),
       col    = cluster_pal,
       pch    = 16, cex = 0.6,
       title  = "Cluster", ncol = 2)

dev.off()
cat("Saved: 01_slingshot_lineages.png\n")

# ── STEP 1: Run this first to extract exact hex codes ────────────────────────
# Set identities with your cluster levels
Idents(seurat.obj) <- factor(seurat.obj$seurat_clusters, 
                             levels = cluster.levels)

# Build a temporary DimPlot and extract colours
p_temp   <- DimPlot(seurat.obj, reduction = "umap", group.by = "seurat_clusters")
p_built  <- ggplot_build(p_temp)

# Extract unique colour-group pairs
colour_df <- unique(p_built$data[[1]][, c("group", "colour")])
colour_df <- colour_df[order(colour_df$group), ]

# Map group integers back to cluster factor levels
colour_df$cluster <- levels(Idents(seurat.obj))[colour_df$group]

cat("Exact Seurat hex codes per cluster:\n")
print(colour_df[, c("cluster", "colour")])

# ── 7. Plot lineages on UMAP with arrows ─────────────────────────────────────
cat("\nPlotting lineages...\n")

# ── Exact colours extracted directly from Seurat ─────────────────────────────
cluster_pal <- c("0" = "#F8766D", "1" = "#E58700", "2" = "#C99800", "3" = "#A3A500",   
                 "4" = "#6BB100", "5" = "#00BA38", "6" = "#00BF7D", "7" = "#00C0AF",
                 "8" = "#00BCD8", "10" = "#00B0F6", "11" = "#619CFF", "13" = "#B983FF",
                 "14" = "#E76BF3", "16" = "#FD61D1", "17" = "#FF67A4")

# Only keep colours for clusters present in data
cluster_pal <- cluster_pal[names(cluster_pal) %in% unique(cluster_labels)]

# Verify no NAs
cell_colours <- cluster_pal[as.character(cluster_labels)]
cat("NA colours:", sum(is.na(cell_colours)), "\n")

# Verify all clusters have a colour
missing <- setdiff(unique(cluster_labels), names(cluster_pal))
if (length(missing) > 0) {
  cat("WARNING: no colour defined for clusters:", paste(missing, collapse = ", "), "\n")
} else {
  cat("All clusters have colours assigned\n")
}

# Map colours to cells
cell_colours <- cluster_pal[as.character(cluster_labels)]
cat("NA colours:", sum(is.na(cell_colours)), "\n")

# ── Per-cluster label offsets (x, y) ─────────────────────────────────────────
label_offsets <- data.frame(cluster = c("0",  "1",  "2",  "3",  "4",  "5",
                                        "6",  "7",  "8",  "10", "11", "13",
                                        "14", "16", "17"),
                            x_off   = c(-0.6,  0.0,  0.0, -0.5, -0.6,  0.0,
                                        -0.6,  0.6,  0.6, -0.6,  0.0,  0.6,
                                        -0.4,  0.6,  0.0),
                            y_off   = c( 0.4, -0.5,  0.5, -0.5,  0.4,  0.5,
                                         0.4,  0.4,  0.4, -0.5, -0.5,  0.4,
                                         0.4,  0.4, -0.5))

rownames(label_offsets) <- label_offsets$cluster

# ── Open PNG device ───────────────────────────────────────────────────────────
png(paste0(trajectory.dir, "01_slingshot_lineages.png"),
    width = 10, height = 8, units = "in", res = 300)

# ── Base scatter plot ─────────────────────────────────────────────────────────
plot(umap_embeddings,
     col  = cell_colours,
     pch  = 16, cex = 0.4,
     main = "Slingshot Lineages",
     xlab = paste0(REDUCTION_USE, "_1"),
     ylab = paste0(REDUCTION_USE, "_2"))

# ── Compute centroids ─────────────────────────────────────────────────────────
centroids <- aggregate(umap_embeddings,
                       by  = list(cluster = cluster_labels),
                       FUN = mean)
rownames(centroids) <- centroids$cluster

# ── Draw arrows ───────────────────────────────────────────────────────────────
lineage_list <- slingLineages(lineages)

for (i in seq_along(lineage_list)) {
  lin        <- lineage_list[[i]]
  lin_coords <- centroids[lin, 2:3]
  
  for (j in seq_len(nrow(lin_coords) - 1)) {
    x0 <- lin_coords[j,     1]
    y0 <- lin_coords[j,     2]
    x1 <- lin_coords[j + 1, 1]
    y1 <- lin_coords[j + 1, 2]
  
    arrows(x0     = x0,
           y0     = y0,
           x1     = x1,
           y1     = y1,
           lwd    = 2.5,
           col    = "black",
           length = 0.12,
           angle  = 25,
           code   = 2)
  }
}

# ── Add offset cluster labels ─────────────────────────────────────────────────
for (cl in rownames(centroids)) {
  cx <- centroids[cl, 2]
  cy <- centroids[cl, 3]
  
  if (cl %in% rownames(label_offsets)) {
    xoff <- label_offsets[cl, "x_off"]
    yoff <- label_offsets[cl, "y_off"]
  } else {
    xoff <- 0.5
    yoff <- 0.5
  }
  
  text(x      = cx + xoff,
       y      = cy + yoff,
       labels = cl,
       cex    = 0.9,
       font   = 2,
       col    = "black")
}

# ── Legend ordered to match image #1 ─────────────────────────────────────────
legend_order <- c("2", "3", "4", "5", "6", "7", "8",
                  "10", "11", "13", "14", "16", "0", "1", "17")
legend_order <- legend_order[legend_order %in% names(cluster_pal)]

legend("topright",
       legend = legend_order,
       col    = cluster_pal[legend_order],
       pch    = 16, cex = 0.6,
       title  = "Cluster", ncol = 2)

dev.off()
cat("Saved: 01_slingshot_lineages.png\n")

# ── 8. Fit principal curves ───────────────────────────────────────────────────
cat("\nFitting principal curves...\n")

set.seed(42)
curves <- as.SlingshotDataSet(getCurves(
  lineages,
  approx_points = 300,    # number of points along curve; increase for smoother curves
  thresh        = 0.01,
  stretch       = 0.5,
  allow.breaks  = FALSE,
  shrink        = 1))

cat("Principal curves fitted\n")
print(curves)

# ── 9. Plot principal curves ──────────────────────────────────────────────────
png(paste0(trajectory.dir, "02_slingshot_curves.png"),
    width = 10, height = 8, units = "in", res = 300)

plot(umap_embeddings,
     col  = cluster_pal[cluster_labels],
     pch  = 16, cex = 0.4,
     main = "Slingshot Principal Curves",
     xlab = paste0(REDUCTION_USE, "_1"),
     ylab = paste0(REDUCTION_USE, "_2"))

lines(curves, lwd = 2, col = "black", type = "curves")

text(centroids[, 2], centroids[, 3],
     labels = centroids$cluster,
     cex = 0.9, font = 2, col = "black")

dev.off()
cat("Saved: 02_slingshot_curves.png\n")
# 
# ── 10. Extract pseudotime values ─────────────────────────────────────────────
cat("\nExtracting pseudotime values...\n")

pseudotime_matrix <- slingPseudotime(curves)
cat("Pseudotime matrix dimensions:", dim(pseudotime_matrix), "\n")
cat("Lineages:\n")
print(head(pseudotime_matrix))

# Add pseudotime to Seurat object metadata
for (i in seq_len(ncol(pseudotime_matrix))) {
  col_name <- paste0("pseudotime_lineage", i)
  seurat.obj <- AddMetaData(seurat.obj,
                            metadata = pseudotime_matrix[, i],
                            col.name = col_name)
}

# ── 11. Plot pseudotime on UMAP (ggplot2) ─────────────────────────────────────
n_lineages <- ncol(pseudotime_matrix)

for (i in seq_len(n_lineages)) {
  pt_col <- paste0("pseudotime_lineage", i)
  
  p <- FeaturePlot(seurat.obj,
                   features   = pt_col,
                   reduction  = REDUCTION_USE,
                   pt.size    = 0.5) +
    scale_colour_viridis_c(option = "magma", name = "Pseudotime") +
    labs(title    = paste0("Pseudotime — Lineage ", i),
         subtitle = paste0("Start: cluster ", START_CLUSTER)) +
    theme_classic() +
    theme(plot.title = element_text(face = "bold", size = 13))
  
  png(paste0(trajectory.dir, "03_pseudotime_lineage", i, ".png"),
      width = 8, height = 7, units = "in", res = 300)
  print(p)
  dev.off()
  cat("Saved: 03_pseudotime_lineage", i, ".png\n")
}

#LEB start here, change list of genes


# ── 12. Plot CD27 expression along pseudotime lineage 1 ──────────────────────────

GENE <- "CD27"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 13. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "MS4A1"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 14. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "TCL1A"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame( pseudotime = pt_vals[valid_cells],
                           expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "CD24"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "CD38"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "IGHG1"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "IGHM"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "XBP1"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

# ── 15. Plot MS4A1 expression along pseudotime lineage 1 ──────────────────────────
GENE <- "PRDM1"

# Check gene exists in object
if (!GENE %in% rownames(seurat.obj)) {
  cat("WARNING:", GENE, "not found in seurat.obj — check gene name spelling\n")
} else {
  cat("Plotting", GENE, "along pseudotime lineage 1...\n")
  flush.console()
  
  # Extract pseudotime for lineage 1
  pt_vals     <- seurat.obj$pseudotime_lineage1
  valid_cells <- !is.na(pt_vals)
  
  # Extract expression for gene only
  gene_expr <- as.numeric(seurat.obj@assays$RNA@data[GENE, valid_cells])
  
  gene_data <- data.frame(pseudotime = pt_vals[valid_cells],
                          expression = gene_expr)
  
  p_gene <- ggplot(gene_data, aes(x = pseudotime, y = expression)) +
    geom_smooth(method    = "loess",
                span      = 0.4,
                se        = TRUE,
                colour    = "#E41A1C",
                fill      = "#E41A1C",
                alpha     = 0.2,
                linewidth = 1) +
    labs(title    = GENE,
         subtitle = "Expression along pseudotime - Lineage 1",
         x        = "Pseudotime",
         y        = "Normalised Expression") +
    theme_classic() +
    theme(plot.title      = element_text(face = "bold", size = 14),
          plot.subtitle   = element_text(size = 10, colour = "grey40"),
          legend.position = "none")
  
  out_file <- paste0(trajectory.dir, "04_pseudotime_", GENE, ".png")
  
  tryCatch({
    png(out_file, width = 8, height = 5, units = "in", res = 300)
    print(p_gene)
  }, error = function(e) {
    cat("Plot error:", conditionMessage(e), "\n")
  }, finally = {
    dev.off()
  })
  
  if (file.exists(out_file)) {
    size <- file.size(out_file)
    cat("Saved:", basename(out_file),
        "-", size, "bytes -",
        ifelse(size > 1000, "OK\n", "WARNING: may be corrupt\n"))
  } else {
    cat("WARNING:", out_file, "was not created\n")
  }
}

#save 6a seurat object as RDS file
saveRDS(seurat.obj, file = paste0(as.character(dir_out), "6a_",
                                  as.character(project_name),
                                  "_integrated.rds"))
rm(seurat.obj)

##############################


# 1. First, redefine some paths
DEG.graphs.in <- paste0(dir.in, "/DEG_analysis_noIg", sep = "")
DEG.graphs.out <- paste0(DEG.graphs.in, "/", sep = "")

directories <- c(DEG.graphs.in, DEG.graphs.out)

lapply(directories,
       FUN = check_create_dir)

# Check if writable
file.access(dir.out, mode = 2)

#define file lists
file.list2 <- list.files(dir.in, pattern = "^6a_.*integrated.rds$",
                        full.names = TRUE)

DEG.file.list <- list.files(DEG.graphs.in, pattern = "*.csv",
                            full.names = TRUE)

#Adjust cluster level order based on Marker DotPlot
#to group memory B cells together, etc.
cluster.levels <- c(2, 5, 13, 17, 0, 1, 3, 8, 16, 4, 7, 10, 6, 11, 14)

#collapsed B cell cluster (subset) levels
subset.levels <- c("trans","naive", "act", "dn2",
                   "atyp4", "atyp7", "atyp10", "mem_classic", "pb")

file.prefix <- "noIg_"

#read in 6a rds file
seurat.obj <- readRDS(file.list2)

#for some reason it throws away the normalization every time when reading in
#an .RDS file
seurat.obj <- seurat.obj %>%
  NormalizeData(assay = "RNA") %>%
  ScaleData(assay = "RNA")

#determine differentially expressed genes for each cluster by disease
DefaultAssay(seurat.obj) <- "RNA"

gene_names <- rownames(seurat.obj@assays[["RNA"]])
v.genes <- grep("IGHV|IGKV|IGLV", gene_names, value = TRUE)
j.genes <- grep("IGHJ|IGKJ|IGLJ", gene_names, value = TRUE)
lc.c.genes <- grep("IGKC|IGLC", gene_names, value = TRUE)
omitted.genes <- c(v.genes, j.genes, lc.c.genes)

#remove genes from Seurat genes list that are found in omitted.genes
kept.genes <- setdiff(rownames(seurat.obj@assays[["RNA"]]),
                      omitted.genes)

#subset to keep all non-Vgenes
#this tosses several other assays too. not sure why but don't need them here
seurat.obj@assays[["RNA"]] <- subset(seurat.obj@assays[["RNA"]], 
                                     features = kept.genes)

seurat.obj <- seurat.obj %>%
  NormalizeData(assay = "RNA") %>%
  ScaleData(assay = "RNA")

clonally.expanded <- c("doublets", "triplets", "4_and_up")

# #define logfc.threshold for FindConservedMarkers function
FCM.logfc.threshold <- 0.1

# #define logfc.threshold for FindMarkers function
FM.logfc.threshold <- 0.1

#pvaladj cutoff and number of genes to include in plots/analysis
pvaladj <- 0.05
pvaladj.cutoff <- 0.05
n.DEG <- 20

#define min pct cutoff so we don't look at genes expressed in less than X% of cells
pct.cutoff <- 0.3

#1.2 FC = log2(0.263); 1.5 FC = log2(0.585)
Log2FC.cutoff <- 0.585

#FIGURE 2C, 2D, 2E, 2F--------------------------------------
#determine DEGs between each atypical cluster and classical memory 

# Function to get top 20 up and top 20 down genes (total 40)
DE.sig.cluster.top20.fxn <- function(DE.cluster){
  upDEG <- DE.cluster %>%
    filter(p_val_adj < pvaladj.cutoff) %>%
    filter(abs(avg_log2FC) > Log2FC.cutoff) %>%
    filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
    filter(avg_log2FC > 0) %>%
    arrange(p_val_adj, desc(abs(avg_log2FC))) %>%
    slice_min(n = 20, order_by = p_val_adj, with_ties = FALSE)
  downDEG <- DE.cluster %>%
    filter(p_val_adj < pvaladj.cutoff) %>%
    filter(abs(avg_log2FC) > Log2FC.cutoff) %>%
    filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
    filter(avg_log2FC < 0) %>%
    arrange(p_val_adj, desc(abs(avg_log2FC))) %>%
    slice_min(n = 20, order_by = p_val_adj, with_ties = FALSE)
  return(unique(rbind(upDEG, downDEG)))
}

# Function to get top 40 up and top 40 down genes (total 80)
DE.sig.cluster.top40.fxn <- function(DE.cluster){
  upDEG <- DE.cluster %>%
    filter(p_val_adj < pvaladj.cutoff) %>%
    filter(abs(avg_log2FC) > Log2FC.cutoff) %>%
    filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
    filter(avg_log2FC > 0) %>%
    arrange(p_val_adj, desc(abs(avg_log2FC))) %>%   # secondary sort by fold change to break p-value ties
    slice_min(n = 40, order_by = p_val_adj, with_ties = FALSE)
  downDEG <- DE.cluster %>%
    filter(p_val_adj < pvaladj.cutoff) %>%
    filter(abs(avg_log2FC) > Log2FC.cutoff) %>%
    filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
    filter(avg_log2FC < 0) %>%
    arrange(p_val_adj, desc(abs(avg_log2FC))) %>%   # secondary sort by fold change to break p-value ties
    slice_min(n = 40, order_by = p_val_adj, with_ties = FALSE)
  return(unique(rbind(upDEG, downDEG)))
}

# Function to create heatmaps comparing two subsets (generates both top 40 and top 80)
write.subset.comparison.heatmap <- function(subset.ident1, subset.ident2) {
  Idents(seurat.obj) <- "subset"
  
  # Subset to only include the two subsets we want to compare
  seurat.obj2 <- subset(seurat.obj, idents = c(subset.ident1, subset.ident2))
  
  # Rescale data after subsetting
  DefaultAssay(seurat.obj2) <- "RNA"
  seurat.obj2 <- ScaleData(seurat.obj2)
  
  Idents(seurat.obj2) <- "subset"
  
  # Find markers between the two subsets
  DE.cluster <- FindMarkers(seurat.obj2, assay = "RNA",
                            ident.1 = subset.ident1,
                            ident.2 = subset.ident2,
                            logfc.threshold = FM.logfc.threshold,
                            verbose = FALSE)
  
  # Print to confirm function is running
  print(paste("Comparing", subset.ident1, "vs", subset.ident2))
  
  if(length(rownames(DE.cluster)) > 0) {
    title <- paste0("Log2FC", Log2FC.cutoff,
                    "_", subset.ident1, "_vs_", subset.ident2, sep = "")
    
    # Get top 20 up and top 20 down DEGs (total 40)
    # with_ties = FALSE ensures exactly 20 per direction
    # arrange() before slice_min() ensures tied p-values are broken by largest fold change
    top40DEG <- DE.sig.cluster.top20.fxn(DE.cluster)
    
    if(length(rownames(top40DEG)) > 0){
      # Create heatmap with top 40 genes (20 up + 20 down)
      rna.cluster.heatmap.40 <- DoHeatmap(seurat.obj2,
                                          features = rownames(top40DEG),
                                          group.by = "subset",
                                          assay = "RNA",
                                          size = 2) +
        labs(caption = title) +
        theme(axis.text.y = element_text(size = 14, face = "bold"))  # <-- increases gene name label size
      
      # Save heatmap (top 40)
      ggsave(paste0("top40heatmap_noIg_", title, ".png", sep = ""),
             plot = rna.cluster.heatmap.40,
             path = DEG.graphs.out,
             device = "png",
             width = 5, height = 9, units = "in", dpi = 300)
      
      cat("Saved top40 heatmap:", nrow(top40DEG), "genes\n")
    }
    
    # Get top 40 up and top 40 down DEGs (total 80)
    # with_ties = FALSE ensures exactly 40 per direction
    # arrange() before slice_min() ensures tied p-values are broken by largest fold change
    top80DEG <- DE.sig.cluster.top40.fxn(DE.cluster)
    
    if(length(rownames(top80DEG)) > 0){
      
      # Create heatmap with top 80 genes (40 up + 40 down)
      rna.cluster.heatmap.80 <- DoHeatmap(seurat.obj2,
                                          features = rownames(top80DEG),
                                          group.by = "subset",
                                          assay = "RNA",
                                          size = 2) +
        labs(caption = title) +
        theme(axis.text.y = element_text(size = 14, face = "bold"))  # <-- smaller than top40 due to more genes, but still larger than default
      
      # Save heatmap (top 80)
      ggsave(paste0("top80heatmap_noIg_", title, ".png", sep = ""),
             plot = rna.cluster.heatmap.80,
             path = DEG.graphs.out,
             device = "png",
             width = 5, height = 12, units = "in", dpi = 300)
      
      cat("Saved top80 heatmap:", nrow(top80DEG), "genes\n")
    }
    
    # Save full unfiltered DE results
    write.csv(DE.cluster,
              file = paste0(DEG.graphs.out, "/DEG_total_", title, ".csv"))
    
    # Save filtered DE results (padj < 0.05, |log2FC| > cutoff, pct filter)
    DE.cluster.filtered <- DE.cluster %>%
      filter(p_val_adj < pvaladj.cutoff) %>%
      filter(abs(avg_log2FC) > Log2FC.cutoff) %>%
      filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff)
    
    write.csv(DE.cluster.filtered,
              file = paste0(DEG.graphs.out, "/DEG_filtered_", title, ".csv"))
    
    cat("Saved", nrow(DE.cluster), "total DEGs to DEG_total_", title, ".csv\n")
    cat("Saved", nrow(DE.cluster.filtered), "filtered DEGs to DEG_filtered_", title, ".csv\n")
  }
  
  return(DE.cluster)
}

# Run comparison 1:
DE_dn2_vs_mem_classic <- write.subset.comparison.heatmap("dn2", "mem_classic")

# Run comparison 2:
DE_atyp4_vs_mem_classic <- write.subset.comparison.heatmap("atyp4", "mem_classic")

# Run comparison 3:
DE_atyp7_vs_mem_classic <- write.subset.comparison.heatmap("atyp7", "mem_classic")

# Run comparison 4:
DE_atyp10_vs_mem_classic <- write.subset.comparison.heatmap("atyp10", "mem_classic")

#FIGURE 2I DEGs between four atypical clusters----------------------------------

#LEB code to make DEG between atyp4, atyp7, atyp10, and dn2

# ── 1. Subset to the four groups of interest ──────────────────────────────────
target.idents <- c("dn2", "atyp4", "atyp7", "atyp10")

Idents(seurat.obj) <- "subset"
atyp.dn2.obj <- subset(seurat.obj, idents = target.idents)

plan(sequential)

# Normalize and scale
atyp.dn2.obj <- atyp.dn2.obj %>%
  NormalizeData(assay = "RNA") %>%
  ScaleData(assay = "RNA")

gc()

Idents(atyp.dn2.obj) <- "subset"
Idents(atyp.dn2.obj) <- factor(Idents(atyp.dn2.obj),
                               levels = target.idents)

# ── 2. Find markers ───────────────────────────────────────────────────────────
cluster.markers <- FindAllMarkers(atyp.dn2.obj, assay = "RNA")

write.csv(cluster.markers,
          file = paste0(graphs.dir.out,
                        "atyp4_atyp7_atyp10_dn2_DEGs_unfiltered.csv"),
          row.names = FALSE)

# ── 3. Top 20 upregulated genes per group ─────────────────────────────────────
#pct.cutoff = 0.3
top20.up <- cluster.markers %>%
  group_by(cluster) %>%
  filter(avg_log2FC > Log2FC.cutoff) %>%        # FIXED
  filter(p_val_adj  < pvaladj.cutoff) %>%       # FIXED
  filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%   # ADDED: explicit "either group" 30% filter
  slice_min(order_by  = p_val_adj,
            with_ties = FALSE,
            n         = 20) %>%
  dplyr::arrange(.by_group = TRUE, desc(avg_log2FC))

top20.up <- top20.up %>%
  mutate(cluster = factor(cluster, levels = target.idents)) %>%
  arrange(cluster)

write.csv(top20.up,
          file = paste0(graphs.dir.out,
                        "atyp4_atyp7_atyp10_dn2_top20up_filtered_30pct_exp_cutoff.csv"),
          row.names = FALSE)

# ── 4. Build heatmap matrix ───────────────────────────────────────────────────
heatmap.matrix <- GetAssayData(atyp.dn2.obj, assay = "RNA",
                               layer = "scale.data")[top20.up$gene, ]

# ── 5. Cell metadata and ordering ─────────────────────────────────────────────
cell.metadata <- data.frame(Cluster = Idents(atyp.dn2.obj),
                            Donor   = atyp.dn2.obj@meta.data[["donor"]])

cell.order     <- order(cell.metadata$Cluster, cell.metadata$Donor)
heatmap.matrix <- heatmap.matrix[, cell.order]
cell.metadata  <- cell.metadata[cell.order, ]

# ── 6. Colors ─────────────────────────────────────────────────────────────────
Donor.colors <- setNames(rainbow(length(unique(cell.metadata$Donor))),
                         unique(cell.metadata$Donor))

expr.colors <- colorRamp2(c(-2, 0, 2), c("magenta", "black", "yellow"))

# ── 7. Annotations ────────────────────────────────────────────────────────────
ha <- HeatmapAnnotation(Cluster = cell.metadata$Cluster,
                        Donor   = cell.metadata$Donor,
                        col = list(Cluster = setNames(scales::hue_pal()(length(unique(cell.metadata$Cluster))),
                                                      unique(cell.metadata$Cluster)),
                                   Donor   = Donor.colors))

# ── 8. Make and save heatmap ──────────────────────────────────────────────────
n.genes <- nrow(heatmap.matrix)

atyp.dn2.heatmap <- Heatmap(heatmap.matrix,
                            top_annotation    = ha,
                            col               = expr.colors,
                            cluster_columns   = FALSE,
                            cluster_rows      = FALSE,
                            show_column_names = FALSE,
                            show_row_names    = TRUE,
                            row_names_gp      = gpar(fontsize = 20, fontface = "bold"),  # <-- increased gene name size
                            column_title      = "Top 20 Up DEGs: atyp4 | atyp7 | atyp10 | dn2")

atyp.dn2.heatmap

png(file.path(graphs.dir.out,  "heatmap_top20up_atyp4_atyp7_atyp10_dn2.png"),
    width  = 16, height = 2 + n.genes * 0.2, units  = "in", res = 300)

draw(atyp.dn2.heatmap)
dev.off()

cat("\nHeatmap saved. Genes plotted:", n.genes, "\n")
print(table(cell.metadata$Cluster))

#FIGURE S13, S14, S15, DEG of sort pops within all clusters

#pval 0.05, pct exp 30%, logfold 1.5
# ── Define target clusters ──────────────────────────────────────────────────────
target.clusters <- c("2", "5", "13", "17", "0", "1", "3", "8", "16",
                     "4", "7", "10", "6", "11", "14")

# ── DEFINE DONOR COLORS ONCE, GLOBALLY, BEFORE THE LOOP ─────────────────────────
# Use the full dataset's donor levels so colors stay consistent across all clusters
donor.levels <- levels(factor(seurat.obj@meta.data$donor))
Donor.colors <- setNames(rainbow(length(donor.levels)), donor.levels)

# ── DEFINE SORTPOP COLORS ONCE, GLOBALLY, BEFORE THE LOOP ───────────────────────
# Use the full dataset's SortPop levels so colors stay consistent across all clusters
SortPop.levels <- levels(factor(seurat.obj@meta.data$SortPop))
SortPop.colors <- setNames(scales::hue_pal()(length(SortPop.levels)), SortPop.levels)

# ── Wrap the single-cluster logic into a function ───────────────────────────────
write.SortPop.heatmap.by.cluster.fxn <- function(target.cluster) {
  print(paste0("─── Processing cluster ", target.cluster, " ───"))
  
  # ── 1. Subset to this cluster only ────────────────────────────────────────────
  Idents(seurat.obj) <- "seurat_clusters"
  clust.obj <- subset(seurat.obj, idents = target.cluster)
  
  plan(sequential)
  
  clust.obj <- clust.obj %>%
    NormalizeData(assay = "RNA") %>%
    ScaleData(assay = "RNA")
  
  gc()
  
  # ── 2. Set identity to SortPop, drop groups with <10 cells ───────────────────
  Idents(clust.obj) <- "SortPop"
  
  cell_counts <- table(Idents(clust.obj))
  keep_idents <- names(cell_counts)[cell_counts >= 10]
  
  # Skip cluster entirely if fewer than 2 SortPop groups survive the filter
  if (length(keep_idents) < 2) {
    print(paste0("Skipping cluster ", target.cluster,
                 " — fewer than 2 SortPop groups with >=10 cells"))
    return(invisible(NULL))
  }
  
  clust.obj <- subset(clust.obj, idents = keep_idents)
  clust.obj <- ScaleData(clust.obj)
  
  # force identity explicitly from metadata
  Idents(clust.obj) <- factor(clust.obj@meta.data$SortPop)
  
  target.idents <- levels(Idents(clust.obj))
  
  print(paste0("SortPop levels retained in cluster ", target.cluster, ": ",
               paste(target.idents, collapse = ", ")))
  print(table(Idents(clust.obj)))
  
  # ── 3. Find markers across SortPop groups ─────────────────────────────────────
  cluster.markers <- FindAllMarkers(clust.obj,
                                    assay = "RNA")
  
  if (nrow(cluster.markers) == 0) {
    print(paste0("No markers found for cluster ", target.cluster, " — skipping"))
    return(invisible(NULL))
  }
  
  write.csv(cluster.markers,
            file = paste0(graphs.dir.out,
                          "cluster", target.cluster, "_SortPop_DEGs_unfiltered.csv"),
            row.names = FALSE)
  
  # ── 4. Top 20 upregulated genes per SortPop group ─────────────────────────────
  #pct.cutoff = 0.3
  top20.up <- cluster.markers %>%
    group_by(cluster) %>%
    filter(avg_log2FC > Log2FC.cutoff) %>%
    filter(p_val_adj  < pvaladj.cutoff) %>%
    filter(pct.1 > pct.cutoff | pct.2 > pct.cutoff) %>%
    slice_min(order_by  = p_val_adj,
              with_ties = FALSE,
              n         = 20) %>%
    dplyr::arrange(.by_group = TRUE, desc(avg_log2FC)) %>%
    ungroup()
  
  if (nrow(top20.up) == 0) {
    print(paste0("No DEGs passed filters for cluster ", target.cluster, " — skipping"))
    return(invisible(NULL))
  }
  
  top20.up <- top20.up %>%
    mutate(cluster = factor(cluster, levels = target.idents)) %>%
    arrange(cluster)
  
  write.csv(top20.up,
            file = paste0(graphs.dir.out,
                          "cluster", target.cluster,
                          "_SortPop_top20up_filtered_30pct_exp_cutoff.csv"),
            row.names = FALSE)
  
  # ── 5. Build heatmap matrix ────────────────────────────────────────────────────
  # match on gene column, not row names, to avoid duplicate-gene rowname issues
  available.genes <- rownames(GetAssayData(clust.obj, assay = "RNA",
                                           layer = "scale.data"))
  top20.up <- top20.up[top20.up$gene %in% available.genes, ]
  
  if (nrow(top20.up) == 0) {
    print(paste0("No overlapping genes in scale.data for cluster ",
                 target.cluster, " — skipping"))
    return(invisible(NULL))
  }
  
  heatmap.matrix <- GetAssayData(clust.obj, assay = "RNA",
                                 layer = "scale.data")[top20.up$gene, , drop = FALSE]
  
  # ── 6. Cell metadata and ordering ──────────────────────────────────────────────
  cell.metadata <- data.frame(SortPop = Idents(clust.obj),
                              Donor   = clust.obj@meta.data[["donor"]])
  
  cell.order     <- order(cell.metadata$SortPop, cell.metadata$Donor)
  heatmap.matrix <- heatmap.matrix[, cell.order, drop = FALSE]
  cell.metadata  <- cell.metadata[cell.order, ]
  
  rownames(cell.metadata) <- colnames(heatmap.matrix)
  
  # ── 7. Colors ───────────────────────────────────────────────────────────────────
  # FILTER the globally-defined Donor.colors and SortPop.colors to only the
  # groups present in this cluster — this keeps each donor's AND each SortPop's
  # color fixed across ALL cluster heatmaps, rather than reassigning colors
  # based on order within each subset
  actual.donor.levels <- unique(cell.metadata$Donor)
  Donor.colors.filtered <- Donor.colors[names(Donor.colors) %in% actual.donor.levels]
  
  actual.SortPop.levels <- unique(cell.metadata$SortPop)
  SortPop.colors.filtered <- SortPop.colors[names(SortPop.colors) %in% actual.SortPop.levels]
  
  expr.colors <- colorRamp2(c(-2, 0, 2), c("magenta", "black", "yellow"))
  
  # ── 8. Annotations ──────────────────────────────────────────────────────────────
  ha <- HeatmapAnnotation(SortPop = cell.metadata$SortPop,
                          Donor   = cell.metadata$Donor,
                          col     = list(SortPop = SortPop.colors.filtered,
                                         Donor   = Donor.colors.filtered))
                            
  # ── 9. Make and save heatmap ────────────────────────────────────────────────────
  n.genes <- nrow(heatmap.matrix)
  
  clust.heatmap <- Heatmap(heatmap.matrix,
                           top_annotation    = ha,
                           col               = expr.colors,
                           cluster_columns   = FALSE,
                           cluster_rows      = FALSE,
                           show_column_names = FALSE,
                           show_row_names    = TRUE,
                           row_names_gp      = gpar(fontsize = 20, fontface = "bold"),
                           column_title      = paste0("Top 20 Up DEGs by SortPop: Cluster ", 
                                                      target.cluster))
  
  png(file.path(DEG.graphs.out,
                paste0("heatmap_top20up_cluster", target.cluster, "_SortPop.png")),
      width = 16, height = 2 + n.genes * 0.2, units  = "in", res = 300)
  draw(clust.heatmap)
  dev.off()
  
  cat("\nHeatmap saved for cluster", target.cluster, "— Genes plotted:", n.genes, "\n")
  print(table(cell.metadata$SortPop))
  
  return(invisible(NULL))
}

# ── Execute across all target clusters ───────────────────────────────────────────
lapply(target.clusters, FUN = write.SortPop.heatmap.by.cluster.fxn)

#FIGURE 2A and 2B DEG vs classical memory Venn Diagrams-------------------------------------

# Venn diagrams of DEGs shared across atyp4 / atyp7 / atyp10 / dn2,
# each compared against mem_classic.
# outputs go into a dedicated subfolder so they don't mix with the input CSVs
venn.dir.out    <- file.path(DEG.graphs.in, "Venn_vs_mem_classic")
session.dir.out <- file.path(dir.in, "Session")

stopifnot("DEG_noIg_analysis not found" = dir.exists(DEG.graphs.in))

for (d in c(venn.dir.out, session.dir.out)) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE)
}

# ---------------------------------------------------------------------------
# 2. Input files -- named explicitly, no pattern matching
# ---------------------------------------------------------------------------

file.stub   <- "DEG_filtered_Log2FC0.585_"          # ***this has to be running in the filtered data****
comparisons <- c("atyp4", "atyp7", "atyp10", "dn2")   # drop "dn2" for a 3-set Venn

csv.paths <- file.path(DEG.graphs.in,
                       paste0(file.stub, comparisons, "_vs_mem_classic.csv"))
names(csv.paths) <- comparisons

missing <- csv.paths[!file.exists(csv.paths)]
if (length(missing) > 0L) {
  stop("These expected files are missing:\n  ",
       paste(missing, collapse = "\n  "),
       "\n\nCSVs actually present in DEG_noY_analysis:\n  ",
       paste(list.files(DEG.graphs.in, pattern = "\\.csv$"), collapse = "\n  "))
}

# ---------------------------------------------------------------------------
# 3. Cutoffs
#    NOTE: the filenames say Log2FC0.585, so these files are already
#    fold-change filtered. Re-applying the same cutoff is harmless
#    (idempotent) and makes the threshold explicit in this script.
# ---------------------------------------------------------------------------

pvaladj.cutoff <- 0.05
Log2FC.cutoff  <- 0.585    # 1.5-fold; 1.2-fold = 0.263
pct.cutoff     <- 0.3      # set to NULL to skip the pct filter

# ---------------------------------------------------------------------------
# 4. Read + clean
# ---------------------------------------------------------------------------

read.DEG.fxn <- function(path,
                         pvaladj.cutoff = 0.05,
                         Log2FC.cutoff  = 0.585,
                         pct.cutoff     = NULL) {
  
  df <- read.csv(path, row.names = 1)
  
  needed <- c("p_val", "avg_log2FC", "p_val_adj")
  if (!all(needed %in% colnames(df))) {
    stop("File is missing expected column(s) ",
         paste(setdiff(needed, colnames(df)), collapse = ", "), ":\n  ", path)
  }
  
  # drop immunoglobulin V / J / C segment genes
  ig.pattern <- "IGHV|IGKV|IGLV|IGHJ|IGKJ|IGLJ|IGKC|IGLC"
  df <- df[!grepl(ig.pattern, rownames(df)), , drop = FALSE]
  
  # drop incomplete rows
  df <- df[stats::complete.cases(df[, needed]), , drop = FALSE]
  
  # floor exact zeros written by Seurat::FindMarkers so any downstream
  # -log10(p) ranking never returns Inf
  df$p_val[df$p_val == 0 | df$p_val_adj == 0] <- 3e-300
  
  # significance + fold-change magnitude
  df <- df[df$p_val_adj < pvaladj.cutoff &
             abs(df$avg_log2FC) > Log2FC.cutoff, , drop = FALSE]
  
  # expression breadth
  if (!is.null(pct.cutoff) && all(c("pct.1", "pct.2") %in% colnames(df))) {
    df <- df[df$pct.1 > pct.cutoff | df$pct.2 > pct.cutoff, , drop = FALSE]
  }
  df
}

DEG.list <- lapply(csv.paths, read.DEG.fxn,
                   pvaladj.cutoff = pvaladj.cutoff,
                   Log2FC.cutoff  = Log2FC.cutoff,
                   pct.cutoff     = pct.cutoff)

# gene counts per contrast, split by direction
summary.df <- data.frame(comparison = names(DEG.list),
                         n_total    = vapply(DEG.list, nrow, integer(1)),
                         n_up       = vapply(DEG.list, function(x) sum(x$avg_log2FC >  0), integer(1)),
                         n_down     = vapply(DEG.list, function(x) sum(x$avg_log2FC <  0), integer(1)),
                         row.names  = NULL)

print(summary.df)

write.csv(summary.df,
          file.path(venn.dir.out, "DEG_counts_per_comparison.csv"),
          row.names = FALSE)

# ---------------------------------------------------------------------------
# 5. Gene sets, split by direction
# ---------------------------------------------------------------------------
set.names <- c(atyp4 = "Atyp4", atyp7 = "Atyp7",
               atyp10 = "Atyp10", dn2 = "DN2")[comparisons]

get.genes.fxn <- function(df, direction) {
  switch(direction,
         up   = rownames(df)[df$avg_log2FC >  0],
         down = rownames(df)[df$avg_log2FC <  0],
         all  = rownames(df))
}

gene.sets <- lapply(c(up = "up", down = "down", all = "all"), function(dir.i) {
  setNames(lapply(DEG.list, get.genes.fxn, direction = dir.i), set.names)
})

# ---------------------------------------------------------------------------
# 6. Venn diagrams + shared-gene tables
# ---------------------------------------------------------------------------
venn.objects <- list()

for (dir.i in names(gene.sets)) {
  sets.i <- gene.sets[[dir.i]]
  
  if (all(lengths(sets.i) == 0L)) {
    message("No genes in any set for direction '", dir.i, "' -- skipping.")
    next
  }
  plot.title <- paste0("venn_atyp4_atyp7_atyp10_dn2_vs_mem_classic_", dir.i)
  
  this.venn <- venndetail(sets.i)
  venn.objects[[dir.i]] <- this.venn
  
  png(filename = file.path(venn.dir.out, paste0(plot.title, ".png")),
      width = 10, height = 10, units = "in", res = 1200)
  plot(this.venn, main = "")
  dev.off()
  
  wide.df <- this.venn@wide
  
  # full membership table
  write.csv(wide.df,
            file.path(venn.dir.out, paste0(plot.title, "_all_genes.csv")),
            row.names = FALSE)
  
  # genes shared by >= 2 subsets
  shared.df <- wide.df %>% filter(SharedSets >= 2)
  
  write.csv(shared.df,
            file.path(venn.dir.out, paste0(plot.title, "_shared.csv")),
            row.names = FALSE)
  
  message(dir.i, ": ", nrow(wide.df), " unique genes, ",
          nrow(shared.df), " shared by >= 2 subsets")
}

# ---------------------------------------------------------------------------
# 6. Venn diagrams -- printed to the plot pane AND saved as PNG
# ---------------------------------------------------------------------------

# Draw a venndetail plot on whichever device is currently active.
# venndetail's plot method returns a grid gTree for type "venn"/"vennpie",
# a ggplot for some layouts, and draws directly for type "upset" --
# so dispatch on the returned class instead of assuming.
draw.venn.fxn <- function(venn.obj, plot.type = "venn", ...) {
  p <- plot(venn.obj, type = plot.type, ...)
  
  if (inherits(p, "ggplot")) {
    print(p)
  } else if (inherits(p, c("gTree", "grob", "gList"))) {
    grid::grid.newpage()
    grid::grid.draw(p)
  }
  # type = "upset" draws as a side effect; nothing further needed
  invisible(p)
}

venn.objects <- list()

for (dir.i in names(gene.sets)) {
  sets.i <- gene.sets[[dir.i]]
  
  if (all(lengths(sets.i) == 0L)) {
    message("No genes in any set for direction '", dir.i, "' -- skipping.")
    next
  }
  plot.title <- paste0("venn_atyp4_atyp7_atyp10_dn2_vs_mem_classic_", dir.i)
  
  this.venn <- venndetail(sets.i)
  venn.objects[[dir.i]] <- this.venn
  
  # --- (a) high-res PNG for figures -------------------------------------
  png(filename = file.path(venn.dir.out, paste0(plot.title, ".png")),
      width = 10, height = 10, units = "in", res = 1200)
  draw.venn.fxn(this.venn, plot.type = "venn")
  dev.off()                      # device reverts to RStudioGD here
  
  # --- (b) same plot to the RStudio plot pane ---------------------------
  message("\n--- ", plot.title, " ---")
  draw.venn.fxn(this.venn, plot.type = "venn")
  
  # --- (c) UpSet view: easier to read with 4 sets -----------------------
  png(filename = file.path(venn.dir.out, paste0(plot.title, "_upset.png")),
      width = 10, height = 7, units = "in", res = 600)
  draw.venn.fxn(this.venn, plot.type = "upset")
  dev.off()
  
  draw.venn.fxn(this.venn, plot.type = "upset")   # to pane
  
  # --- tables -----------------------------------------------------------
  wide.df <- this.venn@wide
  
  write.csv(wide.df,
            file.path(venn.dir.out, paste0(plot.title, "_all_genes.csv")),
            row.names = FALSE)
  
  shared.df <- wide.df %>% filter(SharedSets >= 2)
  
  write.csv(shared.df,
            file.path(venn.dir.out, paste0(plot.title, "_shared.csv")),
            row.names = FALSE)
  
  message(dir.i, ": ", nrow(wide.df), " unique genes, ",
          nrow(shared.df), " shared by >= 2 subsets")
}

# ---------------------------------------------------------------------------
# 7. Genes shared by ALL subsets (core signature), up-regulated
# ---------------------------------------------------------------------------
if (!is.null(venn.objects$up)) {
  core.up <- getSet(venn.objects$up, subset = paste(set.names, collapse = "_"))
  write.csv(core.up,
            file.path(venn.dir.out, "core_shared_all_subsets_up.csv"),
            row.names = FALSE)
}

draw.venn.fxn(venn.objects$up,   "venn")
draw.venn.fxn(venn.objects$up,   "upset")
draw.venn.fxn(venn.objects$up,   "vennpie")
draw.venn.fxn(venn.objects$down, "venn")

#FIGURE 2G and 2H
#generate .rnk files first

#function to read all DEG csv files into single list
#of dataframes with gene names in first column, NOT as row name
read.csv.to.GSEAfile.fxn <- function(dir.in.name, rnk.dir.out,
                                     csv.file.pattern, csv.filename.pattern) {
  csv.list <- list.files(dir.in.name, pattern = csv.file.pattern, 
                         full.names = TRUE) #full filepath char. vector that ends in .csv
  #generate list of dataframes and give them a name based on original filename
  GSEA.list = lapply(csv.list, read.csv, row.names=1)
  csv.names <- intersect(list.files(dir.in.name,
                                    pattern = csv.filename.pattern),
                         list.files(dir.in.name,
                                    pattern = ".csv"))
  csv.names #filename char vector that ends in .csv
  names(GSEA.list) <- gsub(".csv","",csv.names,fixed = TRUE)
  
  #function to remove uninteresting genes from GSEA analysis. Consider removing sex genes later.
  remove.genes.fxn <- function(DEG.list) {
    removed.genes <- grep("IGHV|IGKV|IGLV|IGHJ|IGKJ|IGLJ|IGKC|IGLC", 
                          rownames(DEG.list), value = TRUE)
   
    new.df <- DEG.list[!rownames(DEG.list) %in% removed.genes, ]
    return(new.df)
  }
  cleaned.genes.list <- lapply(GSEA.list, remove.genes.fxn)
  ## Filter to remove all the NAs
  #DEnoNA <- DE %>% filter(!is.na(SYMBOL) & !is.na(pvalue) & !is.na(padj))
  DEnoNA.list <- lapply(cleaned.genes.list,
                        function(x) filter(x, !is.na(p_val) & !is.na(avg_log2FC) & !is.na(p_val_adj)))
  
  #replace p_val (0.000000e+00) inserted by FindMarkers function in Seurat
  #to avoid ranking function from inserting "INF" for those genes
  #no need to replace p_val_adj since that isn't used to generate rnk file
  remove.zero.pval.fxn <- function(DEG.df) {
    DEG.df$p_val[DEG.df$p_val == 0] <- 3e-300
    return(DEG.df)
  }
  GSEA.list.no.zero <- lapply(DEnoNA.list, remove.zero.pval.fxn)
  rm(cleaned.genes.list, DEnoNA.list, GSEA.list)
  
  #Add a rank column using the following calculation. Use p value, not padj.
  #Save this rnk file to the output folder
  find.rank.fxn <- function(DEfinal) {
    DEfinal$rank <- -log10(DEfinal$p_val) * sign(DEfinal$avg_log2FC)
    return(DEfinal)
  }
  GSEA.rank.list <- lapply(GSEA.list.no.zero, find.rank.fxn)
  
  # order by rank and subset gene and rank column into new data frame
  order.by.rank.fxn <- function(DEfinal) {
    #they said to order but the ordering below is broken
    #Erin says it doesn't need to be ordered anyway so i'm not going to
    #worry about fixing this now
    #DEfinal <- DEfinal[order(DEfinal$rank, decreasing = TRUE), c("X", "rank")]
    rank.final <- data.frame(gene = rownames(DEfinal), rnk = DEfinal$rank)
    return(rank.final)
  }
  GSEA.order.list <- lapply(GSEA.rank.list, order.by.rank.fxn)
  
  #tidy up a bit so you don't forget what list you're working on
  rm(GSEA.list.no.zero, GSEA.rank.list)
  
  #write rnk file. note: could substitute here for tsv if desired
  make.file.name.fxn <- function(file){
    file <- paste0(strsplit(file, ".csv")[1], ".rank.rnk", sep = "")
    return(file)
  }
  #write rnk file; note: could substitute here for tsv if desired
  out.file.name.list <- lapply(csv.names, make.file.name.fxn)
  
  ### Write to a .rnk file
  for(i in 1:length(out.file.name.list)) {
    write.table(GSEA.order.list[[i]], 
                file = paste0(rnk.dir.out, out.file.name.list[i], sep = ""),
                quote = FALSE, sep = "\t",  row.names = FALSE, col.names = FALSE)
  }
  #Read out GSEA.rank.list as batch of tsv files
  make.tsv.file.name.fxn <- function(file){
    file <- paste0(strsplit(file, ".csv")[1],
                   ".rank.tsv", sep = "")
    return(file)
  }
  #Read out GSEA.rank.list as batch of tsv files
  out.tsv.file.name.list <- lapply(csv.names, make.tsv.file.name.fxn)
  
  ### Write GSEA.rank.list to a .tsv file
  for(i in 1:length(out.tsv.file.name.list)) {
    write.table(GSEA.order.list[[i]], 
                file = paste0(rnk.dir.out, out.tsv.file.name.list[i], sep = ""),
                quote = FALSE, sep = "\t", 
                row.names = FALSE, col.names = FALSE)
  }
}

#### Create .rnk files for atyp4, atyp7, atyp10, and dn2 vs mem_classic

# Pattern matches only the four target comparisons
csv.file.pattern     <- "DEG_filtered_Log2FC0\\.585_(atyp4|atyp7|atyp10|dn2)_vs_mem_classic\\.csv$"
csv.filename.pattern <- "DEG_filtered_Log2FC0\\.585_(atyp4|atyp7|atyp10|dn2)_vs_mem_classic"

do.call(read.csv.to.GSEAfile.fxn, list(dir.in.name, rnk.dir.out,
                                       csv.file.pattern,
                                       csv.filename.pattern))

#now generate figures

# _________________________
# LEB — GSEA dot plots, rnk files on previously filtered DEGs that met p<0.05 and FC>1.5
# =========================================================
# ===== GSEA DOT PLOT PIPELINE — HUMAN B CELLS ============
# ===== HALLMARK + B CELL GO:BP                        ====
# ===== Loops over ALL .rnk files                      ====
# ===== Output: PNG (300 dpi)                          ====
# ===== Plots: (1) FDR<cut  (2) |NES|>cut  (3) ALL     ====
# ===== Stars mark FDR < 0.05; FDR colour bar is log10 ====
# =========================================================

# ---------------------------------------------------------
# SETTINGS
# ---------------------------------------------------------
MIN_SIZE      <- 10      # fgsea minSize
MAX_SIZE      <- 500     # fgsea maxSize
FDR_CUT       <- 0.05    # FDR threshold for "significant" plots and stars
NES_CUT       <- 1       # |NES| threshold for second plot
WRAP_HALLMARK <- 50      # y-label wrap width, Hallmark
WRAP_GO       <- 40      # y-label wrap width, GO (longer names)
PRETTY_LABELS <- TRUE    # strip HALLMARK_/GOBP_ prefixes, underscores -> spaces
PNG_DPI       <- 300     # raster resolution
MAX_PNG_IN    <- 40      # cap figure height/width in inches (raster safety)

PLOT_ALL      <- TRUE    # also plot every tested pathway, unfiltered
ALL_ROW_IN    <- 0.16    # inches per row for the unfiltered plots

# ---- Significance stars ---------------------------------
MARK_SIG      <- TRUE    # overlay a star on dots with padj < FDR_CUT
STAR_SIZE     <- 3.2     # star glyph size (pt) for single-comparison plots
STAR_SIZE_FCT <- 2.4     # star glyph size (pt) for faceted plots
STAR_COLOUR   <- "white"
STAR_VJUST    <- 0.72    # nudges "*" down so it sits centred on the dot

# ---- FDR colour scale ----------------------------------
FDR_FLOOR     <- 1e-5    # padj clamped to this; guarantees 1e-5 is on the scale
FDR_BREAKS    <- c(1e-5, 1e-4, 1e-3, 1e-2, 0.05, 0.1, 1)
FDR_COLOURS   <- c("#67000D", "#A50F15", "#EF3B2C", "#FC9272",
                   "#FDD0A2", "#D9D9D9", "black")   # dark red = most significant

# ---------------------------------------------------------
# STEP 1: Directories  (auto-detects where the .rnk files are)
# ---------------------------------------------------------
GSEA.results.dir <- paste0(DEG.graphs.out, "/GSEA_results/")
if (!dir.exists(GSEA.results.dir)) dir.create(GSEA.results.dir, recursive = TRUE)

rnk_candidates <- c(
  paste0(DEG.graphs.out, "/rnk_files/"),
  DEG.graphs.out,
  if (exists("rnk.dir.out")) rnk.dir.out)
rnk_candidates <- unique(rnk_candidates[dir.exists(rnk_candidates)])

rnk.input.dir <- NA_character_
for (d in rnk_candidates) {
  if (length(list.files(d, pattern = "\\.rnk$", ignore.case = TRUE)) > 0) {
    rnk.input.dir <- d; break
  }
}
if (is.na(rnk.input.dir)) {
  cat("\n--- DIAGNOSTIC: no .rnk files in any candidate directory ---\n")
  for (d in rnk_candidates) {
    cat("\n", d, "\n"); print(utils::head(list.files(d), 30))
  }
  stop("No .rnk files found. Set rnk.input.dir manually.")
}

cat("Reading .rnk files from:", rnk.input.dir, "\n")
cat("Results directory:", GSEA.results.dir, "\n")

# ---------------------------------------------------------
# STEP 2: Download HUMAN gene sets
# ---------------------------------------------------------
cat("\nDownloading gene sets from MSigDB for Homo sapiens...\n")

# --- Hallmark ---
hallmark <- msigdbr(species = "Homo sapiens", category = "H")
hallmark_pathways <- split(hallmark$gene_symbol, hallmark$gs_name)
cat("Downloaded", length(hallmark_pathways), "Hallmark pathways\n")

# --- B cell-specific GO:BP ---
go_bp <- msigdbr(species = "Homo sapiens", category = "C5", subcollection = "GO:BP")

bcell_terms <- c("B_CELL", "ANTIBODY", "IMMUNOGLOBULIN", "PLASMA_CELL", "PLASMABLAST",
                 "GERMINAL_CENTER", "GERMINAL", "SOMATIC_HYPERMUTATION",
                 "AFFINITY_MATURATION", "CLASS_SWITCH", "BCR", "B_LYMPHOCYTE",
                 "B_CELL_RECEPTOR", "B_CELL_ACTIVATION", "B_CELL_DIFFERENTIATION",
                 "B_CELL_PROLIFERATION", "MEMORY_B_CELL", "ANTIGEN_PROCESSING")

go_bp_bcell    <- go_bp[grepl(paste(bcell_terms, collapse = "|"), go_bp$gs_name), ]
go_bp_pathways <- split(go_bp_bcell$gene_symbol, go_bp_bcell$gs_name)
cat("Downloaded", length(go_bp_pathways), "B cell-specific GO pathways\n\n")

# ---------------------------------------------------------
# STEP 3: CSV of matched B cell GO:BP terms
# ---------------------------------------------------------
uniq_gs <- unique(go_bp_bcell$gs_name)

bcell_pathway_summary <- data.frame(pathway_name = uniq_gs,
                                    gs_id        = go_bp_bcell$gs_id[match(uniq_gs, go_bp_bcell$gs_name)],
                                    n_genes      = sapply(uniq_gs, function(p) sum(go_bp_bcell$gs_name == p)),
                                    matched_term = sapply(uniq_gs, function(p)
                                      paste(bcell_terms[sapply(bcell_terms, grepl, x = p)], collapse = "; ")),
                                    row.names = NULL)
  
bcell_pathway_summary <- bcell_pathway_summary[order(bcell_pathway_summary$pathway_name), ]

write.csv(bcell_pathway_summary,
          file = paste0(GSEA.results.dir, "Bcell_GO_BP_matched_pathways_HUMAN.csv"),
          row.names = FALSE)
cat("Saved", nrow(bcell_pathway_summary), "matched B cell GO:BP pathways\n")

cat("\n--- Pathways matched per search term ---\n")
print(data.frame(search_term    = bcell_terms,
                 pathways_found = as.integer(sapply(bcell_terms, 
                                                    function(t) sum(grepl(t, uniq_gs))))))
cat("\n")

# ---------------------------------------------------------
# STEP 4: Plot helpers
# ---------------------------------------------------------

prettify <- function(x) {
  if (!PRETTY_LABELS) return(x)
  x <- gsub("^(HALLMARK|GOBP|GO_BP)_", "", x)
  x <- gsub("_", " ", x)
  x
}

# Gene Ratio = leading edge genes / gene set size
add_gene_ratio <- function(df) {
  df$gene_ratio <- vapply(df$leadingEdge, length, integer(1)) / df$size
  df
}

# Clamp padj so a log10 colour scale is always defined, and flag significance.
# True padj values are preserved in the CSVs; only the plotted colour is clamped.
prep_padj <- function(df) {
  df$padj_raw  <- df$padj
  df$padj      <- ifelse(is.na(df$padj), 1, df$padj)
  df$padj_plot <- pmax(df$padj, FDR_FLOOR)          # 0 or <1e-5 -> FDR_FLOOR
  df$is_sig    <- df$padj < FDR_CUT
  df
}

# Shared log10 FDR colour bar, always spanning FDR_FLOOR .. 1
fdr_colour_scale <- function() {
  brks <- FDR_BREAKS[FDR_BREAKS >= FDR_FLOOR & FDR_BREAKS <= 1]
  labs <- format(brks, scientific = TRUE, drop0trailing = TRUE)
  labs[brks == FDR_FLOOR] <- paste0("\u2264", labs[brks == FDR_FLOOR])  # "≤1e-05"
  labs[brks == 0.05]      <- "0.05"
  labs[brks == 0.1]       <- "0.1"
  labs[brks == 1]         <- "1"
  
  scale_colour_gradientn(
    name    = "FDR (q-value)",
    colours = FDR_COLOURS,
    trans   = "log10",
    limits  = c(FDR_FLOOR, 1),
    breaks  = brks,
    labels  = labs,
    oob     = scales::squish,
    guide   = guide_colourbar(reverse = TRUE, barheight = 8,
                              frame.colour = "black", ticks.colour = "black")
  )
}

# ---- Dot plot: SINGLE comparison ------------------------------------------
# x = NES, y = pathway, size = Gene Ratio, colour = FDR (log10)
# star  = FDR < FDR_CUT
# dense = TRUE shrinks points/text for large unfiltered sets
make_gsea_dotplot <- function(df, plot_title, wrap_width = 50,
                              dense = FALSE, mark_sig = MARK_SIG) {
  
  df <- prep_padj(add_gene_ratio(as.data.frame(df)))
  df$pathway_wrapped <- str_wrap(prettify(df$pathway), width = wrap_width)
  df$pathway_wrapped <- factor(df$pathway_wrapped,
                               levels = df$pathway_wrapped[order(df$NES)])
  
  size_rng  <- if (dense) c(1, 5)  else c(2, 10)
  ytxt      <- if (dense) 5.5      else 8
  star_size <- if (dense) STAR_SIZE * 0.8 else STAR_SIZE
  
  p <- ggplot(df, aes(x = NES, y = pathway_wrapped,
                      size = gene_ratio, color = padj_plot)) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40")
  
  # star on significant dots
  if (mark_sig && any(df$is_sig)) {
    p <- p + geom_text(data = df[df$is_sig, ],
                       aes(x = NES, y = pathway_wrapped),
                       label = "*", colour = STAR_COLOUR,
                       size = star_size, vjust = STAR_VJUST,
                       fontface = "bold",
                       inherit.aes = FALSE, show.legend = FALSE)
  }
  p +
    coord_cartesian(clip = "off") +
    scale_size_continuous(name = "Gene Ratio", range = size_rng) +
    fdr_colour_scale() +
    labs(title   = plot_title,
         x       = "Normalized Enrichment Score (NES)",
         y       = "",
         caption = paste0("* FDR < ", FDR_CUT,
                          "   |   colour scale log10, clamped at ",
                          format(FDR_FLOOR, scientific = TRUE))) +
    theme_classic() +
    theme(axis.text.y   = element_text(size = ytxt, color = "black"),
          axis.text.x   = element_text(size = 10, color = "black"),
          axis.title    = element_text(size = 12, face = "bold"),
          plot.title    = element_text(size = 13, face = "bold"),
          plot.caption  = element_text(size = 8, hjust = 0, colour = "grey30"),
          legend.title  = element_text(face = "bold"),
          panel.border  = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.margin   = margin(10, 15, 10, 20))
}

# ---- Dot plot: FACETED across comparisons --------------------------------
make_gsea_dotplot_facet <- function(df, plot_title, wrap_width = 40, ncol = 2,
                                    dense = FALSE, mark_sig = MARK_SIG) {
  
  df <- prep_padj(add_gene_ratio(as.data.frame(df)))
  df$pathway_wrapped <- str_wrap(prettify(df$pathway), width = wrap_width)
  
  # compound key -> unique per facet, then strip suffix in axis labels
  df$pathway_key <- paste(df$pathway_wrapped, df$comparison, sep = "___")
  df <- df[order(df$NES), ]
  df$pathway_key <- factor(df$pathway_key, levels = unique(df$pathway_key))
  
  size_rng  <- if (dense) c(0.8, 4) else c(2, 8)
  ytxt      <- if (dense) 5         else 7
  star_size <- if (dense) STAR_SIZE_FCT * 0.8 else STAR_SIZE_FCT
  
  p <- ggplot(df, aes(x = NES, y = pathway_key,
                      size = gene_ratio, color = padj_plot)) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray40")
  
  if (mark_sig && any(df$is_sig)) {
    p <- p + geom_text(data = df[df$is_sig, ],
                       aes(x = NES, y = pathway_key),
                       label = "*", colour = STAR_COLOUR,
                       size = star_size, vjust = STAR_VJUST,
                       fontface = "bold",
                       inherit.aes = FALSE, show.legend = FALSE)
  }
  p +
    facet_wrap(~ comparison, ncol = ncol, scales = "free_y") +
    scale_y_discrete(labels = function(x) sub("___.*$", "", x)) +
    scale_size_continuous(name = "Gene Ratio", range = size_rng) +
    fdr_colour_scale() +
    labs(title   = plot_title,
         x       = "Normalized Enrichment Score (NES)",
         y       = "",
         caption = paste0("* FDR < ", FDR_CUT,
                          "   |   colour scale log10, clamped at ",
                          format(FDR_FLOOR, scientific = TRUE))) +
    theme_classic() +
    theme(axis.text.y     = element_text(size = ytxt, color = "black"),
          axis.text.x     = element_text(size = 9, color = "black"),
          axis.title      = element_text(size = 12, face = "bold"),
          plot.title      = element_text(size = 14, face = "bold"),
          plot.caption    = element_text(size = 8, hjust = 0, colour = "grey30"),
          strip.text      = element_text(face = "bold", size = 9),
          legend.title    = element_text(face = "bold"),
          legend.position = "bottom",
          panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.8),
          plot.margin     = margin(10, 20, 10, 20))
}

# ---- PNG writer ----------------------------------------------------------
save_png <- function(plot_obj, file, width, height, dpi = PNG_DPI) {
  capped <- height > MAX_PNG_IN || width > MAX_PNG_IN
  width  <- min(width,  MAX_PNG_IN)
  height <- min(height, MAX_PNG_IN)
  if (capped) message("  [size capped at ", MAX_PNG_IN,
                      " in — labels will be compressed]")
  
  if (requireNamespace("ragg", quietly = TRUE)) {
    ragg::agg_png(file, width = width, height = height,
                  units = "in", res = dpi, background = "white")
  } else {
    png(file, width = width, height = height,
        units = "in", res = dpi, type = "cairo", bg = "white")
  }
  on.exit(dev.off(), add = TRUE)
  print(plot_obj)
  invisible(NULL)
}

# ---------------------------------------------------------
# STEP 5: Generic per-comparison GSEA runner
# ---------------------------------------------------------
run_gsea_set <- function(ranks_vector, pathways, comparison_name,
                         set_label, file_tag, wrap_width, plot_width) {
  
  cat("\n--- ", set_label, ": ", comparison_name, " ---\n", sep = "")
  
  res <- fgsea(pathways = pathways,
               stats    = ranks_vector,
               minSize  = MIN_SIZE,
               maxSize  = MAX_SIZE,
               nproc    = 1)
  
  if (nrow(res) == 0) {
    cat("No pathways passed size filters — skipped.\n")
    return(NULL)
  }
  res <- res[order(padj)]
  
  # --- CSV (leadingEdge collapsed; TRUE padj, unclamped) ---
  res_save <- res
  res_save$leadingEdge <- sapply(res_save$leadingEdge, paste, collapse = ", ")
  write.csv(res_save,
            file = paste0(GSEA.results.dir, comparison_name, "_", file_tag, "_pathways.csv"),
            row.names = FALSE)
  
  # --- PLOT 1: FDR < cutoff ---
  sig <- res[padj < FDR_CUT]
  if (nrow(sig) > 0) {
    save_png(make_gsea_dotplot(sig,
                               paste0("Significant ", set_label, " (FDR<", FDR_CUT, ") - ", comparison_name),
                               wrap_width = wrap_width),
             file   = paste0(GSEA.results.dir, comparison_name, "_", file_tag,
                             "_DOTPLOT_significant.png"),
             width  = plot_width,
             height = max(5, nrow(sig) * 0.35))
    cat("Saved dot plot (FDR<", FDR_CUT, "): ", nrow(sig), " pathways\n", sep = "")
  } else {
    cat("No significant pathways (FDR <", FDR_CUT, ")\n")
  }
  # --- PLOT 2: |NES| > cutoff ---
  nes <- res[abs(NES) > NES_CUT]
  if (nrow(nes) > 0) {
    save_png(make_gsea_dotplot(nes,
                               paste0(set_label, " (|NES|>", NES_CUT, ") - ", comparison_name),
                               wrap_width = wrap_width),
             file   = paste0(GSEA.results.dir, comparison_name, "_", file_tag,
                             "_DOTPLOT_NES", NES_CUT, ".png"),
             width  = plot_width,
             height = max(5, nrow(nes) * 0.35))
    cat("Saved dot plot (|NES|>", NES_CUT, "): ", nrow(nes), " pathways\n", sep = "")
  } else {
    cat("No pathways with |NES| >", NES_CUT, "\n")
  }
  # --- PLOT 3: ALL tested pathways, no filtering ---
  if (PLOT_ALL) {
    dense_flag <- nrow(res) > 40
    save_png(make_gsea_dotplot(res,
                               paste0("ALL ", set_label, " (n=", nrow(res), ", unfiltered) - ", comparison_name),
                               wrap_width = wrap_width,
                               dense      = dense_flag),
             file   = paste0(GSEA.results.dir, comparison_name, "_", file_tag,
                             "_DOTPLOT_ALLpathways.png"),
             width  = plot_width,
             height = max(5, nrow(res) * ALL_ROW_IN))
    cat("Saved dot plot (ALL, unfiltered): ", nrow(res), " pathways\n", sep = "")
  }
  cat("Tested:", nrow(res),
      "| sig (FDR<", FDR_CUT, "):", sum(res$padj < FDR_CUT, na.rm = TRUE),
      "| NES>", NES_CUT, ":", sum(res$NES > NES_CUT, na.rm = TRUE),
      "| NES<-", NES_CUT, ":", sum(res$NES < -NES_CUT, na.rm = TRUE),
      "| min padj:", format(min(res$padj, na.rm = TRUE), digits = 3), "\n")
  
  res$comparison <- comparison_name
  res
}

# ---------------------------------------------------------
# STEP 6: Loop over all .rnk files
# ---------------------------------------------------------
rnk_files <- list.files(rnk.input.dir, pattern = "\\.rnk$",
                        full.names = TRUE, ignore.case = TRUE)

cat("\nFound", length(rnk_files), ".rnk files to process\n")
print(basename(rnk_files))

hallmark_results <- list()
bcell_results    <- list()

for (rnk_file in rnk_files) {
  comparison_name <- gsub("\\.rank\\.rnk$|\\.rnk$", "", basename(rnk_file))
  cat("\n===============================================\n")
  cat("=== Processing:", comparison_name, "===\n")
  cat("===============================================\n")
  rnk_data <- read.table(rnk_file, sep = "\t", header = FALSE,
                         col.names = c("gene", "rank"))
  ranks_vector <- sort(setNames(rnk_data$rank, rnk_data$gene), decreasing = TRUE)
  ranks_vector <- ranks_vector[!is.na(ranks_vector) & !is.na(names(ranks_vector))]
  cat("Loaded", length(ranks_vector), "genes with ranks\n")
  hr <- run_gsea_set(ranks_vector, hallmark_pathways, comparison_name,
                     set_label  = "Hallmark Pathways",
                     file_tag   = "Hallmark",
                     wrap_width = WRAP_HALLMARK,
                     plot_width = 7.5)
  if (!is.null(hr)) hallmark_results[[comparison_name]] <- hr
  
  br <- run_gsea_set(ranks_vector, go_bp_pathways, comparison_name,
                     set_label  = "B Cell GO Pathways",
                     file_tag   = "Bcell_GO",
                     wrap_width = WRAP_GO,
                     plot_width = 12)
  if (!is.null(br)) bcell_results[[comparison_name]] <- br
}

# ---------------------------------------------------------
# STEP 7: Combined faceted dot plots across comparisons
# ---------------------------------------------------------
combine_and_plot <- function(res_list, set_label, file_tag,
                             wrap_width, panel_width) {
  if (length(res_list) == 0) {
    cat("\nNo results to combine for", set_label, "\n"); return(invisible(NULL))
  }
  df_all <- bind_rows(lapply(res_list, as.data.frame))
  
  write.csv(df_all %>%
              mutate(leadingEdge = sapply(leadingEdge, paste, collapse = ", ")),
            file = paste0(GSEA.results.dir, "ALL_comparisons_", file_tag,
                          "_pathways.csv"),
            row.names = FALSE)
  
  n_comp <- length(unique(df_all$comparison))
  ncol_f <- min(2, n_comp)
  n_rows <- ceiling(n_comp / ncol_f)
  
  # --- FDR < cutoff ---
  sig_df <- df_all[!is.na(df_all$padj) & df_all$padj < FDR_CUT, ]
  if (nrow(sig_df) > 0) {
    max_paths <- max(table(sig_df$comparison))
    save_png(make_gsea_dotplot_facet(sig_df,
                                     paste0("Significant ", set_label, " (FDR < ", FDR_CUT, ")"),
                                     wrap_width = wrap_width, ncol = ncol_f),
             file   = paste0(GSEA.results.dir, "ALL_comparisons_", file_tag,
                             "_DOTPLOT_significant.png"),
             width  = panel_width * ncol_f,
             height = max(8, max_paths * 0.28 * n_rows))
    cat("Saved combined", set_label, "dot plot (FDR<", FDR_CUT, ")\n")
  } else {
    cat("No significant", set_label, "across any comparison\n")
  }
  
  # --- |NES| > cutoff ---
  nes_df <- df_all[!is.na(df_all$NES) & abs(df_all$NES) > NES_CUT, ]
  if (nrow(nes_df) > 0) {
    max_paths <- max(table(nes_df$comparison))
    save_png(make_gsea_dotplot_facet(nes_df,
                                     paste0(set_label, " (|NES| > ", NES_CUT, ")"),
                                     wrap_width = wrap_width, ncol = ncol_f),
             file   = paste0(GSEA.results.dir, "ALL_comparisons_", file_tag,
                             "_DOTPLOT_NES", NES_CUT, ".png"),
             width  = panel_width * ncol_f,
             height = max(8, max_paths * 0.28 * n_rows))
    cat("Saved combined", set_label, "dot plot (|NES|>", NES_CUT, ")\n")
  } else {
    cat("No", set_label, "with |NES| >", NES_CUT, "across any comparison\n")
  }
  
  # --- ALL pathways, unfiltered ---
  if (PLOT_ALL) {
    max_paths <- max(table(df_all$comparison))
    save_png(make_gsea_dotplot_facet(df_all,
                                     paste0("ALL ", set_label, " (unfiltered, n=", max_paths, " per comparison)"),
                                     wrap_width = wrap_width, ncol = ncol_f,
                                     dense = max_paths > 40),
             file   = paste0(GSEA.results.dir, "ALL_comparisons_", file_tag,
                             "_DOTPLOT_ALLpathways.png"),
             width  = panel_width * ncol_f,
             height = max(8, max_paths * ALL_ROW_IN * n_rows))
    cat("Saved combined", set_label, "dot plot (ALL, unfiltered)\n")
  }
  invisible(df_all)
}

cat("\n=== Building combined faceted dot plots ===\n")
hallmark_all <- combine_and_plot(hallmark_results, "Hallmark Pathways",
                                 "Hallmark", WRAP_HALLMARK, panel_width = 7.5)
bcell_all    <- combine_and_plot(bcell_results,    "B Cell GO Pathways",
                                 "Bcell_GO",  WRAP_GO,      panel_width = 9)

# ---------------------------------------------------------
# STEP 8: Cross-comparison summary table
# ---------------------------------------------------------
summarise_set <- function(res_list, set_label) {
  if (length(res_list) == 0) return(NULL)
  bind_rows(lapply(res_list, function(r) {
    data.frame(geneset     = set_label,
               comparison  = unique(r$comparison),
               n_tested    = nrow(r),
               n_sig_FDR   = sum(r$padj < FDR_CUT, na.rm = TRUE),
               n_NES_up    = sum(r$NES >  NES_CUT, na.rm = TRUE),
               n_NES_down  = sum(r$NES < -NES_CUT, na.rm = TRUE),
               min_padj    = min(r$padj, na.rm = TRUE),
               top_pathway = r$pathway[1],
               top_NES     = r$NES[1],
               top_padj    = r$padj[1])
  }))
}

summary_df <- bind_rows(summarise_set(hallmark_results, "Hallmark"),
                        summarise_set(bcell_results,    "Bcell_GO"))

if (!is.null(summary_df)) {
  write.csv(summary_df,
            paste0(GSEA.results.dir, "GSEA_SUMMARY_all_comparisons.csv"),
            row.names = FALSE)
  cat("\n=== SUMMARY ACROSS ALL COMPARISONS ===\n")
  print(summary_df)
}

cat("\n========================================\n")
cat("=== GSEA DOT PLOT ANALYSIS COMPLETE ====\n")
cat("========================================\n")
cat("Results saved in:", GSEA.results.dir, "\n")
cat("Figures written as PNG at", PNG_DPI, "dpi\n")
cat("Stars mark FDR <", FDR_CUT, "| FDR colour bar log10 from",
    format(FDR_FLOOR, scientific = TRUE), "to 1\n")
cat("Plot sets per comparison: FDR<", FDR_CUT, " | |NES|>", NES_CUT,
    if (PLOT_ALL) " | ALL (unfiltered)" else "", "\n")

# ---------------------------------------------------------
# STEP 9: Session info
# ---------------------------------------------------------
sessionInfo() %>% capture.output(file = paste0(session.dir.out, project_name,
                                               "_GSEA_HUMAN_Hallmark_BcellGO_DOTPLOT_sessionInfo.txt"))