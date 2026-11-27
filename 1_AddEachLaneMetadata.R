# This Rscript adds metadata that is specific to each RDS file 
# generated from previous 1_demuxSCT RScript

# Load libraries
library(Seurat)
library(dplyr)
library(plyr)
library(stringr)
library(tidyr)
library(ggplot2)

################################# ANALYSIS METADATA ####################

#Define the directories
#dir_in will be the folder where you are keeping the data for the project
#dir_out will be a different folder, this is where all the analysis files go
project_name <- "My_BD_ExperimentID"
lane_id <- "01"
lane_id_2 <- "1"
sample_name <- paste0(project_name, "-", lane_id, sep = "")

#Define the directory in (folder where you are keeping the data for the project),  
#the filename, and the directories out
main_path <- "my.path/"

sub_path <- paste0("BDRhapsody/project_folder/BDgenomics/", "Lane", lane_id, 
                   "/", project_name, "-", lane_id, sep = "")
data_dir_in <- paste0(main_path, sub_path, "_BCR_Seurat.rds", sep = "")
metadata_dir_in <- paste0(main_path, "Seurat/", project_name, "_analysis/", sep = "")

HashSort_metadata_file <- "Hash_Sort_metadata.csv" 
Donor_metadata_file <- "Donor_metadata.csv"
HashCounts_file <- paste0(main_path, sub_path, "_BCR_Sample_Tag_ReadsPerCell.csv", sep = "")

#define nFeat_RNA and percent_mt for use in QC filtering to remove low quality cells
nFeat_RNA <- 200
Percent_mt <- 30

Hash_key <- c("Hash 1" = "SampleTag01_hs",
              "Hash 2" = "SampleTag02_hs",
              "Hash 3" = "SampleTag03_hs",
              "Hash 4" = "SampleTag04_hs",
              "Hash 5" = "SampleTag05_hs",
              "Hash 6" = "SampleTag06_hs",
              "Hash 7" = "SampleTag07_hs",
              "Hash 8" = "SampleTag08_hs")

dir_out <- paste0(main_path, "Seurat/", project_name, "_analysis/", sep = "")
QCgraphs_out <- paste0(dir_out, "/QCgraphs/", sep = "")

#determine today's date
date <- as.character(Sys.Date())

#function to make these directories if they don't already exist
check.create.dir <- function(the_dir) {
  if (!dir.exists(the_dir)) {
    dir.create(the_dir, recursive = TRUE) }
}

#create directories
directories <- c(dir_out, QCgraphs_out)
lapply(directories,
       FUN = check.create.dir)

################################
#read in object created during BD data processing pipeline
seurat.obj <- readRDS(paste0(data_dir_in, sep = ""))

#let's get rid of some of the metadata columns we don't need to reduce object size. 
#We will use IMGT/HIGH-VQUEST and changeo for BCR analysis instead of BD outputs
seurat.obj@meta.data[["Cell_Type_Experimental"]] <- NULL
seurat.obj@meta.data[["Total_VDJ_Read_Count"]] <- NULL
seurat.obj@meta.data[["nCount_HTO"]] <- NULL
seurat.obj@meta.data[["nFeature_HTO"]] <- NULL
seurat.obj@meta.data[["Total_VDJ_Read_Count"]] <- NULL
seurat.obj@meta.data[["Total_VDJ_Molecule_Count"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_Read_Count"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_Molecule_Count"]] <- NULL
seurat.obj@meta.data[["BCR_Heavy_CDR3_Nucleotide_Dominant"]] <- NULL
seurat.obj@meta.data[["BCR_Light_Read_Count"]] <- NULL
seurat.obj@meta.data[["BCR_Light_Molecule_Count"]] <- NULL
seurat.obj@meta.data[["BCR_Light_CDR3_Nucleotide_Dominant"]] <- NULL

gc()

seurat.obj[["percent_mt"]] <- PercentageFeatureSet(seurat.obj, pattern = "^MT-")
seurat.obj@meta.data[["percent_mt"]] <- as.numeric(seurat.obj@meta.data[["percent_mt"]])

pct_mt_plot <- VlnPlot(seurat.obj, features = "percent_mt", 
        pt.size = 0.1, log = TRUE)
pct_mt_plot

ggsave(paste0("preQC_Vln_percent_mt_", 
              sample_name, ".png", sep = ""),
       plot = last_plot(),
       path = QCgraphs_out,
       device = "png",
       width = 8,
       height = 12)

nFeat_RNA_plot <- VlnPlot(seurat.obj, features = "nFeature_RNA", 
                       pt.size = 0.1, log = TRUE)
nFeat_RNA_plot

ggsave(paste0("preQC_Vln_nFeatRNA_", 
              sample_name, ".png", sep = ""),
       plot = last_plot(), path = QCgraphs_out, device = "png",
       width = 8, height = 12)

#show table of singlet hash and doublet calls
hash.table <- table(seurat.obj$Sample_Tag)
hash.table

# Save table
write.csv(hash.table, file = paste0(QCgraphs_out, "PreQC_hashID_table_", 
                                      sample_name, ".csv", sep = ""),)

rm(pct_mt_plot, nFeat_RNA_plot, hash.table)

#let's see what we think about the demultiplexing performed during data processing

#create a matrix of the raw hash count data, must transform it to match the order
#in seurat object assay
HashCounts_df <- read.csv(HashCounts_file, skip = 7,
                                     row.names = c("cell"))

HashCounts_mtx <- as.matrix(t(HashCounts_df))

#add hash count data as new seurat assay
seurat.obj[["HTO"]] <- CreateAssayObject(counts = HashCounts_mtx)

#remove low quality cells to reduce object size
seurat.obj <- subset(seurat.obj,
                     subset = nFeature_RNA > nFeat_RNA &
                       percent_mt < Percent_mt)

rm(HashCounts_df, HashCounts_mtx)
                      
#Run PCA on HTO assay to determine hash-based clusters
DefaultAssay(seurat.obj) <- "HTO"
hash_features <- rownames(seurat.obj@assays[["HTO"]])

#normalize and scale data
seurat.obj <- seurat.obj %>%
  NormalizeData(normalization.method = "CLR",
                margin = 1) %>%
  ScaleData()

seurat.obj <- RunPCA(seurat.obj, 
                      features = hash_features, 
                      verbose = FALSE,
                      approx = FALSE)

seurat.obj <- RunTSNE(seurat.obj,
                       dims = 1:12,
                       perplexity = 100,
                       check_duplicates = FALSE)

# Look at how singlets, negatives, and doublets are clustering vs Hash
#staining intensity. This helps you see which cells it's "over-calling" as doublets
Idents(seurat.obj) <- "Sample_Tag"
DimPlot(seurat.obj)

ggsave(paste0("hashID_umap_", 
              sample_name, ".png", sep = ""),
       plot = last_plot(), path = QCgraphs_out, device = "png",
       width = 8, height = 12)

RidgePlot(seurat.obj, assay = "HTO",
          features = rownames(seurat.obj[["HTO"]])[1:8], ncol = 4)

ggsave(paste0("hashID_RidgePlot_", 
              sample_name, ".png", sep = ""),
       plot = last_plot(), path = QCgraphs_out, device = "png",
       width = 8, height = 12)
#clear existing plots from plot viewer history to improve efficiency
graphics.off()

#read in the sample metadata files
HashSort_metadata_df <- read.csv(paste0(metadata_dir_in, HashSort_metadata_file, sep = ""))
Donor_metadata_df <- read.csv(paste0(metadata_dir_in, Donor_metadata_file, sep = ""))

#merge the sample metadata dataframes into a single data frame by "Donor_ID"
metadata_key_df <- merge(HashSort_metadata_df, Donor_metadata_df, 
                                    by.x = "Donor_ID", by.y = "Donor_ID")

rm(HashSort_metadata_df, Donor_metadata_df)

#revise "Hash 1" to "SampleTag01_hs" and so on using Hash_key
metadata_key_df <- metadata_key_df %>%
  mutate(new_SampleTag = revalue(Sample_Tag, Hash_key))

#trim 1_P5 to P5 and so on
metadata_key_df <- metadata_key_df %>%
  mutate(SortPop = str_split_i(FACSTube_SortPop, pattern = "_", 2))

metadata_key_df$FACSTube_SortPop <- NULL
metadata_key_df$Sample_Tag <- NULL

#if this fails, pay attention to which column name made it fail.
metadata_key_df <- metadata_key_df %>%
  dplyr::rename(DonorID = Donor_ID) %>%
  dplyr::rename(SampleTag = new_SampleTag) %>%
  dplyr::rename(Date_Collected = Date_collected)

#Make df that holds metadata specific to this file with same number of rows
#as seurat object it needs to match

#need to edit this accordingly based on which file is selected
CellsMetaData <- data.frame(filename = seurat.obj$Sample_Tag,
                            LaneID = seurat.obj$Sample_Tag, 
                            DonorID = seurat.obj$Sample_Tag,
                            Disease_Stage = seurat.obj$Sample_Tag, 
                            Sex = seurat.obj$Sample_Tag,
                            Age = seurat.obj$Sample_Tag,
                            Date_Collected = seurat.obj$Sample_Tag,
                            SampleTag = seurat.obj$Sample_Tag,
                            SortPop = seurat.obj$Sample_Name)

metadata_key_df <- metadata_key_df %>%
  filter(LaneID %in% lane_id_2)

#need to edit this accordingly based on which file is selected
CellsMetaData$filename <- sample_name
CellsMetaData$LaneID <- lane_id

CellsMetaData$barcode <- rownames(CellsMetaData)

#revalue the columns (indicated below) based on matches for both SampleTag and SortPop

#DonorID
CellsMetaData <- CellsMetaData %>%
  left_join(metadata_key_df %>% select(SampleTag = SampleTag, SortPop = SortPop, DonorID), 
            by = c("SampleTag", "SortPop")) %>%
  mutate(DonorID = DonorID.y) %>%
  select(-DonorID.x, -DonorID.y)  # Remove the intermediate columns we no longer need

#Disease_Stage
CellsMetaData <- CellsMetaData %>%
  left_join(metadata_key_df %>% select(SampleTag = SampleTag, SortPop = SortPop, Disease_Stage), 
            by = c("SampleTag", "SortPop")) %>%
  mutate(Disease_Stage = Disease_Stage.y) %>%
  select(-Disease_Stage.x, -Disease_Stage.y)  # Remove the intermediate columns we no longer need

#Sex
CellsMetaData <- CellsMetaData %>%
  left_join(metadata_key_df %>% select(SampleTag = SampleTag, SortPop = SortPop, Sex), 
            by = c("SampleTag", "SortPop")) %>%
  mutate(Sex = Sex.y) %>%
  select(-Sex.x, -Sex.y)  # Remove the intermediate columns we no longer need

#Age
CellsMetaData <- CellsMetaData %>%
  left_join(metadata_key_df %>% select(SampleTag = SampleTag, SortPop = SortPop, Age), 
            by = c("SampleTag", "SortPop")) %>%
  mutate(Age = Age.y) %>%
  select(-Age.x, -Age.y)  # Remove the intermediate columns we no longer need

#decide if "High_Quality_Cell" is a useful way to subset the data further
# spoiler alert: I don't think so, which is why i'm removing this piece of metadata as well
my.feature <- 'percent_mt'
my.split.by <- "High_Quality_Cell"

Idents(seurat.obj) <- my.split.by
VlnPlot(seurat.obj, features = my.feature, split.by = 'ident') +
  labs(x = my.split.by, y = my.feature, title = "")

my.feature <- 'nFeature_RNA'
VlnPlot(seurat.obj, features = my.feature, split.by = 'ident') +
  labs(x = my.split.by, y = my.feature, title = "")

seurat.obj@meta.data[["High_Quality_Cell"]] <- NULL

rownames(CellsMetaData) <- CellsMetaData$barcode
CellsMetaData$barcode <- NULL

#Add metadata including Hash ID and individual sample information
seurat.obj <- AddMetaData(seurat.obj, CellsMetaData)

#Add sample_name, e.g., 12462-RB-1 as a pre-fix to the barcodeID
seurat.obj <- RenameCells(seurat.obj,
                          add.cell.id = sample_name)

colnames(seurat.obj@assays[["RNA"]])

#save RDS file
saveRDS(seurat.obj, file = paste0(dir_out, "1_", sample_name, ".rds", sep = ""))
